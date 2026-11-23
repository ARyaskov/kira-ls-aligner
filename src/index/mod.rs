mod kv;
pub mod lsh;
mod repeat;
pub mod tiling;

use std::fs::File;
use std::io::{BufReader, BufWriter, Cursor, Read, Seek, SeekFrom, Write};
use std::path::{Path, PathBuf};
use std::sync::Arc;
use std::time::Instant;

use anyhow::{Context, Result};
use memmap2::Mmap;
use rayon::prelude::*;
use repeat::RepeatRescueIndex;

use crate::sketch::{MinimizerConfig, minimizers};
use crate::types::{RefBases, RefSeq, Reference, Strand};

const INDEX_MAGIC: &[u8; 8] = b"KIRAIDX5";
const INDEX_VERSION: u32 = 5;
const INDEX_MAGIC_LEGACY_V4: &[u8; 8] = b"KIRAIDX4";

/// Older magic accepted on read but never written.
const INDEX_MAGIC_LEGACY_V2: &[u8; 8] = b"KIRAIDX2";
const INDEX_MAGIC_LEGACY_V3: &[u8; 8] = b"KIRAIDX3";

/// On-disk Occ record size: ref_id (u32) + pos (u32) + strand (u8) + 3 bytes padding.
const OCC_DISK_SIZE: usize = 12;

/// Occurrence of a minimizer on the reference.
#[derive(Clone, Copy, Debug)]
#[repr(C)]
pub struct Occ {
    pub ref_id: u32,
    pub pos: u32,
    pub strand: Strand,
}

/// Hash → bucket-id lookup. One instance per index table, so the size
/// difference between the variants is irrelevant.
#[allow(clippy::large_enum_variant)]
enum HashLookup {
    Mph(kira_kv_engine::Index),
    PhastR(kira_kv_engine::PhastRU64Index, Option<Box<[u32]>>),
    Sorted(Vec<u64>),
}

impl HashLookup {
    fn lookup(&self, hash: u64) -> Option<usize> {
        match self {
            HashLookup::Mph(idx) => idx.lookup_u64(hash).ok(),
            HashLookup::PhastR(idx, buckets) => idx
                .lookup_u64(hash)
                .map(|slot| buckets.as_ref().map_or(slot, |ids| ids[slot] as usize)),
            HashLookup::Sorted(arr) => arr.binary_search(&hash).ok(),
        }
    }
    /// No-alloc batch lookup.
    fn lookup_batch_into(
        &self,
        keys: &[u64],
        canon_scratch: &mut [u64],
        out: &mut [Option<usize>],
    ) {
        match self {
            HashLookup::Mph(idx) => {
                idx.lookup_batch_u64_simd_into(keys, canon_scratch, out);
            }
            HashLookup::PhastR(_, _) => {
                for (&hash, result) in keys.iter().zip(&mut out[..keys.len()]) {
                    *result = self.lookup(hash);
                }
            }
            HashLookup::Sorted(arr) => {
                for (i, k) in keys.iter().enumerate() {
                    out[i] = arr.binary_search(k).ok();
                }
            }
        }
    }
    fn key_count(&self) -> usize {
        match self {
            HashLookup::Mph(idx) => idx.len(),
            HashLookup::PhastR(idx, _) => idx.len(),
            HashLookup::Sorted(arr) => arr.len(),
        }
    }
}

/// Hot-cache entry: pre-materialised occurrences for a frequently-queried minimizer.
#[derive(Clone)]
pub struct HotBucketEntry {
    pub occs: Vec<(u32, u32, Strand)>,
}

/// A minimizer index table. See the module-level doc for layout details.
#[derive(Clone)]
pub struct MinimizerIndex {
    pub k: usize,
    pub w: usize,
    pub max_occ: usize,
    /// Per-profile cache, populated independently from immutable table data.
    pub hot_cache: Option<rustc_hash::FxHashMap<u32, HotBucketEntry>>,
    data: Arc<MinimizerTableData>,
}

struct MinimizerTableData {
    /// `hash → bucket id`. `None` for empty indices (e.g. `build_short=false`).
    hash_lookup: Option<HashLookup>,
    /// True occurrence counts, including occurrences omitted from `flat_occs`.
    bucket_counts: OffsetStorage,
    /// `bucket_offsets[id]` = offset into `flat_occs` (in records).
    bucket_offsets: OffsetStorage,
    /// Concatenated `Occ` records, grouped by bucket id.
    flat_occs: OccStorage,
    /// Longer seeds built only from primary buckets over `max_occ`.
    repeat_rescue: Option<RepeatRescueIndex>,
}

impl std::fmt::Debug for MinimizerIndex {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("MinimizerIndex")
            .field("k", &self.k)
            .field("w", &self.w)
            .field("max_occ", &self.max_occ)
            .field(
                "hash_lookup_keys",
                &self.data.hash_lookup.as_ref().map(|x| x.key_count()),
            )
            .field(
                "hash_lookup_kind",
                &self.data.hash_lookup.as_ref().map(|x| match x {
                    HashLookup::Mph(_) => "mph",
                    HashLookup::PhastR(_, _) => "phastr",
                    HashLookup::Sorted(_) => "sorted",
                }),
            )
            .field(
                "n_buckets",
                &self.data.bucket_offsets.len().saturating_sub(1),
            )
            .finish()
    }
}

/// Storage for `bucket_offsets`: either owned in memory or pointing into the on-disk mmap.
#[derive(Clone, Debug)]
enum OffsetStorage {
    Owned(Vec<u32>),
    Mmap { offset: usize, len: usize },
}

impl OffsetStorage {
    fn get(&self, idx: usize, mmap: Option<&[u8]>) -> u32 {
        match self {
            OffsetStorage::Owned(v) => v[idx],
            OffsetStorage::Mmap { offset, len: _ } => {
                let data = mmap.expect("mmap required for mmap offsets");
                let base = *offset + idx * 4;
                u32::from_le_bytes([data[base], data[base + 1], data[base + 2], data[base + 3]])
            }
        }
    }
    fn len(&self) -> usize {
        match self {
            OffsetStorage::Owned(v) => v.len(),
            OffsetStorage::Mmap { len, .. } => *len,
        }
    }
}

/// Storage for `flat_occs`: either owned `Vec<Occ>` or mmap'd raw bytes.
#[derive(Clone, Debug)]
enum OccStorage {
    Owned(Vec<Occ>),
    Mmap { offset: usize },
}

impl OccStorage {
    fn get(&self, idx: usize, mmap: Option<&[u8]>) -> Occ {
        match self {
            OccStorage::Owned(v) => v[idx],
            OccStorage::Mmap { offset } => {
                let data = mmap.expect("mmap required for mmap occs");
                let base = *offset + idx * OCC_DISK_SIZE;
                let ref_id = u32::from_le_bytes([
                    data[base],
                    data[base + 1],
                    data[base + 2],
                    data[base + 3],
                ]);
                let pos = u32::from_le_bytes([
                    data[base + 4],
                    data[base + 5],
                    data[base + 6],
                    data[base + 7],
                ]);
                let strand = u8_to_strand(data[base + 8]);
                Occ {
                    ref_id,
                    pos,
                    strand,
                }
            }
        }
    }
}

impl IndexConfig {
    pub fn validate(&self) -> Result<()> {
        for (label, k, w) in [
            ("short", self.short_k, self.short_w),
            ("long", self.long_k, self.long_w),
        ] {
            anyhow::ensure!(
                (1..32).contains(&k) && (1..=u32::MAX as usize).contains(&w),
                "invalid {label} minimizer parameters k={k} w={w}; use 1 <= k < 32 and 1 <= w <= 2^32-1"
            );
        }
        Ok(())
    }
}

impl MinimizerIndex {
    pub fn build(reference: &Reference, k: usize, w: usize, max_occ: usize) -> Self {
        Self::build_with_budget(reference, k, w, max_occ, ram_half_budget_bytes())
    }

    /// RAM-bounded build.
    pub fn build_with_budget(
        reference: &Reference,
        k: usize,
        w: usize,
        max_occ: usize,
        ram_budget_bytes: usize,
    ) -> Self {
        Self::try_build_with_budget(reference, k, w, max_occ, ram_budget_bytes)
            .expect("build minimizer index")
    }

    fn try_build_with_budget(
        reference: &Reference,
        k: usize,
        w: usize,
        max_occ: usize,
        ram_budget_bytes: usize,
    ) -> Result<Self> {
        let cfg = MinimizerConfig { k, w };
        let n_seqs = reference.sequences.len();
        let total_bp: usize = reference.sequences.iter().map(|s| s.len(None)).sum();
        let bytes_per_min = std::mem::size_of::<crate::types::Minimizer>();
        // Tied minima in low-complexity sequence can emit almost one
        // minimizer per base. Average-density estimates (~2/w) are unsafe for
        // deciding whether the all-in-memory sort can fit.
        let estimated_mins = total_bp;
        let estimated_flat_bytes = estimated_mins.saturating_mul(std::mem::size_of::<FlatMin>());
        if estimated_flat_bytes > ram_budget_bytes / 3 {
            return Self::build_external(reference, cfg, k, w, max_occ, ram_budget_bytes);
        }

        // Per-chunk peak buffer fits in 1/8 of the RAM budget.
        let chunk_byte_budget = (ram_budget_bytes / 8).max(64 * 1024 * 1024);
        let bp_per_chunk = (chunk_byte_budget.saturating_mul(w.max(1)) / bytes_per_min).max(1);

        // Pack sequences into chunks where the sum of bp ≤ bp_per_chunk.
        let mut chunks: Vec<(usize, Vec<(usize, &RefSeq)>)> = Vec::new();
        let mut current: Vec<(usize, &RefSeq)> = Vec::new();
        let mut current_bp = 0usize;
        for (rid, seq) in reference.sequences.iter().enumerate() {
            let seq_bp = seq.len(None);
            if !current.is_empty() && current_bp + seq_bp > bp_per_chunk {
                chunks.push((current_bp, std::mem::take(&mut current)));
                current_bp = 0;
            }
            current.push((rid, seq));
            current_bp += seq_bp;
        }
        if !current.is_empty() {
            chunks.push((current_bp, current));
        }
        let n_chunks = chunks.len();

        let t_total = Instant::now();
        crate::kira_info!(
            "[KIRA_INDEX] (k={k} w={w}) building from {n_seqs} seq(s), {:.1} Mbp; \
             RAM budget {:.1} GB → chunk≈{:.1} Mbp ({} chunk(s))",
            total_bp as f64 / 1e6,
            ram_budget_bytes as f64 / (1u64 << 30) as f64,
            bp_per_chunk as f64 / 1e6,
            n_chunks,
        );

        let mut flat: Vec<FlatMin> = Vec::new();
        let mut total_mins: usize = 0;
        let mut t_extract_acc = std::time::Duration::ZERO;

        for (chunk_idx, (chunk_bp, chunk)) in chunks.into_iter().enumerate() {
            let t = Instant::now();
            let chunk_mins: Vec<(u32, Vec<crate::types::Minimizer>)> = chunk
                .par_iter()
                .map(|(rid, seq)| (*rid as u32, minimizers(seq.bases(None), &cfg)))
                .collect();
            t_extract_acc += t.elapsed();
            let chunk_total: usize = chunk_mins.iter().map(|(_, v)| v.len()).sum();
            total_mins += chunk_total;

            flat.reserve(chunk_total);
            for (rid_u32, mins) in chunk_mins {
                for m in mins {
                    flat.push(FlatMin::pack(m.hash, rid_u32, m.pos, m.strand));
                }
            }

            crate::kira_info!(
                "[KIRA_INDEX] (k={k} w={w}) chunk {}/{}: {:.1} Mbp, +{:.1}M mins → \
                 {:.1}M flat total ({:.2} GB, elapsed={:.1}s)",
                chunk_idx + 1,
                n_chunks,
                chunk_bp as f64 / 1e6,
                chunk_total as f64 / 1e6,
                flat.len() as f64 / 1e6,
                (flat.len() * std::mem::size_of::<FlatMin>()) as f64 / (1u64 << 30) as f64,
                t_total.elapsed().as_secs_f64(),
            );
        }

        let t_sort = Instant::now();
        crate::kira_info!(
            "[KIRA_INDEX] (k={k} w={w}) sorting {:.1}M minimizers by hash...",
            flat.len() as f64 / 1e6
        );
        // Sort by the full record, not just the hash: buckets over `max_occ`
        // are truncated to the first `max_occ + 1` records, and the retained
        // subset must be the same for every build (and match the external
        // builder, which sorts its runs the same way).
        flat.par_sort_unstable_by_key(|t| (t.hash, t.ref_strand, t.pos));
        let t_sort_dur = t_sort.elapsed();
        crate::kira_info!(
            "[KIRA_INDEX] (k={k} w={w}) sort done in {:.1}s ({:.0}M items/s)",
            t_sort_dur.as_secs_f64(),
            flat.len() as f64 / t_sort_dur.as_secs_f64().max(0.001) / 1e6
        );

        let t_group = Instant::now();
        let mut n_unique = 0usize;
        if !flat.is_empty() {
            n_unique = 1;
            for i in 1..flat.len() {
                if flat[i].hash != flat[i - 1].hash {
                    n_unique += 1;
                }
            }
        }
        crate::kira_info!(
            "[KIRA_INDEX] (k={k} w={w}) phase C: scanning for unique hashes ({:.0}M expected)...",
            n_unique as f64 / 1e6,
        );
        let mut unique_hashes: Vec<u64> = Vec::with_capacity(n_unique);
        let mut bucket_lens: Vec<u32> = Vec::with_capacity(n_unique);
        let mut bucket_counts: Vec<u32> = Vec::with_capacity(n_unique);
        let mut i = 0;
        while i < flat.len() {
            let h = flat[i].hash;
            unique_hashes.push(h);
            let mut j = i + 1;
            while j < flat.len() && flat[j].hash == h {
                j += 1;
            }
            bucket_counts.push(u32::try_from(j - i).unwrap_or(u32::MAX));
            let retained = (j - i).min(max_occ.saturating_add(1));
            bucket_lens.push(
                u32::try_from(retained).expect("retained minimizer bucket length exceeds u32"),
            );
            i = j;
        }
        let t_group_dur = t_group.elapsed();
        crate::kira_info!(
            "[KIRA_INDEX] (k={k} w={w}) phase C done in {:.1}s: {} unique bucket(s)",
            t_group_dur.as_secs_f64(),
            unique_hashes.len(),
        );
        log_memory_state(&format!("k={k} w={w} after phase C"));

        let use_mph = std::env::var("KIRA_INDEX_USE_MPH")
            .map(|v| v.trim() != "0")
            .unwrap_or(true);
        let t_lookup = Instant::now();
        let (lookup, n_slots, assigned_ids): (HashLookup, usize, Option<Vec<u32>>) = if use_mph {
            crate::kira_info!(
                "[KIRA_INDEX] (k={k} w={w}) phase D: building PHastR over {:.1}M keys \
                 Set KIRA_INDEX_USE_MPH=0 to use a sorted-array fallback.",
                unique_hashes.len() as f64 / 1e6,
            );
            let (mph, assigned) = kv::build_mph(&unique_hashes);
            crate::kira_info!(
                "[KIRA_INDEX] (k={k} w={w}) phase D done in {:.1}s (PHastR and bucket IDs)",
                t_lookup.elapsed().as_secs_f64(),
            );
            let n_slots = mph.len();
            (HashLookup::PhastR(mph, None), n_slots, Some(assigned))
        } else {
            crate::kira_info!(
                "[KIRA_INDEX] (k={k} w={w}) phase D: sorted-array lookup over {:.1}M keys \
                 (KIRA_INDEX_USE_MPH=0; binary-search lookups ~100 ns each at this scale)",
                unique_hashes.len() as f64 / 1e6,
            );
            let n = unique_hashes.len();
            (
                HashLookup::Sorted(std::mem::take(&mut unique_hashes)),
                n,
                None,
            )
        };
        let t_lookup_dur = t_lookup.elapsed();

        let t_perm = Instant::now();
        crate::kira_info!(
            "[KIRA_INDEX] (k={k} w={w}) phase E: allocating final layout \
             (offsets={:.2} MB, occs={:.2} GB)...",
            ((n_slots + 1) * 4) as f64 / (1u64 << 20) as f64,
            (bucket_lens.iter().map(|&n| n as usize).sum::<usize>() * OCC_DISK_SIZE) as f64
                / (1u64 << 30) as f64,
        );
        let mut final_offsets: Vec<u32> = vec![0u32; n_slots + 1];
        let mut final_counts: Vec<u32> = vec![0u32; n_slots];

        if let Some(assigned) = assigned_ids.as_ref() {
            for (i, &id) in assigned.iter().enumerate() {
                final_offsets[id as usize + 1] = bucket_lens[i];
                final_counts[id as usize] = bucket_counts[i];
            }
        } else {
            // Sorted: slot i lengths and counts come straight from build order.
            for (i, &len) in bucket_lens.iter().enumerate() {
                final_offsets[i + 1] = len;
            }
            final_counts.copy_from_slice(&bucket_counts);
        }
        // Prefix sum → start offsets.
        for k_idx in 1..=n_slots {
            final_offsets[k_idx] = final_offsets[k_idx]
                .checked_add(final_offsets[k_idx - 1])
                .expect("index occurrence offsets exceed u32; split/tile the reference");
        }

        let stored_occurrences = final_offsets[n_slots] as usize;
        let mut final_flat_occs = vec![
            Occ {
                ref_id: 0,
                pos: 0,
                strand: Strand::Forward,
            };
            stored_occurrences
        ];
        let mut unique_idx = 0usize;
        let mut fi = 0usize;
        while fi < flat.len() {
            let h = flat[fi].hash;
            let mut fj = fi + 1;
            while fj < flat.len() && flat[fj].hash == h {
                fj += 1;
            }
            let id: usize = match assigned_ids.as_ref() {
                Some(a) => a[unique_idx] as usize,
                None => unique_idx,
            };
            let dst_start = final_offsets[id] as usize;
            let retain_end = fi + (fj - fi).min(max_occ.saturating_add(1));
            for (off, src_idx) in (fi..retain_end).enumerate() {
                final_flat_occs[dst_start + off] = flat[src_idx].to_occ();
            }
            unique_idx += 1;
            fi = fj;
        }
        let t_perm_dur = t_perm.elapsed();
        let repeat_rescue = RepeatRescueIndex::build_from_flat(reference, k, max_occ, &flat);
        drop(flat);
        drop(bucket_lens);
        drop(bucket_counts);
        drop(unique_hashes); // already taken above if sorted path
        drop(assigned_ids);

        crate::kira_info!(
            "[KIRA_INDEX] (k={k} w={w}) done: {:.0}M minimizers → {:.0}M unique buckets \
             [extract={:.1}s, sort={:.1}s, group={:.1}s, lookup({})={:.1}s, perm={:.1}s, \
              total={:.1}s]",
            total_mins as f64 / 1e6,
            n_unique as f64 / 1e6,
            t_extract_acc.as_secs_f64(),
            t_sort_dur.as_secs_f64(),
            t_group_dur.as_secs_f64(),
            if use_mph { "mph" } else { "sorted" },
            t_lookup_dur.as_secs_f64(),
            t_perm_dur.as_secs_f64(),
            t_total.elapsed().as_secs_f64(),
        );

        Ok(Self {
            k,
            w,
            max_occ,
            hot_cache: None,
            data: Arc::new(MinimizerTableData {
                hash_lookup: Some(lookup),
                bucket_counts: OffsetStorage::Owned(final_counts),
                bucket_offsets: OffsetStorage::Owned(final_offsets),
                flat_occs: OccStorage::Owned(final_flat_occs),
                repeat_rescue,
            }),
        })
    }

    fn build_external(
        reference: &Reference,
        cfg: MinimizerConfig,
        k: usize,
        w: usize,
        max_occ: usize,
        ram_budget_bytes: usize,
    ) -> Result<Self> {
        let run_bytes = (ram_budget_bytes / 8).max(16 * 1024 * 1024);
        let segment_bp = run_bytes
            / (std::mem::size_of::<crate::types::Minimizer>() + std::mem::size_of::<FlatMin>());
        let temp_parent = std::env::var_os("KIRA_INDEX_TMPDIR")
            .map(PathBuf::from)
            .unwrap_or_else(std::env::temp_dir);
        let temp = tempfile::Builder::new()
            .prefix("kira-index-")
            .tempdir_in(&temp_parent)
            .with_context(|| {
                format!(
                    "create external-index temp directory in {}",
                    temp_parent.display()
                )
            })?;
        crate::kira_info!(
            "[KIRA_INDEX] (k={k} w={w}) estimated occurrence stream exceeds RAM budget; \
             spilling sorted {:.1} Mbp segments to {}",
            segment_bp as f64 / 1e6,
            temp.path().display()
        );

        let flank = k.saturating_add(w).max(1);
        let mut run_paths = Vec::new();
        let mut total_mins = 0usize;
        for (ref_id, seq) in reference.sequences.iter().enumerate() {
            let bases = seq.bases(None);
            let mut owned_start = 0usize;
            while owned_start < bases.len() {
                let owned_end = owned_start.saturating_add(segment_bp).min(bases.len());
                let slice_start = owned_start.saturating_sub(flank);
                let slice_end = owned_end.saturating_add(flank).min(bases.len());
                let mins = minimizers(&bases[slice_start..slice_end], &cfg);
                let mut run = Vec::with_capacity(mins.len());
                for m in mins {
                    let global_pos = slice_start.saturating_add(m.pos as usize);
                    if global_pos >= owned_start && global_pos < owned_end {
                        let pos = u32::try_from(global_pos)
                            .expect("reference coordinate exceeds u32 index format");
                        run.push(FlatMin::pack(
                            m.hash,
                            u32::try_from(ref_id).expect("reference id exceeds u32"),
                            pos,
                            m.strand,
                        ));
                    }
                }
                total_mins += run.len();
                if !run.is_empty() {
                    let path = temp.path().join(format!("run-{:06}.bin", run_paths.len()));
                    write_sorted_run(&path, &mut run)?;
                    run_paths.push(path);
                }
                owned_start = owned_end;
            }
        }

        let run_paths = bound_run_fan_in(temp.path(), "primary", run_paths, 32)?;
        let mut stream = SortedRuns::open(&run_paths)?;
        let grouped_path = temp.path().join("grouped.bin");
        let mut grouped_writer =
            BufWriter::new(File::create(&grouped_path).context("create grouped index stream")?);
        let mut unique_hashes = Vec::<u64>::new();
        let mut bucket_lens = Vec::<u32>::new();
        let mut bucket_counts = Vec::<u32>::new();
        let retain_limit = max_occ.saturating_add(1);
        while let Some(first) = stream.next()? {
            let hash = first.hash;
            let mut retained = Vec::with_capacity(retain_limit.min(1024));
            retained.push(first);
            let mut true_count = 1u32;
            while stream.peek_hash() == Some(hash) {
                let item = stream.next()?.expect("peeked occurrence");
                true_count = true_count.saturating_add(1);
                if retained.len() < retain_limit {
                    retained.push(item);
                }
            }
            unique_hashes.push(hash);
            bucket_counts.push(true_count);
            let count = u32::try_from(retained.len()).expect("retained bucket exceeds u32");
            bucket_lens.push(count);
            grouped_writer
                .write_all(&hash.to_le_bytes())
                .context("write grouped hash")?;
            grouped_writer
                .write_all(&count.to_le_bytes())
                .context("write grouped count")?;
            for item in retained {
                grouped_writer
                    .write_all(&item.ref_strand.to_le_bytes())
                    .and_then(|_| grouped_writer.write_all(&item.pos.to_le_bytes()))
                    .context("write grouped occurrence")?;
            }
        }
        grouped_writer
            .flush()
            .context("flush grouped index stream")?;
        if unique_hashes.is_empty() {
            return Ok(empty_minimizer_index(k, w, max_occ));
        }
        let overcap_hashes: rustc_hash::FxHashSet<u64> = unique_hashes
            .iter()
            .zip(&bucket_counts)
            .filter(|&(_, &count)| count as usize > max_occ)
            .map(|(&hash, _)| hash)
            .collect();

        let use_mph = std::env::var("KIRA_INDEX_USE_MPH")
            .map(|v| v.trim() != "0")
            .unwrap_or(true);
        let (lookup, n_slots, assigned_ids): (HashLookup, usize, Option<Vec<u32>>) = if use_mph {
            let (mph, assigned) = kv::build_mph(&unique_hashes);
            let n_slots = mph.len();
            (HashLookup::PhastR(mph, None), n_slots, Some(assigned))
        } else {
            let n = unique_hashes.len();
            (HashLookup::Sorted(unique_hashes), n, None)
        };

        let mut offsets = vec![0u32; n_slots + 1];
        let mut counts = vec![0u32; n_slots];
        if let Some(assigned) = assigned_ids.as_ref() {
            for (i, &id) in assigned.iter().enumerate() {
                offsets[id as usize + 1] = bucket_lens[i];
                counts[id as usize] = bucket_counts[i];
            }
        } else {
            offsets[1..].copy_from_slice(&bucket_lens);
            counts.copy_from_slice(&bucket_counts);
        }
        for i in 1..offsets.len() {
            offsets[i] = offsets[i]
                .checked_add(offsets[i - 1])
                .expect("index occurrence offsets exceed u32; split/tile the reference");
        }

        let mut occurrences = vec![
            Occ {
                ref_id: 0,
                pos: 0,
                strand: Strand::Forward,
            };
            offsets[n_slots] as usize
        ];
        let mut reader =
            BufReader::new(File::open(&grouped_path).context("open grouped index stream")?);
        for unique_idx in 0..bucket_lens.len() {
            let hash = read_u64_io(&mut reader).context("read grouped hash")?;
            let count = read_u32_io(&mut reader).context("read grouped count")? as usize;
            let slot = assigned_ids
                .as_ref()
                .map_or(unique_idx, |ids| ids[unique_idx] as usize);
            let dst = offsets[slot] as usize;
            for off in 0..count {
                let ref_strand = read_u32_io(&mut reader).context("read grouped ref/strand")?;
                let pos = read_u32_io(&mut reader).context("read grouped position")?;
                occurrences[dst + off] = FlatMin {
                    hash,
                    ref_strand,
                    pos,
                }
                .to_occ();
            }
        }
        crate::kira_info!(
            "[KIRA_INDEX] (k={k} w={w}) external build complete: {:.1}M minimizers, \
             {:.1}M buckets, {:.1}M retained occurrences",
            total_mins as f64 / 1e6,
            bucket_lens.len() as f64 / 1e6,
            occurrences.len() as f64 / 1e6,
        );
        drop(stream);
        let repeat_rescue = RepeatRescueIndex::build_external(
            reference,
            k,
            &run_paths,
            &overcap_hashes,
            temp.path(),
            run_bytes,
        )?;
        Ok(Self {
            k,
            w,
            max_occ,
            hot_cache: None,
            data: Arc::new(MinimizerTableData {
                hash_lookup: Some(lookup),
                bucket_counts: OffsetStorage::Owned(counts),
                bucket_offsets: OffsetStorage::Owned(offsets),
                flat_occs: OccStorage::Owned(occurrences),
                repeat_rescue,
            }),
        })
    }

    /// Build the hot-bucket cache.
    pub fn build_hot_cache(&mut self, mmap: Option<&[u8]>, top_n: usize, max_total_occs: usize) {
        use rustc_hash::FxHashMap;
        use std::cmp::Reverse;
        use std::collections::BinaryHeap;

        if self.data.hash_lookup.is_none() || top_n == 0 {
            self.hot_cache = None;
            return;
        }

        let n_offsets = self.data.bucket_offsets.len();
        if n_offsets < 2 {
            self.hot_cache = None;
            return;
        }
        let n_slots = n_offsets - 1;

        let t = std::time::Instant::now();
        crate::kira_info!(
            "[KIRA_HOT_CACHE] scanning {} slots for top {} largest buckets (cap {} M occs)...",
            n_slots,
            top_n,
            max_total_occs / 1_000_000,
        );

        let mut top: BinaryHeap<Reverse<(usize, u32)>> = BinaryHeap::with_capacity(top_n + 1);
        for slot in 0..n_slots {
            let s = self.data.bucket_offsets.get(slot, mmap) as usize;
            let e = self.data.bucket_offsets.get(slot + 1, mmap) as usize;
            let len = e - s;
            if len == 0 || len > self.max_occ {
                continue;
            }
            if top.len() < top_n {
                top.push(Reverse((len, slot as u32)));
            } else if let Some(&Reverse((min_len, _))) = top.peek()
                && len > min_len
            {
                top.pop();
                top.push(Reverse((len, slot as u32)));
            }
        }

        let mut sel: Vec<(usize, u32)> = top.into_iter().map(|Reverse(t)| t).collect();
        sel.sort_unstable_by_key(|&(len, _)| Reverse(len));

        let mut cache: FxHashMap<u32, HotBucketEntry> = FxHashMap::default();
        let mut total_occs = 0usize;
        for (len, slot) in sel {
            if total_occs + len > max_total_occs {
                break;
            }
            let s = self.data.bucket_offsets.get(slot as usize, mmap) as usize;
            let e = self.data.bucket_offsets.get(slot as usize + 1, mmap) as usize;
            let mut occs = Vec::with_capacity(e - s);
            for i in s..e {
                let o = self.data.flat_occs.get(i, mmap);
                occs.push((o.ref_id, o.pos, o.strand));
            }
            total_occs += occs.len();
            cache.insert(slot, HotBucketEntry { occs });
        }

        crate::kira_info!(
            "[KIRA_HOT_CACHE] cached {} buckets, {} occs ({:.1} MB) in {:.2}s",
            cache.len(),
            total_occs,
            total_occs as f64 * 12.0 / 1e6,
            t.elapsed().as_secs_f64(),
        );
        self.hot_cache = Some(cache);
    }

    /// Look up a slot ID in the hot cache.
    #[inline]
    pub fn hot_lookup(&self, slot: u32) -> Option<&[(u32, u32, Strand)]> {
        let cache = self.hot_cache.as_ref()?;
        cache.get(&slot).map(|e| e.occs.as_slice())
    }

    /// One-shot bucket descriptor.
    pub fn bucket(&self, mmap: Option<&[u8]>, hash: u64) -> Option<(usize, usize)> {
        let lookup = self.data.hash_lookup.as_ref()?;
        let id = lookup.lookup(hash)?;
        if id + 1 >= self.data.bucket_offsets.len() {
            return None;
        }
        let start = self.data.bucket_offsets.get(id, mmap) as usize;
        let end = self.data.bucket_offsets.get(id + 1, mmap) as usize;
        Some((start, end))
    }

    /// SIMD-batch bucket lookup with no per-call allocations.
    pub fn bucket_batch_into(
        &self,
        mmap: Option<&[u8]>,
        hashes: &[u64],
        canon_scratch: &mut [u64],
        ids_scratch: &mut [Option<usize>],
        out: &mut [Option<(usize, usize)>],
    ) {
        let n = hashes.len();
        let Some(lookup) = self.data.hash_lookup.as_ref() else {
            for slot in &mut out[..n] {
                *slot = None;
            }
            return;
        };
        lookup.lookup_batch_into(hashes, canon_scratch, ids_scratch);
        let n_offsets = self.data.bucket_offsets.len();
        for (i, id_opt) in ids_scratch[..n].iter().enumerate() {
            out[i] = match *id_opt {
                Some(id) if id + 1 < n_offsets => {
                    let start = self.data.bucket_offsets.get(id, mmap) as usize;
                    let end = self.data.bucket_offsets.get(id + 1, mmap) as usize;
                    Some((start, end))
                }
                _ => None,
            };
        }
    }

    /// Look up the number of retained `Occ` records associated with `hash`.
    pub fn bucket_len(&self, mmap: Option<&[u8]>, hash: u64) -> Option<usize> {
        self.bucket(mmap, hash).map(|(s, e)| e - s)
    }

    fn bucket_count_at(&self, mmap: Option<&[u8]>, slot: usize) -> Option<u32> {
        (slot < self.data.bucket_counts.len()).then(|| self.data.bucket_counts.get(slot, mmap))
    }

    /// True occurrence count, including records omitted by the storage cap.
    pub fn bucket_count(&self, mmap: Option<&[u8]>, hash: u64) -> Option<u32> {
        let slot = self.data.hash_lookup.as_ref()?.lookup(hash)?;
        self.bucket_count_at(mmap, slot)
    }

    pub fn for_each_occ<F: FnMut(Occ)>(&self, mmap: Option<&[u8]>, hash: u64, f: &mut F) {
        let Some((start, end)) = self.bucket(mmap, hash) else {
            return;
        };
        for idx in start..end {
            f(self.data.flat_occs.get(idx, mmap));
        }
    }
}

/// Packed minimizer tuple used only in the index-build pipeline.
#[derive(Clone, Copy)]
#[repr(C)]
pub(super) struct FlatMin {
    hash: u64,
    ref_strand: u32,
    pos: u32,
}

const STRAND_MASK: u32 = 1 << 31;
const REF_ID_MASK: u32 = !STRAND_MASK;

impl FlatMin {
    #[inline]
    pub(super) fn pack(hash: u64, ref_id: u32, pos: u32, strand: Strand) -> Self {
        assert!(
            ref_id & STRAND_MASK == 0,
            "reference id must fit in 31 bits"
        );
        let ref_strand = ref_id
            | match strand {
                Strand::Forward => 0,
                Strand::Reverse => STRAND_MASK,
            };
        Self {
            hash,
            ref_strand,
            pos,
        }
    }

    #[inline]
    pub(super) fn to_occ(self) -> Occ {
        Occ {
            ref_id: self.ref_strand & REF_ID_MASK,
            pos: self.pos,
            strand: if self.ref_strand & STRAND_MASK != 0 {
                Strand::Reverse
            } else {
                Strand::Forward
            },
        }
    }
}

fn write_flat_min(writer: &mut impl Write, item: FlatMin) -> std::io::Result<()> {
    writer.write_all(&item.hash.to_le_bytes())?;
    writer.write_all(&item.ref_strand.to_le_bytes())?;
    writer.write_all(&item.pos.to_le_bytes())
}

fn read_flat_min(reader: &mut impl Read) -> std::io::Result<Option<FlatMin>> {
    let mut hash = [0u8; 8];
    if reader.read(&mut hash[..1])? == 0 {
        return Ok(None);
    }
    reader.read_exact(&mut hash[1..])?;
    let mut ref_strand = [0u8; 4];
    let mut pos = [0u8; 4];
    reader.read_exact(&mut ref_strand)?;
    reader.read_exact(&mut pos)?;
    Ok(Some(FlatMin {
        hash: u64::from_le_bytes(hash),
        ref_strand: u32::from_le_bytes(ref_strand),
        pos: u32::from_le_bytes(pos),
    }))
}

struct SortedRuns {
    readers: Vec<BufReader<File>>,
    heads: std::collections::BinaryHeap<std::cmp::Reverse<(u64, u32, u32, usize)>>,
}

impl SortedRuns {
    fn open(paths: &[PathBuf]) -> Result<Self> {
        let readers = paths
            .iter()
            .map(|p| {
                File::open(p)
                    .map(BufReader::new)
                    .with_context(|| format!("open index run {}", p.display()))
            })
            .collect::<Result<Vec<_>>>()?;
        let mut stream = Self {
            readers,
            heads: Default::default(),
        };
        for i in 0..paths.len() {
            stream.refill(i)?;
        }
        Ok(stream)
    }

    fn refill(&mut self, i: usize) -> Result<()> {
        if let Some(item) = read_flat_min(&mut self.readers[i]).context("read sorted index run")? {
            self.heads
                .push(std::cmp::Reverse((item.hash, item.ref_strand, item.pos, i)));
        }
        Ok(())
    }

    fn peek_hash(&self) -> Option<u64> {
        self.heads.peek().map(|head| head.0.0)
    }

    fn next(&mut self) -> Result<Option<FlatMin>> {
        let Some(std::cmp::Reverse((hash, ref_strand, pos, i))) = self.heads.pop() else {
            return Ok(None);
        };
        self.refill(i)?;
        Ok(Some(FlatMin {
            hash,
            ref_strand,
            pos,
        }))
    }
}

fn write_sorted_run(path: &Path, items: &mut [FlatMin]) -> Result<()> {
    items.par_sort_unstable_by_key(|m| (m.hash, m.ref_strand, m.pos));
    let mut writer = BufWriter::new(File::create(path)?);
    for &item in items.iter() {
        write_flat_min(&mut writer, item)?;
    }
    writer.flush()?;
    Ok(())
}

fn bound_run_fan_in(
    dir: &Path,
    label: &str,
    mut paths: Vec<PathBuf>,
    fan_in: usize,
) -> Result<Vec<PathBuf>> {
    let mut pass = 0;
    while paths.len() > fan_in {
        let mut next = Vec::new();
        for (group, inputs) in paths.chunks(fan_in).enumerate() {
            let path = dir.join(format!("{label}-merge-{pass}-{group}.bin"));
            let mut stream = SortedRuns::open(inputs)?;
            let mut writer = BufWriter::new(File::create(&path)?);
            while let Some(item) = stream.next()? {
                write_flat_min(&mut writer, item)?;
            }
            writer.flush()?;
            drop(stream);
            for input in inputs {
                std::fs::remove_file(input)?;
            }
            next.push(path);
        }
        paths = next;
        pass += 1;
    }
    Ok(paths)
}

fn read_u32_io(reader: &mut impl Read) -> std::io::Result<u32> {
    let mut bytes = [0u8; 4];
    reader.read_exact(&mut bytes)?;
    Ok(u32::from_le_bytes(bytes))
}

fn read_u64_io(reader: &mut impl Read) -> std::io::Result<u64> {
    let mut bytes = [0u8; 8];
    reader.read_exact(&mut bytes)?;
    Ok(u64::from_le_bytes(bytes))
}

/// Multi-resolution index for short and long reads.
#[derive(Clone, Debug)]
pub struct Index {
    pub reference: Reference,
    pub short: MinimizerIndex,
    pub long: MinimizerIndex,
    pub mmap: Option<Arc<Mmap>>,
}

/// Configuration for building a multi-resolution minimizer index.
#[derive(Clone, Copy, Debug)]
pub struct IndexConfig {
    pub short_k: usize,
    pub short_w: usize,
    pub long_k: usize,
    pub long_w: usize,
    pub max_occ: usize,
    /// Which sub-indices to actually build.
    pub build_short: bool,
    pub build_long: bool,
}

impl Default for IndexConfig {
    fn default() -> Self {
        Self {
            short_k: 19,
            short_w: 10,
            long_k: 15,
            long_w: 10,
            max_occ: 500,
            build_short: true,
            build_long: true,
        }
    }
}

impl Index {
    pub(crate) fn has_minimizers(&self) -> bool {
        self.short.data.hash_lookup.is_some() || self.long.data.hash_lookup.is_some()
    }

    pub(crate) fn minimizer_table(&self, long: bool) -> &MinimizerIndex {
        match (
            long,
            self.short.data.hash_lookup.is_some(),
            self.long.data.hash_lookup.is_some(),
        ) {
            (true, true, false) | (false, true, _) | (false, false, false) => &self.short,
            _ => &self.long,
        }
    }

    /// Compare reference content one contig at a time, including legacy indexes.
    pub(crate) fn verify_reference(&self, path: &Path) -> Result<()> {
        let mut expected = self.reference.sequences.iter();
        crate::io::visit_reference(path, |seq| {
            let matches = expected.next().is_some_and(|stored| {
                stored.name == seq.name && stored.bases(self.mmap_bytes()) == seq.bases(None)
            });
            anyhow::ensure!(matches, "index does not match FASTA at contig {}", seq.name);
            Ok(())
        })?;
        anyhow::ensure!(
            expected.next().is_none(),
            "index has extra contigs absent from FASTA"
        );
        Ok(())
    }

    fn mmap_bytes(&self) -> Option<&[u8]> {
        self.mmap.as_deref().map(|m| &m[..])
    }

    pub fn ref_bases(&self, ref_id: usize) -> &[u8] {
        self.reference.sequences[ref_id].bases(self.mmap_bytes())
    }

    pub fn bucket_len(&self, table: &MinimizerIndex, hash: u64) -> Option<usize> {
        table.bucket_len(self.mmap_bytes(), hash)
    }

    pub fn bucket_count(&self, table: &MinimizerIndex, hash: u64) -> Option<u32> {
        table.bucket_count(self.mmap_bytes(), hash)
    }

    pub fn bucket_count_at(&self, table: &MinimizerIndex, slot: usize) -> Option<u32> {
        table.bucket_count_at(self.mmap_bytes(), slot)
    }

    pub fn repeat_rescue_bucket(
        &self,
        table: &MinimizerIndex,
        hash: u64,
    ) -> Option<(usize, usize)> {
        table
            .data
            .repeat_rescue
            .as_ref()?
            .bucket(self.mmap_bytes(), hash)
    }

    pub fn repeat_rescue_occ_at(&self, table: &MinimizerIndex, idx: usize) -> Option<Occ> {
        Some(
            table
                .data
                .repeat_rescue
                .as_ref()?
                .occ_at(self.mmap_bytes(), idx),
        )
    }

    pub fn repeat_rescue_extension(&self, table: &MinimizerIndex) -> Option<usize> {
        table.data.repeat_rescue.as_ref().map(|_| repeat::EXTENSION)
    }

    /// One-shot bucket descriptor — resolves the MPH lookup once and returns.
    pub fn bucket(&self, table: &MinimizerIndex, hash: u64) -> Option<(usize, usize)> {
        table.bucket(self.mmap_bytes(), hash)
    }

    /// SIMD-batch bucket lookup — forwards to [`MinimizerIndex::bucket_batch_into`].
    pub fn bucket_batch_into(
        &self,
        table: &MinimizerIndex,
        hashes: &[u64],
        canon_scratch: &mut [u64],
        ids_scratch: &mut [Option<usize>],
        out: &mut [Option<(usize, usize)>],
    ) {
        table.bucket_batch_into(self.mmap_bytes(), hashes, canon_scratch, ids_scratch, out)
    }

    /// Fetch a single `Occ` record from a bucket slice.
    pub fn occ_at(&self, table: &MinimizerIndex, idx: usize) -> Occ {
        table.data.flat_occs.get(idx, self.mmap_bytes())
    }

    pub fn for_each_occ<F: FnMut(Occ)>(&self, table: &MinimizerIndex, hash: u64, mut f: F) {
        table.for_each_occ(self.mmap_bytes(), hash, &mut f)
    }
    pub fn build(reference: Reference, cfg: IndexConfig) -> Self {
        Self::try_build(reference, cfg).expect("build index")
    }

    pub fn try_build(mut reference: Reference, cfg: IndexConfig) -> Result<Self> {
        cfg.validate()?;
        let mut names = std::collections::HashSet::with_capacity(reference.sequences.len());
        for seq in &mut reference.sequences {
            let name = crate::io::canonical_contig_name(&seq.name);
            crate::io::check_contig_name(name, &mut names)?;
            seq.name.truncate(name.len());
        }
        let budget = ram_half_budget_bytes();
        let t0 = Instant::now();
        let short = if cfg.build_short {
            crate::kira_info!(
                "[KIRA_INDEX] building short index (k={} w={})",
                cfg.short_k,
                cfg.short_w
            );
            let s = MinimizerIndex::try_build_with_budget(
                &reference,
                cfg.short_k,
                cfg.short_w,
                cfg.max_occ,
                budget,
            )?;
            log_memory_state("after short build");
            s
        } else {
            crate::kira_info!("[KIRA_INDEX] short index skipped (use --only=long)");
            empty_minimizer_index(cfg.short_k, cfg.short_w, cfg.max_occ)
        };

        let same_parameters = (cfg.short_k, cfg.short_w) == (cfg.long_k, cfg.long_w);
        let long = if cfg.build_short && cfg.build_long && same_parameters {
            crate::kira_info!("[KIRA_INDEX] reusing short minimizer table for long reads");
            short.clone()
        } else if cfg.build_long {
            crate::kira_info!(
                "[KIRA_INDEX] building long index (k={} w={})",
                cfg.long_k,
                cfg.long_w
            );
            let l = MinimizerIndex::try_build_with_budget(
                &reference,
                cfg.long_k,
                cfg.long_w,
                cfg.max_occ,
                budget,
            )?;
            log_memory_state("after long build");
            l
        } else {
            crate::kira_info!("[KIRA_INDEX] long index skipped (use --only=short)");
            empty_minimizer_index(cfg.long_k, cfg.long_w, cfg.max_occ)
        };

        crate::kira_info!(
            "[KIRA_INDEX] index assembly done in {:.2}s",
            t0.elapsed().as_secs_f64()
        );
        Ok(Self {
            reference,
            short,
            long,
            mmap: None,
        })
    }

    /// Build a CGK side-index from this `Index`'s reference contigs.
    pub fn build_cgk_index(
        &self,
        seed: u64,
        window_len: usize,
        stride: usize,
        n_banks: usize,
    ) -> crate::alignment::cgk::CgkIndex {
        let scheme = crate::alignment::cgk::FingerprintScheme::new(seed, window_len, n_banks);
        let seqs: Vec<(u32, &[u8])> = self
            .reference
            .sequences
            .iter()
            .enumerate()
            .map(|(i, s)| (i as u32, s.bases(self.mmap_bytes())))
            .collect();
        crate::alignment::cgk::CgkIndex::build_from_sequences(scheme, stride, seqs)
    }

    /// Build a SimHash-LSH side-index from this `Index`'s reference contigs.
    pub fn build_lsh_index(
        &self,
        window_len: usize,
        stride: usize,
        top_bits: u32,
    ) -> crate::index::lsh::LshIndex {
        let seqs: Vec<(u32, &[u8])> = self
            .reference
            .sequences
            .iter()
            .enumerate()
            .map(|(i, s)| (i as u32, s.bases(self.mmap_bytes())))
            .collect();
        crate::index::lsh::LshIndex::build_parallel(seqs, window_len, stride, top_bits)
    }

    /// Convenience: build the LSH index AND owned base copies, and install
    /// it as the process-global rescue. Returns the total entry count for
    /// telemetry.
    #[allow(clippy::too_many_arguments)]
    pub fn install_lsh_rescue(
        &self,
        cfg: crate::alignment::AlignmentConfig,
        window_len: usize,
        stride: usize,
        top_bits: u32,
        max_candidates: usize,
        max_lsh_hamming: u32,
        max_window_mismatches: u32,
    ) -> Result<usize> {
        let index = self.build_lsh_index(window_len, stride, top_bits);
        let entries = index.entry_count();
        let ref_bases: Vec<Vec<u8>> = self
            .reference
            .sequences
            .iter()
            .map(|s| s.bases(self.mmap_bytes()).to_vec())
            .collect();
        let rescue = crate::alignment::lsh_rescue::LshRescue {
            index,
            ref_bases,
            cfg,
            max_candidates,
            max_lsh_hamming,
            max_window_mismatches,
        };
        crate::alignment::lsh_rescue::set_global_rescue(rescue)
            .map_err(|e| anyhow::anyhow!("install LSH rescue: {}", e))?;
        Ok(entries)
    }

    /// Convenience: build the CGK index AND owned base copies.
    #[allow(clippy::too_many_arguments)]
    pub fn install_cgk_rescue(
        &self,
        cfg: crate::alignment::AlignmentConfig,
        seed: u64,
        window_len: usize,
        stride: usize,
        n_banks: usize,
        max_candidates: usize,
        min_bank_hits: u32,
    ) -> Result<usize> {
        let index = self.build_cgk_index(seed, window_len, stride, n_banks);
        let entries = index.entry_count();
        let ref_bases: Vec<Vec<u8>> = self
            .reference
            .sequences
            .iter()
            .map(|s| s.bases(self.mmap_bytes()).to_vec())
            .collect();
        let rescue = crate::alignment::cgk::CgkRescue {
            index,
            ref_bases,
            cfg,
            max_candidates,
            min_bank_hits,
        };
        crate::alignment::cgk::set_global_rescue(rescue)
            .map_err(|e| anyhow::anyhow!("install CGK rescue: {}", e))?;
        Ok(entries)
    }

    pub fn save<P: AsRef<Path>>(&self, path: P) -> Result<()> {
        let path = path.as_ref();
        let parent = path
            .parent()
            .filter(|p| !p.as_os_str().is_empty())
            .unwrap_or(Path::new("."));
        let mut builder = tempfile::Builder::new();
        builder.prefix(".kira-index-");
        #[cfg(unix)]
        let previous_permissions = {
            use std::os::unix::fs::PermissionsExt;
            builder.permissions(std::fs::Permissions::from_mode(0o666));
            match std::fs::metadata(path) {
                Ok(metadata) => Some(metadata.permissions()),
                Err(error) if error.kind() == std::io::ErrorKind::NotFound => None,
                Err(error) => return Err(error).context("read existing index permissions"),
            }
        };
        let mut temporary = builder.tempfile_in(parent).context("create index file")?;
        let mut cursor = BufWriter::with_capacity(64 * 1024, temporary.as_file_mut());

        let uses_phastr = [&self.short, &self.long]
            .iter()
            .any(|idx| matches!(idx.data.hash_lookup, Some(HashLookup::PhastR(..))));
        let (magic, version) = if uses_phastr {
            (INDEX_MAGIC, INDEX_VERSION)
        } else {
            (INDEX_MAGIC_LEGACY_V4, 4)
        };
        cursor.write_all(magic)?;
        write_u32(&mut cursor, version)?;

        write_u32(&mut cursor, self.reference.sequences.len() as u32)?;
        for seq in &self.reference.sequences {
            write_bytes(&mut cursor, seq.name.as_bytes())?;
            let bases = seq.bases(self.mmap_bytes());
            write_bytes(&mut cursor, bases)?;
        }

        write_minimizer_index(&mut cursor, &self.short, self.mmap_bytes())?;
        write_minimizer_index(&mut cursor, &self.long, self.mmap_bytes())?;
        cursor.flush().context("flush index writer")?;
        drop(cursor);
        #[cfg(unix)]
        if let Some(permissions) = previous_permissions {
            temporary
                .as_file()
                .set_permissions(permissions)
                .context("preserve index permissions")?;
        }
        temporary.as_file().sync_all().context("sync index file")?;
        temporary
            .persist(path)
            .map_err(|e| e.error)
            .context("publish index file")?;
        Ok(())
    }

    pub fn load<P: AsRef<Path>>(path: P) -> Result<Self> {
        let file = File::open(path.as_ref()).context("open index file")?;
        let mmap = Arc::new(unsafe { Mmap::map(&file).context("mmap index for read")? });
        let mut cursor = Cursor::new(&mmap[..]);
        let file_len = mmap.len() as u64;

        let mut magic = [0u8; 8];
        cursor.read_exact(&mut magic).context("read index magic")?;
        let is_v2 = &magic == INDEX_MAGIC_LEGACY_V2;
        let is_v3 = &magic == INDEX_MAGIC_LEGACY_V3;
        let is_v4 = &magic == INDEX_MAGIC_LEGACY_V4;
        let is_v5 = &magic == INDEX_MAGIC;
        if !is_v2 && !is_v3 && !is_v4 && !is_v5 {
            anyhow::bail!(
                "invalid index magic {:?} (expected KIRAIDX2 through KIRAIDX5); \
                 rebuild the index with the current binary",
                std::str::from_utf8(&magic).unwrap_or("<non-utf8>"),
            );
        }
        let version = read_u32(&mut cursor)?;
        let expected_version = if is_v2 {
            2
        } else if is_v3 {
            3
        } else if is_v4 {
            4
        } else {
            INDEX_VERSION
        };
        if version != expected_version {
            anyhow::bail!(
                "unsupported index version {} for magic {:?}",
                version,
                std::str::from_utf8(&magic).unwrap_or("<non-utf8>"),
            );
        }
        if is_v2 {
            crate::kira_info!(
                "[KIRA_INDEX] loading legacy KIRAIDX2 index (sorted-array variant unavailable; \
                 layout is otherwise compatible)"
            );
        }

        let seq_count = read_u32(&mut cursor)? as usize;
        if seq_count > mmap.len() / 8 {
            anyhow::bail!("invalid index: sequence count {seq_count} exceeds file bounds");
        }
        let mut sequences = Vec::with_capacity(seq_count);
        let mut names = std::collections::HashSet::with_capacity(seq_count);
        for _ in 0..seq_count {
            let mut name =
                String::from_utf8(read_bytes_bounded(&mut cursor, file_len, "sequence name")?)
                    .context("decode seq name")?;
            let canonical_name = crate::io::canonical_contig_name(&name);
            crate::io::check_contig_name(canonical_name, &mut names)?;
            name.truncate(canonical_name.len());
            let bases_len = read_u32(&mut cursor)? as usize;
            let bases_offset = cursor.position() as usize;
            checked_advance(&mut cursor, bases_len, file_len, "reference bases")?;
            sequences.push(RefSeq {
                name,
                bases: RefBases::Mmap {
                    offset: bases_offset,
                    len: bases_len,
                },
            });
        }

        let reference = Reference { sequences };
        let short = read_minimizer_index_mmap(&mut cursor, file_len, version)?;
        let long = read_minimizer_index_mmap(&mut cursor, file_len, version)?;
        if cursor.position() != file_len {
            anyhow::bail!(
                "invalid index: {} trailing byte(s)",
                file_len.saturating_sub(cursor.position())
            );
        }
        Ok(Self {
            reference,
            short,
            long,
            mmap: Some(mmap),
        })
    }
}

/// Build an empty MinimizerIndex used when the caller asks us to skip building a sub-index.
fn empty_minimizer_index(k: usize, w: usize, max_occ: usize) -> MinimizerIndex {
    MinimizerIndex {
        k,
        w,
        max_occ,
        hot_cache: None,
        data: Arc::new(MinimizerTableData {
            hash_lookup: None,
            bucket_counts: OffsetStorage::Owned(Vec::new()),
            bucket_offsets: OffsetStorage::Owned(vec![0u32]),
            flat_occs: OccStorage::Owned(Vec::new()),
            repeat_rescue: None,
        }),
    }
}

/// Hash lookup kinds in the on-disk sub-index.
const LOOKUP_KIND_NONE: u32 = 0;
const LOOKUP_KIND_MPH: u32 = 1;
const LOOKUP_KIND_SORTED: u32 = 2;
const LOOKUP_KIND_PHASTR: u32 = 3;

fn write_minimizer_index<W: Write + Seek>(
    writer: &mut W,
    idx: &MinimizerIndex,
    mmap: Option<&[u8]>,
) -> Result<()> {
    write_u32(writer, idx.k as u32)?;
    write_u32(writer, idx.w as u32)?;
    write_u32(writer, idx.max_occ as u32)?;

    match idx.data.hash_lookup.as_ref() {
        Some(HashLookup::Mph(mph)) => {
            write_u32(writer, LOOKUP_KIND_MPH)?;
            let length_position = writer.stream_position()?;
            write_u64(writer, 0)?;
            let payload_start = writer.stream_position()?;
            mph.write_to(&mut *writer).context("write MPH blob")?;
            let payload_end = writer.stream_position()?;
            writer.seek(SeekFrom::Start(length_position))?;
            write_u64(writer, payload_end - payload_start)?;
            writer.seek(SeekFrom::Start(payload_end))?;
        }
        Some(HashLookup::PhastR(index, buckets)) => {
            write_u32(writer, LOOKUP_KIND_PHASTR)?;
            write_u64(writer, index.len() as u64)?;
            if let Some(buckets) = buckets {
                let mut keys = vec![0; index.len()];
                for (&key, &bucket) in index.keys_by_slot().iter().zip(buckets) {
                    keys[bucket as usize] = key;
                }
                for key in keys {
                    write_u64(writer, key)?;
                }
            } else {
                for &key in index.keys_by_slot() {
                    write_u64(writer, key)?;
                }
            }
        }
        Some(HashLookup::Sorted(arr)) => {
            write_u32(writer, LOOKUP_KIND_SORTED)?;
            write_u64(writer, arr.len() as u64)?;
            for h in arr {
                writer
                    .write_all(&h.to_le_bytes())
                    .context("write sorted hash")?;
            }
        }
        None => {
            write_u32(writer, LOOKUP_KIND_NONE)?;
        }
    }

    write_u64(writer, idx.data.bucket_counts.len() as u64)?;
    for i in 0..idx.data.bucket_counts.len() {
        write_u32(writer, idx.data.bucket_counts.get(i, mmap))?;
    }

    let n_offsets = idx.data.bucket_offsets.len();
    write_u64(writer, n_offsets as u64)?;
    for i in 0..n_offsets {
        let v = idx.data.bucket_offsets.get(i, mmap);
        write_u32(writer, v)?;
    }
    let n_occs = if n_offsets == 0 {
        0
    } else {
        idx.data.bucket_offsets.get(n_offsets - 1, mmap) as usize
    };
    write_u64(writer, n_occs as u64)?;
    for i in 0..n_occs {
        let occ = idx.data.flat_occs.get(i, mmap);
        write_u32(writer, occ.ref_id)?;
        write_u32(writer, occ.pos)?;
        write_u8(writer, strand_to_u8(occ.strand))?;
        writer.write_all(&[0u8, 0u8, 0u8])?;
    }
    write_u32(writer, u32::from(idx.data.repeat_rescue.is_some()))?;
    if let Some(rescue) = idx.data.repeat_rescue.as_ref() {
        rescue.write(writer, mmap)?;
    }
    Ok(())
}

fn read_minimizer_index_mmap<R: Read + Seek>(
    reader: &mut R,
    file_len: u64,
    version: u32,
) -> Result<MinimizerIndex> {
    let has_repeat_rescue = version >= 4;
    let k = read_u32(reader)? as usize;
    let w = read_u32(reader)? as usize;
    let max_occ = read_u32(reader)? as usize;
    if k == 0 || k >= 32 || w == 0 {
        anyhow::bail!("invalid minimizer parameters in index: k={k}, w={w}");
    }

    let lookup_kind = read_u32(reader)?;
    let hash_lookup = match lookup_kind {
        LOOKUP_KIND_NONE => None,
        LOOKUP_KIND_MPH => {
            let blob_len = read_u64(reader)? as usize;
            ensure_remaining(reader, blob_len, file_len, "MPH blob")?;
            let mut blob = vec![0u8; blob_len];
            reader.read_exact(&mut blob).context("read MPH blob")?;
            Some(HashLookup::Mph(
                kira_kv_engine::Index::from_bytes(&blob)
                    .map_err(|e| anyhow::anyhow!("MPH deserialize: {e:?}"))?,
            ))
        }
        LOOKUP_KIND_SORTED => {
            let n_keys = read_u64(reader)? as usize;
            let key_bytes = n_keys
                .checked_mul(8)
                .ok_or_else(|| anyhow::anyhow!("sorted hash table size overflow"))?;
            ensure_remaining(reader, key_bytes, file_len, "sorted hash table")?;
            let mut arr = Vec::with_capacity(n_keys);
            let mut buf = [0u8; 8];
            for _ in 0..n_keys {
                reader.read_exact(&mut buf).context("read sorted hash")?;
                arr.push(u64::from_le_bytes(buf));
            }
            Some(HashLookup::Sorted(arr))
        }
        LOOKUP_KIND_PHASTR if version >= 5 => {
            let n_keys = usize::try_from(read_u64(reader)?)?;
            anyhow::ensure!(n_keys <= u32::MAX as usize, "too many PHastR keys");
            let bytes = n_keys
                .checked_mul(8)
                .context("PHastR key table size overflow")?;
            ensure_remaining(reader, bytes, file_len, "PHastR keys")?;
            let mut keys = Vec::with_capacity(n_keys);
            for _ in 0..n_keys {
                keys.push(read_u64(reader)?);
            }
            let (index, buckets) = kv::restore_mph(&keys).context("rebuild PHastR")?;
            Some(HashLookup::PhastR(index, buckets))
        }
        other => anyhow::bail!("unknown hash-lookup kind {}", other),
    };

    let bucket_counts = if has_repeat_rescue {
        let n_counts = read_u64(reader)? as usize;
        let count_bytes = n_counts
            .checked_mul(4)
            .ok_or_else(|| anyhow::anyhow!("minimizer count table size overflow"))?;
        ensure_remaining(reader, count_bytes, file_len, "minimizer counts")?;
        let offset = reader.stream_position()? as usize;
        checked_advance(reader, count_bytes, file_len, "minimizer counts")?;
        OffsetStorage::Mmap {
            offset,
            len: n_counts,
        }
    } else {
        OffsetStorage::Owned(Vec::new())
    };

    let n_offsets = read_u64(reader)? as usize;
    if n_offsets == 0 {
        anyhow::bail!("invalid index: minimizer offset table is empty");
    }
    if bucket_counts.len() != n_offsets - 1 && has_repeat_rescue {
        anyhow::bail!("invalid index: minimizer count and offset tables differ in size");
    }
    if let Some(HashLookup::PhastR(index, _)) = &hash_lookup {
        anyhow::ensure!(
            index.len() == n_offsets - 1,
            "PHastR key and bucket counts differ"
        );
    }
    let offsets_bytes = n_offsets
        .checked_mul(4)
        .ok_or_else(|| anyhow::anyhow!("minimizer offset table size overflow"))?;
    ensure_remaining(reader, offsets_bytes, file_len, "minimizer offsets")?;
    let off_offset = reader.stream_position()? as usize;
    let mut previous = 0u32;
    let mut legacy_counts = Vec::with_capacity(if has_repeat_rescue { 0 } else { n_offsets - 1 });
    for i in 0..n_offsets {
        let offset = read_u32(reader)?;
        if i == 0 && offset != 0 {
            anyhow::bail!("invalid index: first minimizer offset is {offset}, expected 0");
        }
        if offset < previous {
            anyhow::bail!("invalid index: minimizer offsets are not monotonic");
        }
        if i > 0 && !has_repeat_rescue {
            legacy_counts.push(offset - previous);
        }
        previous = offset;
    }
    let bucket_counts = if has_repeat_rescue {
        bucket_counts
    } else {
        OffsetStorage::Owned(legacy_counts)
    };
    let bucket_offsets = OffsetStorage::Mmap {
        offset: off_offset,
        len: n_offsets,
    };

    let n_occs = read_u64(reader)? as usize;
    if previous as usize != n_occs {
        anyhow::bail!(
            "invalid index: final bucket offset {} does not equal occurrence count {n_occs}",
            previous
        );
    }
    let occ_bytes = n_occs
        .checked_mul(OCC_DISK_SIZE)
        .ok_or_else(|| anyhow::anyhow!("occurrence table size overflow"))?;
    ensure_remaining(reader, occ_bytes, file_len, "occurrence table")?;
    let occ_offset = reader.stream_position()? as usize;
    checked_advance(reader, occ_bytes, file_len, "occurrence table")?;
    let flat_occs = OccStorage::Mmap { offset: occ_offset };
    let repeat_rescue = if has_repeat_rescue {
        match read_u32(reader)? {
            0 => None,
            1 => Some(RepeatRescueIndex::read(reader, file_len)?),
            other => anyhow::bail!("invalid repeat-rescue presence marker {other}"),
        }
    } else {
        None
    };

    Ok(MinimizerIndex {
        k,
        w,
        max_occ,
        hot_cache: None,
        data: Arc::new(MinimizerTableData {
            hash_lookup,
            bucket_counts,
            bucket_offsets,
            flat_occs,
            repeat_rescue,
        }),
    })
}

fn ensure_remaining<R: Seek>(
    reader: &mut R,
    bytes: usize,
    file_len: u64,
    label: &str,
) -> Result<()> {
    let start = reader.stream_position()?;
    let end = start
        .checked_add(bytes as u64)
        .ok_or_else(|| anyhow::anyhow!("invalid index: {label} range overflow"))?;
    if end > file_len {
        anyhow::bail!("invalid index: {label} ends at byte {end}, file has {file_len} bytes");
    }
    Ok(())
}

fn checked_advance<R: Seek>(
    reader: &mut R,
    bytes: usize,
    file_len: u64,
    label: &str,
) -> Result<()> {
    ensure_remaining(reader, bytes, file_len, label)?;
    let end = reader
        .stream_position()?
        .checked_add(bytes as u64)
        .ok_or_else(|| anyhow::anyhow!("invalid index: {label} range overflow"))?;
    reader.seek(SeekFrom::Start(end))?;
    Ok(())
}

fn read_bytes_bounded<R: Read + Seek>(
    reader: &mut R,
    file_len: u64,
    label: &str,
) -> Result<Vec<u8>> {
    let len = read_u32(reader)? as usize;
    ensure_remaining(reader, len, file_len, label)?;
    let mut buf = vec![0u8; len];
    reader
        .read_exact(&mut buf)
        .with_context(|| format!("read {label}"))?;
    Ok(buf)
}

/// Half of the physical RAM, in bytes — the cap we let the chunked index builder spend on its.
fn ram_half_budget_bytes() -> usize {
    if let Ok(s) = std::env::var("KIRA_INDEX_RAM_MB")
        && let Ok(mb) = s.parse::<usize>()
    {
        return mb.saturating_mul(1024 * 1024);
    }
    let Ok(mut sys) = sysinfo::System::new() else {
        return 1 << 30;
    };
    sys.refresh_memory();
    let raw_total = sys.total_memory() as usize;
    let total_bytes = if raw_total < (1 << 30) {
        raw_total.saturating_mul(1024) // looked like kB
    } else {
        raw_total
    };
    (total_bytes / 2).max(1 << 30) // never go below 1 GB regardless of probe
}

/// Print current process / system memory utilisation.
fn log_memory_state(label: &str) {
    let Ok(mut sys) = sysinfo::System::new() else {
        return;
    };
    sys.refresh_memory();
    let raw_used = sys.used_memory() as usize;
    let raw_total = sys.total_memory() as usize;
    let (used_mb, total_mb) = if raw_total < (1 << 30) {
        (raw_used / 1024, raw_total / 1024)
    } else {
        (raw_used / (1024 * 1024), raw_total / (1024 * 1024))
    };
    crate::kira_info!(
        "[KIRA_INDEX] mem [{label}]: used={}MB / total={}MB ({}%)",
        used_mb,
        total_mb,
        used_mb
            .saturating_mul(100)
            .checked_div(total_mb)
            .unwrap_or(0)
    );
}

fn write_u32<W: Write>(writer: &mut W, value: u32) -> Result<()> {
    writer
        .write_all(&value.to_le_bytes())
        .context("write u32")?;
    Ok(())
}

fn read_u32<R: Read>(reader: &mut R) -> Result<u32> {
    let mut buf = [0u8; 4];
    reader.read_exact(&mut buf).context("read u32")?;
    Ok(u32::from_le_bytes(buf))
}

fn write_u64<W: Write>(writer: &mut W, value: u64) -> Result<()> {
    writer
        .write_all(&value.to_le_bytes())
        .context("write u64")?;
    Ok(())
}

fn read_u64<R: Read>(reader: &mut R) -> Result<u64> {
    let mut buf = [0u8; 8];
    reader.read_exact(&mut buf).context("read u64")?;
    Ok(u64::from_le_bytes(buf))
}

fn write_u8<W: Write>(writer: &mut W, value: u8) -> Result<()> {
    writer.write_all(&[value]).context("write u8")?;
    Ok(())
}

fn write_bytes<W: Write>(writer: &mut W, bytes: &[u8]) -> Result<()> {
    write_u32(writer, bytes.len() as u32)?;
    writer.write_all(bytes).context("write bytes")?;
    Ok(())
}

fn strand_to_u8(strand: Strand) -> u8 {
    match strand {
        Strand::Forward => 0,
        Strand::Reverse => 1,
    }
}

fn u8_to_strand(v: u8) -> Strand {
    if v == 0 {
        Strand::Forward
    } else {
        Strand::Reverse
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn reference(seq: &[u8]) -> Reference {
        Reference {
            sequences: vec![RefSeq {
                name: "chr1".to_string(),
                bases: RefBases::Owned(seq.to_vec()),
            }],
        }
    }

    #[test]
    fn equal_index_profiles_share_data_and_keep_both_serialized_tables() {
        let bases = b"ACTCTGCTAGCAGATCGATCGAAATCCGTCAGGGTCATG";
        let cfg = IndexConfig {
            short_k: 5,
            long_k: 5,
            short_w: 2,
            long_w: 2,
            ..IndexConfig::default()
        };
        let mut index = Index::try_build(reference(bases), cfg).unwrap();
        assert!(Arc::ptr_eq(&index.short.data, &index.long.data));
        index.short.build_hot_cache(None, 2, 128);
        assert!(index.short.hot_cache.is_some());
        assert!(index.long.hot_cache.is_none());

        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("both.kiraidx");
        index.save(&path).unwrap();
        let loaded = Index::load(&path).unwrap();
        for m in minimizers(bases, &MinimizerConfig { k: 5, w: 2 }) {
            let expected = occurrences(&index.short, m.hash);
            assert!(!expected.is_empty());
            for table in [&loaded.short, &loaded.long] {
                let mut actual = Vec::new();
                loaded.for_each_occ(table, m.hash, |o| {
                    actual.push((o.ref_id, o.pos, strand_to_u8(o.strand)))
                });
                actual.sort_unstable();
                assert_eq!(actual, expected);
            }
        }
        let different =
            Index::try_build(reference(bases), IndexConfig { long_w: 3, ..cfg }).unwrap();
        assert!(!Arc::ptr_eq(&different.short.data, &different.long.data));
    }

    fn occurrences(index: &MinimizerIndex, hash: u64) -> Vec<(u32, u32, u8)> {
        let mut out = Vec::new();
        index.for_each_occ(None, hash, &mut |occ| {
            out.push((
                occ.ref_id,
                occ.pos,
                u8::from(matches!(occ.strand, Strand::Reverse)),
            ));
        });
        out.sort_unstable();
        out
    }

    fn write_legacy_v3_minimizer_index(writer: &mut impl Write, idx: &MinimizerIndex) {
        write_u32(writer, idx.k as u32).unwrap();
        write_u32(writer, idx.w as u32).unwrap();
        write_u32(writer, idx.max_occ as u32).unwrap();
        match idx.data.hash_lookup.as_ref() {
            Some(HashLookup::Mph(mph)) => {
                write_u32(writer, LOOKUP_KIND_MPH).unwrap();
                let blob = mph.to_bytes().unwrap();
                write_u64(writer, blob.len() as u64).unwrap();
                writer.write_all(&blob).unwrap();
            }
            Some(HashLookup::PhastR(index, _)) => {
                // This fixture contains one hash, so the legacy MPH has the same bucket ID.
                assert_eq!(index.len(), 1);
                let mph = kira_kv_engine::IndexBuilder::new()
                    .build_index_ref(&[index.keys_by_slot()[0].to_le_bytes()])
                    .unwrap();
                let blob = mph.to_bytes().unwrap();
                write_u32(writer, LOOKUP_KIND_MPH).unwrap();
                write_u64(writer, blob.len() as u64).unwrap();
                writer.write_all(&blob).unwrap();
            }
            Some(HashLookup::Sorted(hashes)) => {
                write_u32(writer, LOOKUP_KIND_SORTED).unwrap();
                write_u64(writer, hashes.len() as u64).unwrap();
                for hash in hashes {
                    writer.write_all(&hash.to_le_bytes()).unwrap();
                }
            }
            None => write_u32(writer, LOOKUP_KIND_NONE).unwrap(),
        }
        write_u64(writer, idx.data.bucket_offsets.len() as u64).unwrap();
        for i in 0..idx.data.bucket_offsets.len() {
            write_u32(writer, idx.data.bucket_offsets.get(i, None)).unwrap();
        }
        let n_occs = idx
            .data
            .bucket_offsets
            .get(idx.data.bucket_offsets.len() - 1, None) as usize;
        write_u64(writer, n_occs as u64).unwrap();
        for i in 0..n_occs {
            let occ = idx.data.flat_occs.get(i, None);
            write_u32(writer, occ.ref_id).unwrap();
            write_u32(writer, occ.pos).unwrap();
            write_u8(writer, strand_to_u8(occ.strand)).unwrap();
            writer.write_all(&[0; 3]).unwrap();
        }
    }

    #[test]
    fn repetitive_bucket_retains_only_cap_plus_sentinel() {
        let reference = reference(b"AAAAAAAAAAAAAAAA");
        let index = MinimizerIndex::build_with_budget(&reference, 3, 2, 3, usize::MAX);
        let hash = minimizers(
            reference.sequences[0].bases(None),
            &MinimizerConfig { k: 3, w: 2 },
        )[0]
        .hash;
        assert_eq!(index.bucket_len(None, hash), Some(4));
        let true_count = minimizers(
            reference.sequences[0].bases(None),
            &MinimizerConfig { k: 3, w: 2 },
        )
        .iter()
        .filter(|m| m.hash == hash)
        .count();
        assert_eq!(index.bucket_count(None, hash), Some(true_count as u32));
        assert!(true_count > 4);
    }

    #[test]
    fn flat_min_preserves_full_u32_coordinate() {
        let packed = FlatMin::pack(7, 123, u32::MAX, Strand::Reverse);
        let occ = packed.to_occ();
        assert_eq!(occ.ref_id, 123);
        assert_eq!(occ.pos, u32::MAX);
        std::assert_matches!(occ.strand, Strand::Reverse);
    }

    /// Over-cap buckets keep a deterministic `max_occ + 1` subset in both
    /// builders: the sentinel length marks the bucket as too repetitive and
    /// the retained records are the lowest `(strand, pos)` ones.
    #[test]
    fn over_cap_buckets_are_truncated_identically_by_both_builders() {
        // "ACGTA" repeated 12 times: every k=5 window recurs 12 times.
        let unit = b"ACGTA";
        let mut bases = Vec::new();
        for _ in 0..12 {
            bases.extend_from_slice(unit);
        }
        bases.extend_from_slice(b"TTGCAGGCTTAC");
        let reference = reference(&bases);
        let cfg = MinimizerConfig { k: 5, w: 3 };
        let max_occ = 3;
        let in_memory =
            MinimizerIndex::build_with_budget(&reference, cfg.k, cfg.w, max_occ, usize::MAX);
        let external =
            MinimizerIndex::build_external(&reference, cfg, cfg.k, cfg.w, max_occ, 1).unwrap();
        let mut hashes: Vec<u64> = minimizers(reference.sequences[0].bases(None), &cfg)
            .into_iter()
            .map(|m| m.hash)
            .collect();
        hashes.sort_unstable();
        hashes.dedup();
        let uncapped =
            MinimizerIndex::build_with_budget(&reference, cfg.k, cfg.w, 1_000, usize::MAX);
        // Raw (unsorted) bucket contents as (strand, pos) in stored order.
        let raw = |index: &MinimizerIndex, hash: u64| -> Vec<(u8, u32)> {
            let mut out = Vec::new();
            index.for_each_occ(None, hash, &mut |occ| {
                out.push((u8::from(matches!(occ.strand, Strand::Reverse)), occ.pos));
            });
            out
        };
        let mut saw_truncated = false;
        for hash in hashes {
            let a = raw(&in_memory, hash);
            let b = raw(&external, hash);
            assert_eq!(a, b, "hash {hash}");
            assert!(a.len() <= max_occ + 1, "bucket exceeds the sentinel length");
            let mut all = raw(&uncapped, hash);
            assert_eq!(in_memory.bucket_count(None, hash), Some(all.len() as u32));
            assert_eq!(external.bucket_count(None, hash), Some(all.len() as u32));
            if all.len() > max_occ {
                saw_truncated = true;
                assert_eq!(a.len(), max_occ + 1, "sentinel length for hash {hash}");
                all.sort_unstable();
                all.truncate(max_occ + 1);
                assert_eq!(
                    a, all,
                    "retained subset must be the lowest (strand, pos) records"
                );
            }
        }
        assert!(
            saw_truncated,
            "test reference must contain an over-cap bucket"
        );
    }

    #[test]
    fn index_runs_merge_across_multiple_passes() {
        let dir = tempfile::tempdir().unwrap();
        let mut paths = Vec::new();
        for i in 0..9u32 {
            let path = dir.path().join(format!("source-{i}"));
            let mut items = [FlatMin {
                hash: 10 - u64::from(i),
                ref_strand: i,
                pos: 5,
            }];
            write_sorted_run(&path, &mut items).unwrap();
            paths.push(path);
        }
        let paths = bound_run_fan_in(dir.path(), "test", paths, 2).unwrap();
        assert!(paths.len() <= 2);
        let mut merged = SortedRuns::open(&paths).unwrap();
        for hash in 2..=10 {
            let item = merged.next().unwrap().unwrap();
            assert_eq!(
                (item.hash, item.ref_strand, item.pos),
                (hash, (10 - hash) as u32, 5)
            );
        }
        assert!(merged.next().unwrap().is_none());
    }

    #[test]
    fn external_builder_matches_in_memory_buckets() {
        let reference = reference(b"ACGTTGCATGTCGCATGATGCATGAGAGCTACGTTGCATGTCGCATGATG");
        let cfg = MinimizerConfig { k: 5, w: 4 };
        let in_memory = MinimizerIndex::build_with_budget(&reference, cfg.k, cfg.w, 4, usize::MAX);
        let external = MinimizerIndex::build_external(&reference, cfg, cfg.k, cfg.w, 4, 1).unwrap();
        let mut hashes: Vec<u64> = minimizers(reference.sequences[0].bases(None), &cfg)
            .into_iter()
            .map(|m| m.hash)
            .collect();
        hashes.sort_unstable();
        hashes.dedup();
        for hash in hashes {
            assert_eq!(
                occurrences(&external, hash),
                occurrences(&in_memory, hash),
                "hash {hash}"
            );
        }
    }

    #[test]
    fn legacy_v3_index_loads_with_retained_counts_and_without_rescue() {
        let index = Index::build(
            reference(b"AAAAAAAAAAAAAAAA"),
            IndexConfig {
                short_k: 3,
                short_w: 2,
                long_k: 3,
                long_w: 2,
                max_occ: 3,
                build_short: true,
                build_long: true,
            },
        );
        let dir = tempfile::tempdir().expect("tempdir");
        let path = dir.path().join("legacy.kiraidx");
        let mut writer = BufWriter::new(File::create(&path).expect("create legacy index"));
        writer.write_all(INDEX_MAGIC_LEGACY_V3).unwrap();
        write_u32(&mut writer, 3).unwrap();
        write_u32(&mut writer, 1).unwrap();
        write_bytes(&mut writer, b"chr1").unwrap();
        write_bytes(&mut writer, b"AAAAAAAAAAAAAAAA").unwrap();
        write_legacy_v3_minimizer_index(&mut writer, &index.short);
        write_legacy_v3_minimizer_index(&mut writer, &index.long);
        writer.flush().unwrap();

        let loaded = Index::load(path).expect("load legacy index");
        let hash = minimizers(b"AAAAAAAAAAAAAAAA", &MinimizerConfig { k: 3, w: 2 })[0].hash;
        assert_eq!(loaded.bucket_len(&loaded.short, hash), Some(4));
        assert_eq!(loaded.bucket_count(&loaded.short, hash), Some(4));
        assert_eq!(loaded.repeat_rescue_extension(&loaded.short), None);
    }

    #[test]
    fn repeat_rescue_matches_external_builder_and_survives_mmap_round_trip() {
        let mut state = 0x1234_5678_9abc_def0u64;
        let seq: Vec<u8> = (0..300)
            .map(|_| {
                state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
                b"ACGT"[(state >> 32) as usize % 4]
            })
            .collect();
        let reference = Reference {
            sequences: (0..6)
                .map(|i| RefSeq {
                    name: format!("copy{i}"),
                    bases: RefBases::Owned(seq.clone()),
                })
                .collect(),
        };
        let cfg = IndexConfig {
            short_k: 15,
            short_w: 5,
            long_k: 15,
            long_w: 5,
            max_occ: 2,
            build_short: true,
            build_long: false,
        };
        let in_memory = Index::build(reference.clone(), cfg);
        let external = Index {
            reference,
            short: MinimizerIndex::build_external(
                &in_memory.reference,
                MinimizerConfig { k: 15, w: 5 },
                15,
                5,
                2,
                1,
            )
            .unwrap(),
            long: empty_minimizer_index(15, 5, 2),
            mmap: None,
        };
        let dir = tempfile::tempdir().expect("tempdir");
        let path = dir.path().join("repeat.kiraidx");
        in_memory.save(&path).expect("save index");
        let loaded = Index::load(&path).expect("load index");

        fn rescued(index: &Index, hash: u64) -> Vec<(u32, u32, u8)> {
            let mut out = Vec::new();
            if let Some((start, end)) = index.repeat_rescue_bucket(&index.short, hash) {
                for i in start..end {
                    let occ = index.repeat_rescue_occ_at(&index.short, i).unwrap();
                    out.push((occ.ref_id, occ.pos, u8::from(occ.strand == Strand::Reverse)));
                }
            }
            out.sort_unstable();
            out
        }

        let mut saw_rescue = false;
        for m in minimizers(&seq[50..200], &MinimizerConfig { k: 15, w: 5 }) {
            assert_eq!(in_memory.bucket_count(&in_memory.short, m.hash), Some(6));
            assert_eq!(external.bucket_count(&external.short, m.hash), Some(6));
            assert_eq!(loaded.bucket_count(&loaded.short, m.hash), Some(6));
            let Some(hash) = crate::sketch::extended_minimizer_hash(
                &seq[50..200],
                m.pos,
                15,
                m.strand,
                repeat::EXTENSION,
            ) else {
                continue;
            };
            let expected = rescued(&in_memory, hash);
            assert_eq!(rescued(&external, hash), expected);
            assert_eq!(rescued(&loaded, hash), expected);
            saw_rescue |= !expected.is_empty();
        }
        assert!(saw_rescue);
    }
}
