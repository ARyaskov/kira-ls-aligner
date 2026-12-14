//! Batch-level Aho-Corasick exact-match fast path.
//!
//! Building two automata per batch cost more than indexed seeding on the
//! measured short-read workloads. Set `KIRA_AC_DISABLE=0` to opt in.

use std::sync::OnceLock;
use std::sync::atomic::{AtomicUsize, Ordering};

use aho_corasick::{AhoCorasick, AhoCorasickBuilder, MatchKind};
use rayon::prelude::*;

use crate::alignment::AlignmentConfig;
use crate::index::Index;
use crate::seq::reverse_complement_into;
use crate::types::{Alignment, AlignmentKind, CigarKind, CigarOp, MateInfo, ReadRecord};

/// Minimum read length to qualify for AC matching.
/// Below this, the trie produces many spurious matches and the cascade is
/// already cheap.
const MIN_PATTERN_LEN: usize = 30;

/// Maximum read length to qualify for AC matching.
/// Long reads (>1 kb) cost more to scan than to seed.
const MAX_PATTERN_LEN: usize = 1024;

/// Skip AC entirely when the batch has fewer eligible reads than this — the
/// build cost is not amortized.
const MIN_ELIGIBLE_READS: usize = 64;

/// Per-shard reference bytes for the parallel AC scan (adjacent chunks overlap
/// by `MAX_PATTERN_LEN - 1` so boundary-spanning matches aren't missed).
const AC_SCAN_CHUNK: usize = 2 * 1024 * 1024;

/// Per-batch AC scan output, parallel to the input reads slice.
#[derive(Clone, Debug)]
pub struct AcBatchOutput {
    /// `alignments[i]` is non-empty if read `i` had at least one exact-match
    /// hit. Read indices line up 1:1 with the input batch.
    pub alignments: Vec<Vec<Alignment>>,
    /// Diagnostic counters.
    pub stats: AcBatchStats,
}

impl AcBatchOutput {
    /// Empty result — one slot per read, all empty.
    pub fn empty(n_reads: usize) -> Self {
        Self {
            alignments: vec![Vec::new(); n_reads],
            stats: AcBatchStats {
                n_reads,
                ..AcBatchStats::default()
            },
        }
    }

    /// True for reads resolved by AC (alignment slot is non-empty).
    pub fn resolved_mask(&self) -> Vec<bool> {
        self.alignments.iter().map(|v| !v.is_empty()).collect()
    }
}

/// Per-batch counters for the AC stage.
#[derive(Clone, Copy, Debug, Default)]
pub struct AcBatchStats {
    pub n_reads: usize,
    pub reads_eligible: usize,
    pub reads_resolved: usize,
    pub reads_ambiguous: usize,
    pub fwd_hits: usize,
    pub rev_hits: usize,
    pub build_ms: f32,
    pub scan_ms: f32,
}

fn ac_enabled() -> bool {
    static ENABLED: OnceLock<bool> = OnceLock::new();
    *ENABLED.get_or_init(|| {
        let setting = crate::knobs::value("KIRA_AC_DISABLE")
            .ok()
            .and_then(|value| value.trim().parse::<u32>().ok());
        match setting {
            Some(0) => {
                crate::kira_info!("[KIRA_AC] forced ON (KIRA_AC_DISABLE=0)");
                true
            }
            Some(_) => {
                crate::kira_info!("[KIRA_AC] forced OFF (KIRA_AC_DISABLE)");
                false
            }
            None => {
                crate::kira_info!("[KIRA_AC] disabled by default; set KIRA_AC_DISABLE=0 to enable");
                false
            }
        }
    })
}

fn eligible_pattern(read: &ReadRecord) -> bool {
    (MIN_PATTERN_LEN..=MAX_PATTERN_LEN).contains(&read.seq.len()) && !read.seq.contains(&b'N')
}

/// When AC is enabled, scan contigs with forward and reverse-complement
/// automata and emit perfect-match alignments.
///
/// `max_alignments` caps the alignments retained per read (the rest are dropped).
pub fn run(
    reads: &[ReadRecord],
    index: &Index,
    cfg: AlignmentConfig,
    max_alignments: usize,
) -> AcBatchOutput {
    if reads.is_empty() || !ac_enabled() {
        return AcBatchOutput::empty(reads.len());
    }
    run_enabled(reads, index, cfg, max_alignments)
}

/// Search only reads that have no indexed placement. An explicit AC rescue
/// request still applies to a single eligible read left after indexed alignment.
pub(crate) fn rescue_missing(
    reads: &[ReadRecord],
    alignments: &mut [Vec<Alignment>],
    index: &Index,
    cfg: AlignmentConfig,
    max_alignments: usize,
) -> AcBatchStats {
    debug_assert_eq!(reads.len(), alignments.len());
    let empty_stats = AcBatchStats {
        n_reads: reads.len(),
        ..AcBatchStats::default()
    };
    if reads.is_empty() || !ac_enabled() {
        return empty_stats;
    }
    let missing: Vec<_> = alignments
        .iter()
        .enumerate()
        .filter_map(|(i, placements)| placements.is_empty().then_some(i))
        .collect();
    if missing.is_empty() {
        return empty_stats;
    }

    let out = scan(
        missing.iter().map(|&i| &reads[i]),
        index,
        cfg,
        max_alignments,
        1,
    );
    for (read_idx, mut hits) in missing.into_iter().zip(out.alignments) {
        for hit in &mut hits {
            hit.kind = AlignmentKind::Rescued;
        }
        alignments[read_idx] = hits;
    }
    AcBatchStats {
        n_reads: reads.len(),
        ..out.stats
    }
}

fn run_enabled(
    reads: &[ReadRecord],
    index: &Index,
    cfg: AlignmentConfig,
    max_alignments: usize,
) -> AcBatchOutput {
    scan(reads.iter(), index, cfg, max_alignments, MIN_ELIGIBLE_READS)
}

fn scan<'a>(
    reads: impl ExactSizeIterator<Item = &'a ReadRecord>,
    index: &Index,
    cfg: AlignmentConfig,
    max_alignments: usize,
    min_patterns: usize,
) -> AcBatchOutput {
    let mut out = AcBatchOutput::empty(reads.len());
    let t_build = std::time::Instant::now();

    let mut fwd_patterns: Vec<&[u8]> = Vec::with_capacity(reads.len());
    let mut fwd_to_read: Vec<usize> = Vec::with_capacity(reads.len());
    let mut rc_buffers: Vec<Vec<u8>> = Vec::with_capacity(reads.len());
    let mut rc_to_read: Vec<usize> = Vec::with_capacity(reads.len());

    for (idx, read) in reads.enumerate() {
        let len = read.seq.len();
        if !eligible_pattern(read) {
            continue;
        }
        fwd_patterns.push(read.seq.as_slice());
        fwd_to_read.push(idx);
        let mut rc = Vec::with_capacity(len);
        reverse_complement_into(&read.seq, &mut rc);
        rc_buffers.push(rc);
        rc_to_read.push(idx);
    }
    out.stats.reads_eligible = fwd_patterns.len();

    if fwd_patterns.len() < min_patterns {
        return out;
    }

    let rc_patterns: Vec<&[u8]> = rc_buffers.iter().map(|v| v.as_slice()).collect();

    // fwd/rev automata are independent — build concurrently.
    let (ac_fwd_opt, ac_rev_opt) =
        rayon::join(|| build_ac(&fwd_patterns), || build_ac(&rc_patterns));
    let (ac_fwd, ac_rev) = match (ac_fwd_opt, ac_rev_opt) {
        (Some(f), Some(r)) => (f, r),
        _ => return out,
    };

    out.stats.build_ms = t_build.elapsed().as_secs_f64() as f32 * 1000.0;
    let t_scan = std::time::Instant::now();

    let n_contigs = index.reference.sequences.len();

    // Flat (ref_id, chunk) work list so the scan uses all cores regardless of
    // contig count/size (per-contig parallelism starves on single-chromosome refs).
    let overlap = MAX_PATTERN_LEN - 1;
    let mut work: Vec<(u32, usize)> = Vec::new();
    for ref_id in 0..n_contigs {
        let len = index.ref_bases(ref_id).len();
        let mut c0 = 0usize;
        while c0 < len {
            work.push((ref_id as u32, c0));
            c0 += AC_SCAN_CHUNK;
        }
    }

    let fwd_counter = AtomicUsize::new(0);
    let rev_counter = AtomicUsize::new(0);

    // Each chunk owns match-starts in [c0, c0+owned_len); the +overlap tail lets
    // an in-range match complete, starts past it go to the next chunk (no dup/miss).
    // Sort key (ref_id,is_rev,start) replays serial order so the merge is identical.
    let mut hits: Vec<((u32, u8, u32), usize, Alignment)> = work
        .into_par_iter()
        .flat_map_iter(|(ref_id, c0)| {
            let ref_bases = index.ref_bases(ref_id as usize);
            let len = ref_bases.len();
            let owned_len = AC_SCAN_CHUNK.min(len - c0);
            let slice_end = (c0 + AC_SCAN_CHUNK + overlap).min(len);
            let slice = &ref_bases[c0..slice_end];
            let mut local: Vec<((u32, u8, u32), usize, Alignment)> = Vec::new();
            let mut fwd_local = 0usize;
            let mut rev_local = 0usize;

            for mat in ac_fwd.find_overlapping_iter(slice) {
                if mat.start() >= owned_len {
                    continue;
                }
                let read_idx = fwd_to_read[mat.pattern().as_usize()];
                let ref_start = (c0 + mat.start()) as u32;
                let aln = make_perfect_match(ref_id, ref_start, &slice[mat.range()], false, cfg);
                local.push(((ref_id, 0, ref_start), read_idx, aln));
                fwd_local += 1;
            }

            for mat in ac_rev.find_overlapping_iter(slice) {
                if mat.start() >= owned_len {
                    continue;
                }
                let read_idx = rc_to_read[mat.pattern().as_usize()];
                let ref_start = (c0 + mat.start()) as u32;
                let aln = make_perfect_match(ref_id, ref_start, &slice[mat.range()], true, cfg);
                local.push(((ref_id, 1, ref_start), read_idx, aln));
                rev_local += 1;
            }

            fwd_counter.fetch_add(fwd_local, Ordering::Relaxed);
            rev_counter.fetch_add(rev_local, Ordering::Relaxed);
            local
        })
        .collect();

    out.stats.fwd_hits = fwd_counter.load(Ordering::Relaxed);
    out.stats.rev_hits = rev_counter.load(Ordering::Relaxed);

    hits.sort_unstable_by_key(|(key, read_idx, _)| (*read_idx, *key));
    // A palindromic read is found by both forward and reverse automata at the
    // same locus. That is one genomic placement, not a two-locus ambiguity.
    hits.dedup_by(|a, b| a.1 == b.1 && a.0.0 == b.0.0 && a.0.2 == b.0.2);
    out.stats.scan_ms = t_scan.elapsed().as_secs_f64() as f32 * 1000.0;

    let cap = max_alignments.max(1);
    let mut start = 0usize;
    while start < hits.len() {
        let read_idx = hits[start].1;
        let mut end = start + 1;
        while end < hits.len() && hits[end].1 == read_idx {
            end += 1;
        }
        let placements = end - start;
        if placements == 1 || cap > 1 {
            out.alignments[read_idx].extend(
                hits[start..end]
                    .iter()
                    .take(cap)
                    .map(|(_, _, aln)| aln.clone()),
            );
        } else {
            // A top-1 exact shortcut has no evidence for choosing among equal
            // placements. Leave it unresolved so indexed chaining can compute
            // repeat evidence and an honest second-best/MAPQ.
            out.stats.reads_ambiguous += 1;
        }
        start = end;
    }

    out.stats.reads_resolved = out.alignments.iter().filter(|v| !v.is_empty()).count();
    out
}

fn build_ac(patterns: &[&[u8]]) -> Option<AhoCorasick> {
    if patterns.is_empty() {
        return None;
    }
    AhoCorasickBuilder::new()
        .match_kind(MatchKind::Standard)
        .ascii_case_insensitive(false)
        .build(patterns)
        .ok()
}

fn make_perfect_match(
    ref_id: u32,
    ref_start: u32,
    matched: &[u8],
    is_rev: bool,
    cfg: AlignmentConfig,
) -> Alignment {
    let read_len = matched.len();
    let cigar = vec![CigarOp {
        len: read_len as u32,
        op: CigarKind::Match,
    }];
    let score = cfg.match_score * read_len as i32;
    Alignment {
        kind: AlignmentKind::AcceptedUngapped,
        ref_id,
        ref_start,
        ref_end: ref_start + read_len as u32,
        read_start: 0,
        read_end: read_len as u32,
        cigar,
        score,
        mapq: 0,
        is_rev,
        is_secondary: false,
        is_supplementary: false,
        nm: super::md::identical_nm(matched),
        md: read_len.to_string(),
        as_score: score,
        xs_score: None,
        xs_strand: None,
        mate: MateInfo::default(),
    }
}

#[cfg(test)]
#[path = "../../tests/unit/alignment_ac_batch.rs"]
mod tests;
