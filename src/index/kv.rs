use super::HashLookup;
use kira_kv_engine::{IndexBuilder, IndexError, PhastRU64Index};
use std::num::NonZeroUsize;

#[derive(Clone, Copy)]
pub(super) enum Backend {
    PtrHash25,
    PhastR,
    Sorted,
}

impl Backend {
    pub(super) fn selected() -> Self {
        match crate::knobs::value("KIRA_INDEX_USE_MPH")
            .as_deref()
            .map(str::trim)
        {
            Ok("0") => Self::Sorted,
            Ok("phastr") => Self::PhastR,
            _ => Self::PtrHash25,
        }
    }

    pub(super) fn name(self) -> &'static str {
        match self {
            Self::PtrHash25 => "PtrHash25",
            Self::PhastR => "PHastR",
            Self::Sorted => "sorted array",
        }
    }

    pub(super) fn build(self, hashes: Vec<u64>) -> (HashLookup, usize, Option<Vec<u32>>) {
        let n_slots = hashes.len();
        match self {
            Self::PtrHash25 => {
                let (index, assigned) = build_ptrhash(&hashes);
                (HashLookup::Mph(index), n_slots, Some(assigned))
            }
            Self::PhastR => {
                let (index, assigned) = build_phastr(&hashes);
                (HashLookup::PhastR(index, None), n_slots, Some(assigned))
            }
            Self::Sorted => (HashLookup::Sorted(hashes), n_slots, None),
        }
    }
}

const ASSIGNMENT_BATCH: usize = 4096;

fn build_ptrhash(hashes: &[u64]) -> (kira_kv_engine::Index, Vec<u32>) {
    let key_bytes: Vec<[u8; 8]> = hashes.iter().map(|hash| hash.to_le_bytes()).collect();
    let index = IndexBuilder::new()
        .with_parallel_build(true)
        .build_index_ref(&key_bytes)
        .expect("PtrHash25 build");
    drop(key_bytes);
    let assigned = assign_slots(&index, hashes);
    (index, assigned)
}

fn assign_slots(index: &kira_kv_engine::Index, hashes: &[u64]) -> Vec<u32> {
    let slots = index.slot_capacity();
    assert_eq!(slots, hashes.len(), "new minimizer MPH must be minimal");
    let mut assigned = Vec::with_capacity(hashes.len());
    let mut seen = vec![0u64; slots.div_ceil(64)];
    let mut canonical = [0u64; ASSIGNMENT_BATCH];
    let mut results = [None; ASSIGNMENT_BATCH];
    for chunk in hashes.chunks(ASSIGNMENT_BATCH) {
        index.lookup_batch_u64_simd_into(chunk, &mut canonical, &mut results);
        for result in &results[..chunk.len()] {
            let slot = result.expect("PtrHash25 hash present in build set");
            assert!(slot < slots, "MPH slot exceeds minimizer bucket count");
            let mask = 1u64 << (slot % 64);
            let word = &mut seen[slot / 64];
            assert_eq!(*word & mask, 0, "two minimizer hashes share an MPH slot");
            *word |= mask;
            assigned.push(u32::try_from(slot).expect("MPH slot exceeds u32"));
        }
    }
    assigned
}

fn build_index(hashes: &[u64]) -> Result<PhastRU64Index, IndexError> {
    let workers = NonZeroUsize::new(rayon::current_num_threads()).unwrap_or(NonZeroUsize::MIN);
    PhastRU64Index::build_keys_parallel(hashes, workers)
}

fn build_phastr(hashes: &[u64]) -> (PhastRU64Index, Vec<u32>) {
    let index = build_index(hashes).expect("PHastR build");
    let assigned = hashes
        .iter()
        .map(|&hash| {
            let slot = index
                .lookup_u64(hash)
                .expect("PHastR hash present in build set");
            u32::try_from(slot).expect("MPH slot exceeds u32")
        })
        .collect();
    (index, assigned)
}

/// Rebuild from original keys. Preserve the persisted bucket order even if
/// the MPH assigns different slots with a different worker count or version.
pub(super) fn restore_mph(hashes: &[u64]) -> anyhow::Result<(PhastRU64Index, Option<Box<[u32]>>)> {
    let index = build_index(hashes)?;
    if index.keys_by_slot() == hashes {
        return Ok((index, None));
    }
    let mut buckets = vec![0; hashes.len()].into_boxed_slice();
    for (bucket, &hash) in hashes.iter().enumerate() {
        let slot = index
            .lookup_u64(hash)
            .expect("PHastR hash present in build set");
        buckets[slot] = u32::try_from(bucket)?;
    }
    Ok((index, Some(buckets)))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn hash(mut key: u64) -> u64 {
        key = (key ^ (key >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        key = (key ^ (key >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        key ^ (key >> 31)
    }

    #[test]
    fn assigned_slots_preserve_known_keys_and_form_a_bijection_across_input_sizes() {
        for count in [0, 1, 15, 16, 63, 64, 65, 4095, 4096, 4097, 8193] {
            let hashes: Vec<_> = (0..count as u64).map(hash).collect();
            let (index, assigned) = build_phastr(&hashes);
            assert_eq!(index.len(), count);
            assert_eq!(assigned.len(), count);
            let mut seen = vec![false; count];
            for (&key, &slot) in hashes.iter().zip(&assigned) {
                let slot = slot as usize;
                assert!(slot < count);
                assert!(!seen[slot]);
                seen[slot] = true;
                assert_eq!(index.lookup_u64(key).unwrap(), slot);
            }
            assert!(seen.into_iter().all(|present| present));
        }
    }

    #[test]
    fn restored_lookup_keeps_persisted_bucket_ids() {
        let original: Vec<_> = (0..8193).map(hash).collect();
        let (built, _) = build_phastr(&original);
        let order: Vec<_> = built.keys_by_slot().iter().copied().rev().collect();
        let (restored, buckets) = restore_mph(&order).unwrap();
        for (bucket, &key) in order.iter().enumerate() {
            let slot = restored.lookup_u64(key).unwrap();
            assert_eq!(
                buckets.as_ref().map_or(slot, |ids| ids[slot] as usize),
                bucket
            );
        }
        assert_eq!(restored.lookup_u64(hash(8193)), None);
        assert!(restore_mph(&[17, 17]).is_err());
    }

    #[test]
    #[should_panic(expected = "PHastR build")]
    fn duplicate_minimizer_hashes_are_rejected() {
        let _ = build_phastr(&[17, 17]);
    }
}
