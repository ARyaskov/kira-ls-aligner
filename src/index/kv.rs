use kira_kv_engine::{IndexError, PhastRU64Index};
use std::num::NonZeroUsize;

fn build_index(hashes: &[u64]) -> Result<PhastRU64Index, IndexError> {
    let workers = NonZeroUsize::new(rayon::current_num_threads()).unwrap_or(NonZeroUsize::MIN);
    PhastRU64Index::build_keys_parallel(hashes, workers)
}

pub(super) fn build_mph(hashes: &[u64]) -> (PhastRU64Index, Vec<u32>) {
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
            let (index, assigned) = build_mph(&hashes);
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
        let (built, _) = build_mph(&original);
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
        let _ = build_mph(&[17, 17]);
    }
}
