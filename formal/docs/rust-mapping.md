# Rust mapping

Paths below are relative to the repository root. Every operation in the JSON protocol is development-only. The tests use the exported production entry point wherever it is available.

| Rust source and entry points | Lean model and representative theorem | Executed comparison |
| --- | --- | --- |
| `src/seq.rs`, `comp_base`, `reverse_complement`, `reverse_complement_into`; output orientation in `src/io/mod.rs` | `reverseComplement_twice` (declared in namespace `KiraAligner`), `orientOutputDNA_reverse_reverse`; direct byte-helper pilot under `Aeneas/` | `tests/formal_equivalence/foundations.rs`, ASCII corpus and orientation |
| `src/types.rs`, `CigarOp`; `src/alignment/mod.rs::wfa_result_to_alignment` | `Cigar.lean`, `cigar_serialization_roundtrip`, `cigar_replay_respects_bounds`; half-open endpoints in `Coordinates.lean` | converter rejection, offset replay, text and coordinate overflow |
| `src/alignment/md.rs::MdBuilder`, `nm_md_from_cigar`; emitter `compute_nm_md` | `MdNm.lean`, `countNm_eq_replayNm`, `md_serialization_valid`, `mdTag_replay` | mixed operations, case, ambiguity, offsets, adjacent mismatches and splice skip |
| `src/alignment/normalize.rs::left_normalize_indels`, `normalize_alignments` | `normalize_idempotent`, `normalize_preserves_nm`, `normalize_no_local_rotation` | strand-oriented output replay and deletion-merging fixture |
| `src/alignment/wfa.rs::WfaCosts::scored`, `wfa_align_scored`, `wfa_score_only_scored`, `step`, `retire_layer`, `build_cigar` | `Scoring.lean`, `affineAlign_optimal`, `Wavefront.unpruned_score_eq_affine_dp`, `step_history_window_suffices` | independent path replay, budgets below/at optimum, endpoints and ties in `tests/formal_equivalence/alignment.rs` |
| `src/alignment/mod.rs::banded_sw`, `traceback_interleaved`, `build_alignment` | `smithWaterman_optimal`, `solved_traceback_replays`, `clipped_traceback_consumption`, `restricted_score_eq_full_of_surviving_optimum` | wide-band unrestricted comparison and fixed-band counterexample |
| `src/alignment/prefilter.rs`, spectral/packed acceptance and router in `src/alignment/mod.rs`, `router.rs` | `certificate_optimal`; strict gap lower bound with best-ungapped assumption | exercised fast-path choice with a higher-scoring gapped alternative |
| `src/alignment/myers.rs::bounded_edit_distance` | `Myers.bitBestSubstring_eq_scalar`, `addWords_recompose`, `boundedEditDistance_rejects_iff` | reduced alphabet, ambiguity, word boundaries and fixed/heap comparisons |
| `src/alignment/bitpacked.rs::pack_into`, `pre_shift_into`, `scan_best_with_second_raw` | `Bitpacked.packedCount_eq_hamming`, `best_window_is_minimum`, `second_window_is_distinct_minimum` | scalar window oracle, 64-bit/AVX2 dispatch boundary, tail phases |
| `src/chaining/rmq.rs::chain_anchors_rmq`, `chain_group`, `transition_score` | `Chaining.bestInReverse_optimal`, `rangeMaximum_spec`, `boundedEnding_optimal_of_kept` | exact collinear groups and documented sink-policy divergence |
| `src/alignment/sw_int8_vnni.rs`, `src/simd/mod.rs::count_mismatches` | `Simd.localCellI8_eq_scalar`, `localVectorCell_lane_independence`, `checkedAddUnsigned_toBitVec` | scalar/runtime-dispatched Hamming, explicit host-supported backend |
| `src/alignment/splice.rs`, SAM/BAM/CRAM emission, CUDA spectral kernels | skip semantics in `Cigar.lean` and `MdNm.lean`; no full junction selector or device model | existing splice, tags, binary-format and hardware-specific Rust tests |
