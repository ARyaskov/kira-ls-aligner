# Edit distance, packed scanning, chaining, and SIMD

## Myers edit distance

The bounded Rust interface consumes the complete pattern. Leading text is free and every text endpoint is eligible. It reports the latest endpoint at the minimum distance, except that an empty pattern immediately returns distance and endpoint zero. Matching uses case-insensitive A/C/G/T equality. Every aligned ambiguity incurs a substitution cost, including equal ambiguity bytes. The separate `edit_distance` operation computes global, case-sensitive Levenshtein distance.

`Myers.bestSubstring` computes a column of scalar edit costs for each text symbol and tracks the best endpoint. `bitBestSubstring_eq_scalar` proves that the arbitrary-width bit-vector implementation returns the same result for every pattern and text. `column_as_scalar` links the executable list DP to the indexed scalar recurrence. `bitStep_matches_column` proves the VP and VN column invariant, HP and HN updates, and propagation of the adder carry from the one-cell transition. `bitStep_score_matches_column` proves score extraction at the final pattern position. `equalityMask_bit` identifies the pattern symbol represented by every active equality bit.

`addWord_matches_bits` relates a 64-bit adder and overflow bit to quotient and remainder at radix 2^64. `addWords_recompose` proves carry propagation across an arbitrary number of words. `addWordsSplit_eq` relates the fixed buffer's two wrapping additions to the heap path's wider sum for valid limbs and a one-bit incoming carry. `shiftWord_bit`, `shiftWord_outgoing`, and `clipWord_eq_mask` model the two shift carry streams and the top-word tail mask. `blockStep` assembles the Rust-layout block recurrence. `initial_block_eq_wide_step` checks the boundary with zero incoming carries for one fully active word. Equivalence of the complete multi-block Rust loop, including its storage and masking implementation, is exercised by differential tests. The proof of `early_rejection_sound` uses the running best and the one-edit-per-column bound to justify a rejection test.

## Packed Hamming scans

`Bitpacked.packCodes` and `unpackCodes` use four pairs per byte in increasing order from the low bit. `packed_codes_roundtrip` verifies every canonical sequence length. `mismatchMask_pairs` identifies the disagreement bit for each corresponding pair after XOR and pair reduction. `packedCount_eq_hamming` shows whole-buffer equality with scalar Hamming distance at equal sequence lengths. The proof includes active-tail handling. `shiftByte_windows` proves the three nonzero shifts using adjacent bytes.

`Bitpacked.scanBest` uses a scalar search over all admissible windows. `best_window_is_minimum` proves its ranking by mismatch count followed by increasing offset. `second_window_is_distinct_minimum` proves second-hit selection over the remaining shifts, including tied counts. The oracle requires both inputs to use the canonical alphabet because packed bytes alias ambiguous symbols to A. Rust's raw scan accepts already-packed reference bytes, so its callers must carry reference validity separately.

## Chaining

`Chaining.bestChain` searches all predecessors after the same coordinate sort as the Rust bounded predecessor DP. It models strand and reference compatibility, monotone starts, distance limits, query and reference overlap, and saturated score arithmetic. The rounded log penalty is a parameter of the transition model. The JSON oracle sets that term to zero, matching Rust with `log_gap=0.0`. Reproducing nonzero Rust floating-point log penalties is outside the current proof.

`Admissible` defines chains independently of the DP. `bestInReverse_optimal` proves that the exact solver returns an admissible result with a score at least as high as every admissible path in the supplied candidate set. `admissible_endpoint_replay` ties the returned score and endpoint to the actual list of anchors. `rangeMaximum_spec` characterizes the maximum in a half-open index range. `boundedEnding_upper` and `boundedEnding_optimal_of_kept` describe a single capped predecessor selection using the same input states as the unrestricted selection. Production additionally applies anchor caps, endpoint filtering, and chain deduplication.

In the supplied fixture, the first anchor has score 10 and the second has score 1. Their legal transition adds one covered base and incurs three points for diagonal drift. The Rust predecessor DP links them at score 8 and emits the resulting traceback sink. The exact oracle can end at the first anchor and returns 10. The differential test records this policy difference and compares the exact optimum with production on collinear groups where the chain score cannot decrease on an extension. [Terminal sink fixture](../../tests/fixtures/formal/chaining_terminal_sink.json)

## SIMD

`Simd.localCellI8_eq_scalar` proves equality between a signed saturating byte affine cell and a scalar integer cell under explicit dispatch and state representability bounds. The gap proof allows an extension to saturate below -128 because opening a fresh gap contributes a score of at least -64 and wins that comparison. The local substitution score fits when its diagonal predecessor and the configured reward sum are bounded by the read-length score cap. `localVectorCell_lane_independence` verifies the modeled batch lane isolation. Other lane lemmas cover shuffling, blending, and active and inactive tail selection.

The Rust differential cases cover dispatched Hamming distance against the scalar and supported AVX2 or NEON functions, including boundaries around vector lengths. SIMD dispatch and architecture behavior rely on these runtime tests and existing Rust regressions. The Lean cell model leaves SIMD intrinsics, traceback initialization and tie codes, band and drop controls, and generated machine code outside its proof.

## Reproducing cases

Run the optimization group through the dedicated Rust differential test described in the formal README. `KIRA_FORMAL_OPT_EXHAUSTIVE_LEN` sets the largest sequence length in both reduced-alphabet Myers and packed-scan enumerations. The default is 3 and the maximum is 6. Deterministic boundary cases exercise pattern lengths around 32, 64, 128, and 256, both sides of the packed scan's 64-byte dispatch threshold, all four shift phases, lowercase bases, and ambiguous symbols.

## Word-array refinement

`Myers.storage_block_run_matches_scalar_score` relates the final active HP/HN bit to the scalar DP score, including a partial last word. `block_matches_wide` and `runWords_matches_wide` recompose all active VP/VN/HP/HN bits over an arbitrary prefix. `fixed_heap_block_runs_agree` compares the two wrapping-add and widened-add arithmetic implementations. The Rust array and Vec allocation, mutable indexing and thread-local control flow remain outside this proof.
