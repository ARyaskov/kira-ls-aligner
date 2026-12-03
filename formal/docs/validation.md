# Validation record

## Local verification

The main project built with Lean 4.22.0 and Mathlib commit `79e94a093aff4a60fb1b1f92d9681e407124c2ca`. The kernel audit traversed 2,826 project declarations, including 1,409 theorems after elaboration. The model sources contain 373 explicitly written theorem declarations, 312 public and 61 private. Generated recursors and equation lemmas account for part of the difference between source and environment counts. These are theorem statements; some are supporting algebra, parsing and representation results.

The separate Aeneas pilot added two checked theorem declarations, giving **375 explicitly written theorem declarations** overall. The pilot regenerated one transparent production Rust function, `src/seq.rs::comp_base`, with no opaque functions. Lean 4.36.0 accepted `KiraAeneas.compBaseRefines` for all 256 byte values. The dependency audit passed for the translated definition and its refinement theorem. This establishes one direct production Rust refinement. The per-byte proof does not cover allocation or the caller's iteration over a sequence.

There are 22 JSON operations. Counting the following named top-level computational models gives 17 executable reference algorithms. This inventory excludes operation aliases, serializers, simple predicates, score expressions and internal transition functions.

| Group | Named computational models |
| --- | --- |
| Orientation and alignment representation | `reverseComplement`, `compactCigar`, `cigarReplay`, `nmMdFromCigar`, `normalizeIndels` |
| Alignment search | `affineAlign`, `smithWaterman`, `Banding.Adaptive.search`, `Wavefront.align`, `WavefrontCompressed.align`, `WavefrontCompressed.scoreOnly` |
| Edit distance | `Myers.editDistance`, `Myers.bestSubstring`, `Myers.bitBestSubstring` |
| Candidate evaluation | `Bitpacked.scanBest`, `Chaining.bestChain`, `certifyWindow` |

The native oracle completed **8,719 Rust-driven requests**. Several requests or Rust calls can exercise a single mathematical case. The reported exhaustive groups were 1,350 WFA cases at the optimum, 1,014 below-budget cases, 675 wide-band Smith–Waterman cases and 960 optimization cases, totaling **3,999 group cases**. The optimizer group also reported 242 boundary and 34 chaining cases. Separately, nine protocol checks covered malformed inputs, resource limits, recovery and certificate selection. Twenty-four global traceback checks replayed outputs from three reference algorithms. Eight JSON fixtures were added.

On x86-64 Windows, Rust 1.100.0, the ordinary locked suite passed **461 tests** with the one oracle-dependent test ignored. The dedicated verification command ran that test and all three always-on regressions in its integration target. Before edits, the initial full Cargo build stopped with compiler process status `0xc0000409`. The baseline suite passed with two jobs, incremental compilation disabled and test debug information disabled. No pre-existing failing assertion was observed on that retry. The release binary built and installed offline into a temporary prefix and reported version 0.8.3. Formatting and Clippy across all targets passed with warnings denied. The hosted GitHub workflows were not dispatched during local verification.

## Defects and policy boundaries

- On baseline commit `6b1a8642fb2b6b3ae4fa1520036dbe8af869e0de`, an independently compiled public-API test confirmed that the converter accepted `4M` over `[10,15)`. Replay reaches 14. The converter now requires the checked endpoint sum, full query consumption, compact positive-length WFA operations, representable coordinates and a representable replay score. This reproduces a converter input defect; no evidence showed that ordinary WFA generated this particular record.
- On the same baseline, scored score-only WFA panicked in a debug build on `A` against `C` with match/mismatch 1, gap opening `i32::MAX`, extension 3 and budget 2. The optimum is a substitution with loss 2 and affine score −1. The opening lookback overflowed before search. Gap-source lookups now saturate only in the unreachable negative range, and the history horizon saturates at the maximum representable budget. Both Rust entry points and the Lean oracle returned the expected values. `ScoreBounds.lean` checks the predecessor, retirement and narrowing arithmetic.
- A spectral fast path returned 22 on a fixture with an exact gapped optimum of 30. A chain ending at a traceback sink scored 8 where a permitted earlier endpoint scored 10. Normalization can merge gap runs and improve replay score by one opening penalty while the emitted AS preserves its placement score. The fixtures preserve and distinguish these existing policies.

## Performance

Measurements used the Windows x86-64 release profile on an Intel Core i7-12700. The baseline and candidate mapper binaries were built separately. The generated dataset used seed 20261203, a 150,000-base reference, 150-base source reads, zero to three substitutions and a two-base deletion on every eighth read. Both binaries used the same index and `mem -t 1`.

| Measurement | Before | After |
| --- | ---: | ---: |
| 120,000-read workload, pooled throughput over two runs | 136,273 reads/s | 136,829 reads/s |
| Elapsed time per 120,000-read run | 0.8766, 0.8845 s | 0.8654, 0.8886 s |
| Peak process working set per run | 156.57, 171.05 MiB | 158.68, 175.25 MiB |
| Correct primary placements per run | 120,000/120,000 | 120,000/120,000 |
| Perfect 150-base WFA conversion | 890.73 ns | 765.70 ns |
| WFA alignment, one mismatch | 997.34 ns | 935.58 ns |
| Bounded Myers, two mismatches | 3.7450 µs | 3.3968 µs |
| Pack, shift and scan, two mismatches | 1.9845 µs | 0.8163 µs |
| Dispatched byte mismatch count, 150 bases | 27.770 ns | 30.891 ns |

For the larger workload, both executable images and shared input files were read before timing; order was candidate, baseline, baseline, candidate. All four SAM record streams were byte-identical after excluding headers. The pooled throughput difference was +0.41%. The highest observed process peak increased by 4.20 MiB. These are whole-process observations and do not attribute memory to a specific allocation.

An earlier 12,000-read single-pass comparison during concurrent builds measured **41,710 → 24,742 reads/s** and **43.09 → 44.75 MiB** peak working set, with identical output and all placements correct. The shorter workload showed a 40.7% throughput drop. The larger alternating comparison did not reproduce that slowdown. Both results are retained because the shorter experiment does not isolate code effects. Criterion values above are central estimates from the quick profile. Differences in unchanged primitives illustrate the variability of those measurements. No ARM/NEON throughput, isolated scalar-vs-AVX2 speedup, CUDA throughput, or production-dataset throughput was measured.

Use `cargo bench --bench cascade_bench -- --quick` for the microbenchmarks. The conversion benchmark was applied to both revisions. To reproduce the larger pipeline comparison with two release binaries, run `python formal/scripts/benchmark_pipeline.py BEFORE_BINARY AFTER_BINARY`. The helper reports Windows peak working set when available.
