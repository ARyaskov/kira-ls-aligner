# Alignment references

The alignment oracle compares bytes for substitution scoring. MD and NM have
their own case and ambiguity policies. The affine objective charges a gap of
length `n` an opening penalty plus `n` extension penalties. A diagonal step
closes a gap. An insertion followed by a deletion, or the reverse, starts a
new gap run. The loss transformation applies to full-query paths of the same
length with no clips or skips.

| Module | Executable model | Proof boundary |
| --- | --- | --- |
| `Scoring` | Affine score, transformed loss and score ordering | The score identity, order reversal, nonnegative loss and perfect-match bound hold over mathematical integers. |
| `AffineDP` | Materialized suffix tables for the three previous-operation states | Every candidate follows the legal path relation, has a permitted endpoint and attains a maximum score from its start. A missing candidate means the endpoint is unreachable. |
| `SmithWaterman` | Exact local search starts and stops at every cell. The strict penalty-based query-end preference is modeled separately. | The unrestricted local optimum is nonnegative and dominates every admissible local path. Production pruning and the query-end preference may change the selected path and score. |
| `Traceback` | Forward replay of a chosen path, CIGAR encoding and terminal soft clips | A chosen path replays with the same score and endpoints. CIGAR consumption agrees with path consumption. Adding clips preserves the reference span and consumes the complete query. |
| `Wavefront` | Score layers with distinct reachable coordinate and gap-state combinations. Zero-cost extension retains every prefix. | The reachable path relation tracks paid edges and each layer's loss. The unpruned search finds the least loss if it fits the budget, and its result is always within the budget. Search soundness includes pruning. |
| `WavefrontAffine` | Path correspondence between the exact affine DP and the coordinate-retaining wavefront reference | Every full-query DP path reaches a wavefront state with its transformed loss. Every completed wavefront traceback replays as an admissible affine path. Unpruned wavefront and DP scores coincide when the optimum fits the budget. |
| `WavefrontCompressed` | Executable furthest-offset M/I/D recurrence with the production move guards and score delays | Per-diagonal selection returns the furthest supplied trace. Greedy exact extension preserves that offset order. A right-border deletion witness distinguishes coordinate-set equality from preservation of the optimal endpoint loss. |
| `Banding` | Restricted local alignment and a row-by-row reproduction of scalar adaptive centering, clipping preference, and score-based early exit | A restricted result replays in the unrestricted space. Scores coincide if a full optimum survives. The adaptive row model has indexing, center-clamp, and cell nonnegativity proofs. Its path and score behavior are compared to the public Rust entry point on targeted inputs. |
| `Prefilter` | Strict lower-bound certificate for beating gapped paths | Global optimality additionally requires an independently checked best-ungapped candidate in the same search space. The spectral routine's mismatch-position and shift checks are heuristics. |

The affine reference shares overlapping subproblems through materialized layers
and uses bounded coordinates. Each layer permits one more step than the
previous layer. The final bound is the sum of the sequence lengths because
each step consumes at least one base. Terminal states are explicit. Query-global
mode starts at reference positions zero through
`min(max_leading, reference_length - 1)` with saturating subtraction and
permits free trailing reference bases. Global mode starts at zero and requires
both sequences to be fully consumed.

For positive mismatch and extension costs and a nonnegative opening cost, the
wavefront lookback is the maximum of the mismatch cost, insertion opening plus
extension, and deletion opening plus extension. Both extension delays fit in
this horizon. Every future layer reads the same dependencies after retirement
when all scores within its lookback window are preserved. This result concerns
the mathematical recurrence over score-indexed history.

The `wfa_align` oracle preserves all distinct coordinate and state combinations.
The `wfa_compressed` oracle stores the same furthest-offset channels as the
Rust forward recurrence. Its traces carry a forward witness, while Rust
reconstructs a path from offset history. Differential tests compare their
numerical losses at the optimum and one unit below it.

With query `AC` and reference `A`, the first exact extension reaches
`(query = 1, reference = 1)`. The compressed reference has no legal deletion
from that state. The coordinate-retaining reference also has the origin,
which can delete the reference base for loss seven. The Lean witness checks
this difference in candidate sets. For query-global endpoints a farther
offset at the reference boundary can cover its remaining query span with at
most the lower path's remaining insertions. The proof connecting that
arithmetic bound to all affordable endpoint paths in the compressed score
history remains open. [Marco-Sola et al., Fast gap-affine pairwise alignment using the wavefront algorithm](https://academic.oup.com/bioinformatics/article/37/4/456/5904262)

The `wfa_score` operation projects the loss of the coordinate-retaining
traceback solver. The `wfa_compressed_score` operation clears expired score
layers with the Rust retirement boundary. Its result agrees with the
traceback-producing compressed reference by `scoreOnly_agrees`. The
differential suite compares the production score-only and traceback entry
points. An adaptive coordinate-retaining oracle result replays as a legal DP
path, which proves its affine score cannot exceed the exact DP optimum.
`adaptive_affine_optimal_of_surviving_endpoint` proves equality when the
post-pruning optimal layer still contains an admissible endpoint.
`wide_drop_align_eq` gives a checkable sufficient condition without
examining the generated layers if the drop exceeds the maximum possible
antidiagonal difference.

## Differential coverage

`tests/formal_equivalence/alignment.rs` enumerates pairs over `{A,C}` from
length zero through three by default. It checks three scoring configurations,
two free-leading choices, exact loss budgets and unsuccessful searches one
point below the optimum. Rust tracebacks are replayed against the Lean DP score.
An unrestricted local oracle checks Rust SW with a wide band, clipping
preference and X-drop disabled. A separate fixed-band oracle checks the
corresponding covering band. `KIRA_FORMAL_MAX_LENGTH` accepts lengths zero
through five for reproducible smaller or larger runs.

On `TTA` against `ACTTA`, fixing the path to the zero diagonal loses the
three-match local optimum. In the complete wavefront reference, `AC` against
`ATTT` with three free leading reference bases attains loss five. Adaptive
drop zero suppresses that solution at the same budget. These examples exercise
the modeled restrictions and the WFA witness also exercises production pruning.

With match reward two and mismatch penalty ten, packed spectral acceptance can
return a 17-base ungapped alignment scoring 22. The corresponding exact
window search scores 30 with CIGAR `8M1I1D8M`. The input has a lone interior
mismatch. Both shifted-suffix directions have more than one mismatch at each
of the one- and two-base shifts. The mathematical certificate rejects this
candidate's claimed gapped optimality under the same scoring configuration.

The `adaptive_band_align` oracle emits each visited row's center, clamped
bounds and maximum score. Its fixture has three policies and corresponding
comparisons under match reward two and mismatch penalty three.

| Restriction | Witness | Observed effect |
| --- | --- | --- |
| Adaptive recentering | `AAA` against `ACAA`, width one | The earlier tied column takes row three's band to columns 1–3. The fixed band includes column four and scores 4. The adaptive band scores 2. |
| X-drop | `AAAGGGCCCCCC` against `AAATTTCCCCCC`, full width, threshold one | Search exits at query row four with score 6. Without the cutoff the later six matches score 12. |
| Long deletion outside a fixed band | `AAAACCCC` against `AAAAGGGGCCCC`, width one | The narrow search scores 8. The wide band finds `4M4D4M` scoring 10. |
