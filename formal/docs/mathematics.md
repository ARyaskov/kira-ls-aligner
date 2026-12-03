# Alignment mathematics

A coordinate denotes a boundary between bases. A path begins at a pair of boundaries and moves by (1,1) for M, (1,0) for I or S, and (0,1) for D or N. The reported intervals exclude the ending boundary. The search helpers compare oriented bytes. The output layer may retain IUPAC information that the search representation has collapsed. The internal and output reverse complements therefore have different involution domains.

For a full-query path, let M, X, I and D count matching, mismatching, inserted and deleted bases, and let G count maximal gap runs. A gap of length k costs O + kE. The affine score is

```
S = A M − B X − O G − E (I + D)
Q = M + X + I
L = A Q − S = (A+B) X + (A+E) I + E D + O G
```

Consequently minimizing loss and maximizing score induce the same optimum for a common full-query search space. Fixing Q matters when comparing paths. Soft clips remove query bases from the substitution objective. Splice signals, exon extension scores, skips and the local query-end preference have their own policies.

## Affine and local DP

For the familiar forward presentation, H is the best score at a cell, U ends in insertion, and V ends in deletion. An impossible state has mathematical value minus infinity.

```
U(i,j) = max(H(i−1,j)−O−E, U(i−1,j)−E)
V(i,j) = max(H(i,j−1)−O−E, V(i,j−1)−E)
H(i,j) = max(H(i−1,j−1) + substitution, U(i,j), V(i,j))
```

The executable Lean reference solves the suffix problem with a previous-operation state. It stores unreachable states as `none` and returns a path with its score. Its `DP.Admissible` relation specifies paths independently of table lookup. At every step the sum of remaining lengths decreases. Exact global alignment requires both endpoints; query-global alignment permits free leading reference starts through `min(max_leading, ref_length.saturating_sub(1))` and any reference end. Local alignment allows starting and stopping at any cell, giving the same zero-score option as a reset. Banded optimality concerns the cells that were actually explored.

## Wavefronts

On diagonal k = j − i the offset is i. A mismatch keeps k, an insertion decrements k and a deletion increments k. Insertion opens at O+A+E and extends at A+E. Deletion opens at O+E and extends at E. A mismatch costs A+B. Exact byte matches extend a state at zero loss. A reference endpoint is eligible only when the query endpoint and the mode's reference constraint are satisfied.

The largest history dependency is the maximum of the mismatch, gap-open-plus-first-extension, and extension costs for both directions. With O ≥ 0, this reduces to max(A+B, O+A+E, O+E). The retirement theorem identifies the history slice read by a step. The path correspondence and budget theorems are given in [alignment proofs](alignment.md).

## Edits, tags and optimizations

The Myers reference initializes the empty pattern row to zero for every text position and the empty text column to the pattern prefix length. Each cell takes the minimum of substitution, insertion and deletion. For its bounded interface, the minimum in the last row wins, with a later endpoint winning a tie for nonempty patterns.

CIGAR replay feeds reference letters into MD. Equal ambiguity codes can extend MD while contributing an edit to NM. A reference skip advances the reference across an intron without ending the MD match count. Positive-length indel rotations left across matching flanks preserve aligned substitution counts. Merging two gaps changes the affine replay score by one opening penalty. See the [foundation proofs](foundations.md).

Packed mismatches reduce each XOR pair to one disagreement bit and mask unused tail lanes. Candidate chain extensions count new covered bases, penalize diagonal drift and restrict predecessors to compatible anchors. The signed byte SW model uses saturating arithmetic and explicit lane bounds. See the [optimization proofs](optimizations.md).

The original global WFA construction uses the first endpoint reached across increasing loss layers and describes the separate adaptive heuristic. This project's endpoint restrictions, asymmetric extensions and representation proofs are stated in the Lean modules. [Marco-Sola et al., Fast gap-affine pairwise alignment using the wavefront algorithm](https://doi.org/10.1093/bioinformatics/btaa777) · [WFA2 reference implementation](https://github.com/Marco-Sola-Lab/WFA2-lib)
