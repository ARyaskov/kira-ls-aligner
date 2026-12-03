import KiraAligner.Scoring
import KiraAligner.MachineArithmetic

namespace KiraAligner

/-- Source lookup rejects negative layers. Widened mathematical form of
the signed saturating subtraction in WfaCosts::before_open. -/
def beforeOpenI32 (layer opening extension : Int) : Int :=
  max (-2147483648) (layer - opening - extension)

theorem beforeOpenI32_reachable (layer opening extension : Int) :
    0 ≤ beforeOpenI32 layer opening extension ↔ opening + extension ≤ layer := by
  unfold beforeOpenI32
  omega

theorem beforeOpenI32_exact {s o e : Int} (affordable : o + e ≤ s) :
    beforeOpenI32 s o e = s - (o + e) := by
  unfold beforeOpenI32
  omega

theorem saturated_lookback_retains_predecessor {s d horizon : Int}
    (machineLayer : s ≤ 2147483647) (affordable : d ≤ s) (dependency : d ≤ horizon) :
    s - min 2147483647 horizon - 1 < s - d := by omega

/-- Bound the positive and negative sides separately before narrowing an
affine replay value. Counts come from a full-query, unclipped path. -/
theorem affineScore_fits_i32 (cfg : AffineConfig) (n : AlignmentCounts)
    (costs : cfg.admissible)
    (positiveBudget : cfg.matchReward * n.queryLength ≤ 2147483647)
    (penaltyBudget : cfg.mismatchPenalty * n.mismatches + cfg.gapOpen * n.gapRuns +
      cfg.gapExtend * ((n.inserted : Int) + n.deleted) ≤ 2147483648) :
    FitsSigned 31 (affineScore cfg n) := by
  have upper := score_at_most_perfect cfg n costs
  obtain ⟨reward, _, _, _⟩ := costs
  have matchNonneg : 0 ≤ cfg.matchReward * (n.matched : Int) :=
    mul_nonneg (le_of_lt reward) (Int.natCast_nonneg _)
  change -2147483648 ≤ affineScore cfg n ∧ affineScore cfg n < 2147483648
  constructor
  · unfold affineScore
    linarith
  · omega

end KiraAligner
