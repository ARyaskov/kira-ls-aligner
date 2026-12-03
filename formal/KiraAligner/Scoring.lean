import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith

namespace KiraAligner

structure AffineConfig where
  matchReward : Int
  mismatchPenalty : Int
  gapOpen : Int
  gapExtend : Int
  deriving Repr

def AffineConfig.admissible (cfg : AffineConfig) : Prop :=
  0 < cfg.matchReward ∧ 0 < cfg.mismatchPenalty ∧ 0 ≤ cfg.gapOpen ∧ 0 < cfg.gapExtend

structure AlignmentCounts where
  matched : Nat
  mismatches : Nat
  inserted : Nat
  deleted : Nat
  gapRuns : Nat
  deriving Repr

def AlignmentCounts.queryLength (n : AlignmentCounts) : Nat :=
  n.matched + n.mismatches + n.inserted

def affineScore (cfg : AffineConfig) (n : AlignmentCounts) : Int :=
  cfg.matchReward * n.matched - cfg.mismatchPenalty * n.mismatches -
    cfg.gapOpen * n.gapRuns - cfg.gapExtend * ((n.inserted : Int) + n.deleted)

def transformedLoss (cfg : AffineConfig) (n : AlignmentCounts) : Int :=
  (cfg.matchReward + cfg.mismatchPenalty) * n.mismatches +
    (cfg.matchReward + cfg.gapExtend) * n.inserted +
    cfg.gapExtend * n.deleted + cfg.gapOpen * n.gapRuns

theorem affine_score_wfa_equivalence (a b o e m x i d g : Int) :
    a * (m + x + i) - (a * m - b * x - o * g - e * (i + d)) =
      (a + b) * x + (a + e) * i + e * d + o * g := by
  ring

theorem transformedLoss_eq_sub (cfg : AffineConfig) (n : AlignmentCounts) :
    transformedLoss cfg n = cfg.matchReward * n.queryLength - affineScore cfg n := by
  simp only [transformedLoss, AlignmentCounts.queryLength, affineScore, Int.natCast_add]
  ring

theorem score_order_iff_loss_order {cfg : AffineConfig} {a b : AlignmentCounts}
    (sameLength : a.queryLength = b.queryLength) :
    affineScore cfg a ≤ affineScore cfg b ↔
      transformedLoss cfg b ≤ transformedLoss cfg a := by
  simp only [transformedLoss_eq_sub, sameLength]
  constructor <;> intro h <;> linarith

theorem strict_score_order_iff_loss_order {cfg : AffineConfig} {a b : AlignmentCounts}
    (sameLength : a.queryLength = b.queryLength) :
    affineScore cfg a < affineScore cfg b ↔
      transformedLoss cfg b < transformedLoss cfg a := by
  simp only [transformedLoss_eq_sub, sameLength]
  constructor <;> intro h <;> linarith

theorem score_tie_iff_loss_tie {cfg : AffineConfig} {a b : AlignmentCounts}
    (sameLength : a.queryLength = b.queryLength) :
    affineScore cfg a = affineScore cfg b ↔
      transformedLoss cfg a = transformedLoss cfg b := by
  simp [transformedLoss_eq_sub, sameLength]

theorem optimum_iff_minimum_loss {cfg : AffineConfig} {space : AlignmentCounts → Prop}
    {best : AlignmentCounts} (fixed : ∀ n, space n → n.queryLength = best.queryLength) :
    (∀ n, space n → affineScore cfg n ≤ affineScore cfg best) ↔
      (∀ n, space n → transformedLoss cfg best ≤ transformedLoss cfg n) := by
  constructor <;> intro h n hn
  · exact (score_order_iff_loss_order (fixed n hn)).mp (h n hn)
  · exact (score_order_iff_loss_order (fixed n hn)).mpr (h n hn)

theorem transformedLoss_nonnegative (cfg : AffineConfig) (n : AlignmentCounts)
    (h : cfg.admissible) : 0 ≤ transformedLoss cfg n := by
  rcases h with ⟨hr, hm, ho, he⟩
  unfold transformedLoss
  exact add_nonneg (add_nonneg
    (add_nonneg (mul_nonneg (by linarith) (Int.natCast_nonneg _))
      (mul_nonneg (by linarith) (Int.natCast_nonneg _)))
    (mul_nonneg he.le (Int.natCast_nonneg _))) (mul_nonneg ho (Int.natCast_nonneg _))

theorem score_at_most_perfect (cfg : AffineConfig) (n : AlignmentCounts)
    (h : cfg.admissible) : affineScore cfg n ≤ cfg.matchReward * n.queryLength := by
  have bound := transformedLoss_nonnegative cfg n h
  rw [transformedLoss_eq_sub] at bound
  linarith

theorem perfect_score (cfg : AffineConfig) (len : Nat) :
    affineScore cfg ⟨len, 0, 0, 0, 0⟩ = cfg.matchReward * len := by
  simp [affineScore]

theorem merging_two_gap_runs_saves_open (cfg : AffineConfig)
    (m x i d g : Nat) :
    affineScore cfg ⟨m, x, i, d, g + 1⟩ - affineScore cfg ⟨m, x, i, d, g + 2⟩ =
      cfg.gapOpen := by
  simp only [affineScore, Int.natCast_add]
  ring

end KiraAligner
