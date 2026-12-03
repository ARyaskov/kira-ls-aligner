import KiraAligner.Scoring

namespace KiraAligner

/-- Each penalized run must consume at least one base in its direction. -/
theorem gapped_loss_lower_bound {cfg : AffineConfig} {n : AlignmentCounts}
    (valid : cfg.admissible) (run : 1 ≤ n.gapRuns)
    (gap : 1 ≤ n.inserted ∨ 1 ≤ n.deleted) :
    min (cfg.gapOpen + cfg.matchReward + cfg.gapExtend) (cfg.gapOpen + cfg.gapExtend) ≤
      transformedLoss cfg n := by
  rcases valid with ⟨reward, mismatch, opening, extension⟩
  have runs : (1 : Int) ≤ n.gapRuns := by omega
  have ms : 0 ≤ (cfg.matchReward + cfg.mismatchPenalty) * n.mismatches :=
    Int.mul_nonneg (by omega) (Int.natCast_nonneg _)
  have is : 0 ≤ (cfg.matchReward + cfg.gapExtend) * n.inserted :=
    Int.mul_nonneg (by omega) (Int.natCast_nonneg _)
  have ds : 0 ≤ cfg.gapExtend * n.deleted :=
    Int.mul_nonneg (Int.le_of_lt extension) (Int.natCast_nonneg _)
  have gs : cfg.gapOpen ≤ cfg.gapOpen * n.gapRuns := by
    simpa using Int.mul_le_mul_of_nonneg_left runs opening
  unfold transformedLoss
  rcases gap with ins | del
  · have nins : (1 : Int) ≤ n.inserted := by omega
    have included : cfg.matchReward + cfg.gapExtend ≤
        (cfg.matchReward + cfg.gapExtend) * n.inserted := by
      simpa using Int.mul_le_mul_of_nonneg_left nins (by omega : 0 ≤ cfg.matchReward + cfg.gapExtend)
    exact Int.le_trans (Int.min_le_left _ _) (by omega)
  · have ndel : (1 : Int) ≤ n.deleted := by omega
    have included : cfg.gapExtend ≤ cfg.gapExtend * n.deleted := by
      simpa using Int.mul_le_mul_of_nonneg_left ndel (Int.le_of_lt extension)
    exact Int.le_trans (Int.min_le_right _ _) (by omega)

def ungappedCertificate (cfg : AffineConfig) (mismatches : Nat) : Bool :=
  decide ((cfg.matchReward + cfg.mismatchPenalty) * mismatches <
    min (cfg.gapOpen + cfg.matchReward + cfg.gapExtend) (cfg.gapOpen + cfg.gapExtend))

theorem certificate_beats_gapped {cfg : AffineConfig} {n : AlignmentCounts} {x : Nat}
    (valid : cfg.admissible) (certified : ungappedCertificate cfg x = true)
    (run : 1 ≤ n.gapRuns) (gap : 1 ≤ n.inserted ∨ 1 ≤ n.deleted) :
    (cfg.matchReward + cfg.mismatchPenalty) * x < transformedLoss cfg n := by
  exact Int.lt_of_lt_of_le (of_decide_eq_true certified) (gapped_loss_lower_bound valid run gap)

theorem certificate_optimal {cfg : AffineConfig} {x : Nat} {available : AlignmentCounts → Prop}
    (valid : cfg.admissible) (certified : ungappedCertificate cfg x = true)
    (classification : ∀ n, available n →
      (n.inserted = 0 ∧ n.deleted = 0 ∧ n.gapRuns = 0) ∨
        (1 ≤ n.gapRuns ∧ (1 ≤ n.inserted ∨ 1 ≤ n.deleted)))
    (bestUngapped : ∀ n, available n → n.inserted = 0 → n.deleted = 0 → n.gapRuns = 0 →
      x ≤ n.mismatches) :
    ∀ n, available n → (cfg.matchReward + cfg.mismatchPenalty) * x ≤ transformedLoss cfg n := by
  intro n availableN
  rcases classification n availableN with ⟨ni, nd, ng⟩ | ⟨run, gap⟩
  · have fewer := bestUngapped n availableN ni nd ng
    have count : (x : Int) ≤ n.mismatches := by omega
    simpa [transformedLoss, ni, nd, ng] using
      Int.mul_le_mul_of_nonneg_left count (by
        rcases valid with ⟨reward, mismatch, _, _⟩
        omega : 0 ≤ cfg.matchReward + cfg.mismatchPenalty)
  · exact Int.le_of_lt (certificate_beats_gapped valid certified run gap)

end KiraAligner
