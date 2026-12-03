import KiraAligner.Prefilter
import KiraAligner.Bitpacked

namespace KiraAligner

/-- All unclipped full-query starts admitted by the WFA leading-text policy. -/
def ungappedStarts (q r lead : Nat) : List Nat :=
  if q ≤ r then List.range (min (min lead (r - 1)) (r - q) + 1) else []

def windowMismatches (q r : List UInt8) (start : Nat) : Nat :=
  Bitpacked.mismatches q ((r.drop start).take q.length)

/-- Test the gap bound and every admissible ungapped alternative independently. -/
def certifyWindow (cfg : AffineConfig) (q r : List UInt8) (lead start : Nat) : Bool :=
  let candidates := ungappedStarts q.length r.length lead
  let cost := windowMismatches q r start
  decide (start ∈ candidates) && ungappedCertificate cfg cost &&
    candidates.all (fun other => cost ≤ windowMismatches q r other)

theorem certifyWindow_sound {cfg : AffineConfig} {q r : List UInt8} {lead start : Nat}
    (valid : cfg.admissible) (checked : certifyWindow cfg q r lead start = true) :
    start ∈ ungappedStarts q.length r.length lead ∧
    (∀ other ∈ ungappedStarts q.length r.length lead,
      windowMismatches q r start ≤ windowMismatches q r other) ∧
    (∀ n : AlignmentCounts, 1 ≤ n.gapRuns → (1 ≤ n.inserted ∨ 1 ≤ n.deleted) →
      (cfg.matchReward + cfg.mismatchPenalty) * windowMismatches q r start < transformedLoss cfg n) := by
  simp only [certifyWindow, Bool.and_eq_true, decide_eq_true_eq, List.all_eq_true] at checked
  obtain ⟨⟨member, gapBound⟩, best⟩ := checked
  exact ⟨member, best, fun _ run gap => certificate_beats_gapped valid gapBound run gap⟩

/-- With no positive clipping bonus, removing at least one query base
forfeits its reward even if the entire retained substring is perfect. -/
theorem certificate_beats_clipped {cfg : AffineConfig} {queryLen clipped : Nat}
    {candidateLoss : Int} {n : AlignmentCounts} (valid : cfg.admissible)
    (lengths : queryLen = n.queryLength + clipped) (positiveClip : 0 < clipped)
    (strict : candidateLoss < cfg.matchReward) :
    affineScore cfg n < cfg.matchReward * queryLen - candidateLoss := by
  have bound := score_at_most_perfect cfg n valid
  have one : (1 : Int) ≤ clipped := by omega
  have lost := Int.mul_le_mul_of_nonneg_left one (Int.le_of_lt valid.1)
  rw [lengths, Int.natCast_add, Int.mul_add]
  linarith

end KiraAligner
