import KiraAligner.AffineDP

namespace KiraAligner
namespace SW

def problem (query reference : Array UInt8) (cfg : AffineConfig)
    (allowed : Nat → Nat → Bool := fun _ _ => true) : DP.Problem where
  query := query
  reference := reference
  cfg := cfg
  finish := fun _ _ => true
  allowed := allowed

def starts (q r : Nat) : List (DP.Position q r) :=
  (List.finRange (q + 1)).flatMap fun i =>
    (List.finRange (r + 1)).map fun j => ⟨i, j, .diagonal⟩

def restrictedLocal (query reference : Array UInt8) (cfg : AffineConfig)
    (allowed : Nat → Nat → Bool) : Option AffineResult :=
  DP.bestFrom (problem query reference cfg allowed) (starts query.size reference.size)

/-- The production clipping preference compares a positive full-query-end
candidate to the unrestricted local candidate using a strict threshold. -/
def preferQueryEnd (clipPenalty : Int) (best bestAtQueryEnd : AffineResult) : AffineResult :=
  if 0 < bestAtQueryEnd.score && best.score < bestAtQueryEnd.score + clipPenalty then
    bestAtQueryEnd else best

theorem preferQueryEnd_of_better_with_penalty {clipPenalty : Int} {best ending : AffineResult}
    (positive : 0 < ending.score) (better : best.score < ending.score + clipPenalty) :
    preferQueryEnd clipPenalty best ending = ending := by
  simp [preferQueryEnd, positive, better]

theorem preferQueryEnd_keeps_tie {clipPenalty : Int} {best ending : AffineResult}
    (tie : ending.score + clipPenalty = best.score) :
    preferQueryEnd clipPenalty best ending = best := by
  simp [preferQueryEnd, tie]

end SW

/-- Exact affine local alignment. Start anywhere at zero cost and permit
stopping at every cell, including the start itself. -/
def smithWaterman (query reference : Array UInt8) (cfg : AffineConfig) : Option AffineResult :=
  SW.restrictedLocal query reference cfg (fun _ _ => true)

theorem smithWaterman_optimal {query reference : Array UInt8} {cfg : AffineConfig}
    {result : AffineResult} (found : smithWaterman query reference cfg = some result) :
    (∃ s ∈ SW.starts query.size reference.size, ∃ path,
      DP.Admissible (SW.problem query reference cfg) s path ∧ DP.pack s path = result) ∧
    ∀ s ∈ SW.starts query.size reference.size, ∀ path,
      DP.Admissible (SW.problem query reference cfg) s path → path.score ≤ result.score :=
  DP.bestFrom_optimal found

theorem smithWaterman_nonnegative {query reference : Array UInt8} {cfg : AffineConfig}
    {result : AffineResult} (found : smithWaterman query reference cfg = some result) :
    0 ≤ result.score := by
  let p := SW.problem query reference cfg
  let s : DP.State p := ⟨0, 0, .diagonal⟩
  have member : s ∈ SW.starts query.size reference.size := by
    apply List.mem_flatMap.mpr
    exact ⟨0, by simp [List.finRange], List.mem_map.mpr ⟨0, by simp [List.finRange], rfl⟩⟩
  have valid : DP.Admissible p s (DP.Suffix.empty 0 0) := .finish s rfl
  exact (smithWaterman_optimal found).2 s member _ valid

end KiraAligner
