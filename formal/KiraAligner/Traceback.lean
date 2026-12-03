import KiraAligner.AffineDP
import KiraAligner.Cigar

namespace KiraAligner

def AlignStep.cigarKind : AlignStep → CigarKind
  | .diagonal => .matchCol
  | .insertion => .ins
  | .deletion => .del

def pathCigar (path : List AlignStep) : Cigar :=
  encodeCigar (path.map AlignStep.cigarKind)

def pathQuerySpan (path : List AlignStep) : Nat :=
  (path.map AlignStep.queryDelta).sum

def pathRefSpan (path : List AlignStep) : Nat :=
  (path.map AlignStep.refDelta).sum

theorem pathCigar_query_span (path : List AlignStep) :
    queryConsumption (pathCigar path) = pathQuerySpan path := by
  simp only [queryConsumption, ← runConsumption_expandCigar, pathCigar,
    expandCigar_encodeCigar, pathQuerySpan]
  induction path with
  | nil => rfl
  | cons op rest ih =>
    cases op <;>
      simp [unitConsumption, AlignStep.cigarKind, CigarKind.queryStep, AlignStep.queryDelta, ih]

theorem pathCigar_ref_span (path : List AlignStep) :
    refConsumption (pathCigar path) = pathRefSpan path := by
  simp only [refConsumption, ← runConsumption_expandCigar, pathCigar,
    expandCigar_encodeCigar, pathRefSpan]
  induction path with
  | nil => rfl
  | cons op rest ih =>
    cases op <;>
      simp [unitConsumption, AlignStep.cigarKind, CigarKind.refStep, AlignStep.refDelta, ih]

def softClip (len : Nat) : Cigar :=
  if len = 0 then [] else [⟨.softClip, len⟩]

theorem softClip_query_span (len : Nat) : queryConsumption (softClip len) = len := by
  unfold softClip
  split <;> simp_all [queryConsumption, runConsumption, CigarKind.queryStep]

theorem softClip_ref_span (len : Nat) : refConsumption (softClip len) = 0 := by
  unfold softClip
  split <;> simp [refConsumption, runConsumption, CigarKind.refStep]

def clippedCigar (queryLength : Nat) (result : AffineResult) : Cigar :=
  softClip result.queryStart ++ pathCigar result.path ++ softClip (queryLength - result.queryEnd)

namespace DP

/-- Follow a path without imposing a final-cell policy. The weight is
accumulated using the same forward edges as traceback replay. -/
def walk (p : Problem) (s : State p) : List AlignStep → Option (State p × Int)
  | [] => some (s, 0)
  | op :: rest => do
    let (t, weight) ← transition p s op
    let (z, score) ← walk p t rest
    return (z, weight + score)

theorem walk_append {p : Problem} {s t z : State p} {first second : List AlignStep} {a b : Int}
    (prefixWalk : walk p s first = some (t, a))
    (suffixWalk : walk p t second = some (z, b)) :
    walk p s (first ++ second) = some (z, a + b) := by
  induction first generalizing s t a with
  | nil =>
    obtain ⟨rfl, rfl⟩ := Prod.mk.inj (Option.some.inj prefixWalk)
    simpa using suffixWalk
  | cons op rest ih =>
    cases e : transition p s op with
    | none => simp [walk, e] at prefixWalk
    | some dst =>
      obtain ⟨middle, weight⟩ := dst
      cases w : walk p middle rest with
      | none => simp [walk, e, w] at prefixWalk
      | some endState =>
        obtain ⟨endpoint, subtotal⟩ := endState
        simp [walk, e, w] at prefixWalk
        obtain ⟨rfl, rfl⟩ := prefixWalk
        simp [walk, e, ih w suffixWalk, Int.add_assoc]

theorem walk_admissible {p : Problem} {s t : State p} {path : List AlignStep} {score : Int}
    (w : walk p s path = some (t, score)) (finished : stop p t = true) :
    Admissible p s ⟨t.query, t.reference, score, path⟩ := by
  induction path generalizing s score with
  | nil =>
    obtain ⟨rfl, rfl⟩ := Prod.mk.inj (Option.some.inj w)
    exact .finish _ finished
  | cons op rest ih =>
    cases e : transition p s op with
    | none => simp [walk, e] at w
    | some pair =>
      obtain ⟨next, weight⟩ := pair
      cases step : walk p next rest with
      | none => simp [walk, e, step] at w
      | some dst =>
        obtain ⟨endpoint, subtotal⟩ := dst
        simp [walk, e, step] at w
        obtain ⟨rfl, rfl⟩ := w
        exact .advance s next op weight ⟨_, _, subtotal, rest⟩ e (ih step)

/-- Replay a traceback over the forward graph. An empty suffix is legal only
at an allowed endpoint. -/
def replay (p : Problem) (s : State p) : List AlignStep → Option Suffix
  | [] => if stop p s then some (Suffix.empty s.query s.reference) else none
  | op :: rest => do
    let (t, weight) ← transition p s op
    let suffix ← replay p t rest
    return suffix.prepend op weight

theorem admissible_replay {p : Problem} {s : State p} {suffix : Suffix}
    (h : Admissible p s suffix) : replay p s suffix.path = some suffix := by
  induction h with
  | finish s accepted => simp [Suffix.empty, replay, accepted]
  | advance s t op w rest edge _ ih => simp [Suffix.prepend, replay, edge, ih]

theorem admissible_endpoints {p : Problem} {s : State p} {r : Suffix}
    (h : Admissible p s r) :
    r.queryEnd = s.query.val + pathQuerySpan r.path ∧
    r.refEnd = s.reference.val + pathRefSpan r.path ∧
    r.queryEnd ≤ p.query.size ∧ r.refEnd ≤ p.reference.size := by
  induction h with
  | finish s _ =>
    have hq := s.query.isLt
    have hr := s.reference.isLt
    simp only [Suffix.empty, pathQuerySpan, pathRefSpan, List.map_nil, List.sum_nil, Nat.add_zero]
    exact ⟨True.intro, True.intro, by omega, by omega⟩
  | advance s t op weight suffix edge _ ih =>
    obtain ⟨hq, hr, _, _⟩ := transition_coordinates p s t op weight edge
    obtain ⟨eqQ, eqR, qBound, rBound⟩ := ih
    simp only [Suffix.prepend, pathQuerySpan, pathRefSpan, List.map_cons, List.sum_cons]
    unfold pathQuerySpan at eqQ
    unfold pathRefSpan at eqR
    exact ⟨by omega, by omega, qBound, rBound⟩

theorem solved_traceback_replays {p : Problem} {s : State p} {result : Suffix}
    (h : solve p s = some result) : replay p s result.path = some result :=
  admissible_replay (solve_optimal h).1

theorem clipped_traceback_consumption {p : Problem} {s : State p} {r : Suffix}
    (valid : Admissible p s r) :
    queryConsumption (clippedCigar p.query.size (pack s r)) = p.query.size ∧
    s.reference.val + refConsumption (clippedCigar p.query.size (pack s r)) = r.refEnd := by
  obtain ⟨qh, rh, bound, _⟩ := admissible_endpoints valid
  simp only [clippedCigar, pack, cigar_query_consumption_append, cigar_ref_consumption_append,
    softClip_query_span, softClip_ref_span, pathCigar_query_span, pathCigar_ref_span]
  omega

end DP
end KiraAligner
