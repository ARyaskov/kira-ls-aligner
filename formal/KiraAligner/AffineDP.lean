import KiraAligner.Scoring

namespace KiraAligner

inductive AlignStep where
  | diagonal
  | insertion
  | deletion
  deriving DecidableEq, BEq, Hashable, Repr

def AlignStep.queryDelta : AlignStep → Nat
  | .deletion => 0
  | _ => 1

def AlignStep.refDelta : AlignStep → Nat
  | .insertion => 0
  | _ => 1

structure AffineResult where
  score : Int
  queryStart : Nat
  queryEnd : Nat
  refStart : Nat
  refEnd : Nat
  path : List AlignStep
  deriving Repr

structure ReferenceEndpoints where
  maxLeading : Nat := 0
  freeTrailing : Bool := true
  deriving Repr

def ReferenceEndpoints.leading (ep : ReferenceEndpoints) (refLength : Nat) : Nat :=
  min ep.maxLeading (refLength - 1)

namespace DP

/-! The previous gap kind is part of the state. Switching gap kinds opens a
new run, and a diagonal step closes the previous run. -/

structure Problem where
  query : Array UInt8
  reference : Array UInt8
  cfg : AffineConfig
  finish : Nat → Nat → Bool
  allowed : Nat → Nat → Bool := fun _ _ => true

structure Position (q r : Nat) where
  query : Fin (q + 1)
  reference : Fin (r + 1)
  previous : AlignStep
  deriving DecidableEq, Repr

abbrev State (p : Problem) := Position p.query.size p.reference.size

def State.rank {p : Problem} (s : State p) : Nat :=
  (p.query.size - s.query.val) + (p.reference.size - s.reference.val)

def gapCost (cfg : AffineConfig) (previous next : AlignStep) : Int :=
  -cfg.gapExtend - if previous = next then 0 else cfg.gapOpen

def stop (p : Problem) (s : State p) : Bool :=
  p.allowed s.query s.reference && p.finish s.query s.reference

def stepWeight (p : Problem) (s : State p) : AlignStep → Int
  | .diagonal =>
    if p.query[s.query.val]? = p.reference[s.reference.val]? then
      p.cfg.matchReward else -p.cfg.mismatchPenalty
  | op => gapCost p.cfg s.previous op

def transition (p : Problem) (s : State p) (op : AlignStep) :
    Option (State p × Int) :=
  if p.allowed s.query s.reference then
    if hq : s.query.val + op.queryDelta < p.query.size + 1 then
      if hr : s.reference.val + op.refDelta < p.reference.size + 1 then
        some (⟨⟨_, hq⟩, ⟨_, hr⟩, op⟩, stepWeight p s op)
      else none
    else none
  else none

theorem transition_coordinates (p : Problem) (s t : State p) (op : AlignStep) (w : Int)
    (h : transition p s op = some (t, w)) :
    t.query.val = s.query.val + op.queryDelta ∧
    t.reference.val = s.reference.val + op.refDelta ∧ t.previous = op ∧ w = stepWeight p s op := by
  unfold transition at h
  split at h <;> try contradiction
  split at h <;> try contradiction
  split at h <;> try contradiction
  have pair := Option.some.inj h
  cases pair
  exact ⟨rfl, rfl, rfl, rfl⟩

theorem transition_decreases (p : Problem) (s t : State p) (op : AlignStep) (w : Int)
    (h : transition p s op = some (t, w)) : State.rank (p := p) t < State.rank (p := p) s := by
  obtain ⟨hq, hr, _, _⟩ := transition_coordinates p s t op w h
  have sQuery := s.query.isLt
  have sReference := s.reference.isLt
  have tQuery := t.query.isLt
  have tReference := t.reference.isLt
  cases op <;> simp [AlignStep.queryDelta, AlignStep.refDelta] at hq hr <;>
    unfold State.rank <;> omega

structure Suffix where
  queryEnd : Nat
  refEnd : Nat
  score : Int
  path : List AlignStep
  deriving DecidableEq, Repr

def Suffix.empty (q r : Nat) : Suffix := ⟨q, r, 0, []⟩

def Suffix.prepend (suffix : Suffix) (op : AlignStep) (weight : Int) : Suffix :=
  { suffix with score := weight + suffix.score, path := op :: suffix.path }

/-- Paths are specified using legal individual moves and a permitted endpoint. -/
inductive Admissible (p : Problem) : State p → Suffix → Prop where
  | finish (s) (allowed : stop p s = true) :
      Admissible p s (Suffix.empty s.query s.reference)
  | advance (s t) (op weight suffix)
      (edge : transition p s op = some (t, weight))
      (rest : Admissible p t suffix) : Admissible p s (suffix.prepend op weight)

theorem admissible_length_le_rank {p : Problem} {s : State p} {suffix : Suffix}
    (h : Admissible p s suffix) : suffix.path.length ≤ State.rank (p := p) s := by
  induction h with
  | finish => simp [Suffix.empty]
  | advance s t op w suffix edge _ ih =>
    have earlier := transition_decreases p s t op w edge
    simp only [Suffix.prepend, List.length_cons]
    omega

theorem admissible_finish_allowed {p : Problem} {s : State p} {suffix : Suffix}
    (h : Admissible p s suffix) : p.finish suffix.queryEnd suffix.refEnd = true := by
  induction h with
  | finish s accepted =>
    simp only [stop, Bool.and_eq_true] at accepted
    exact accepted.2
  | advance s t op w rest edge _ ih => exact ih

/-- The first maximum in the input order determines a stable traceback. -/
def best {α : Type} (value : α → Int) : List α → Option α
  | [] => none
  | x :: xs => match best value xs with
    | none => some x
    | some y => if value y ≤ value x then some x else some y

theorem best_spec {α : Type} (value : α → Int) (xs : List α) :
    match best value xs with
    | none => xs = []
    | some winner => winner ∈ xs ∧ ∀ x ∈ xs, value x ≤ value winner := by
  induction xs with
  | nil => rfl
  | cons x xs ih =>
    cases h : best value xs with
    | none =>
      rw [h] at ih
      change xs = [] at ih
      simp [best, ih]
    | some y =>
      rw [h] at ih
      change y ∈ xs ∧ ∀ z ∈ xs, value z ≤ value y at ih
      by_cases xy : value y ≤ value x
      · simp only [best, h, if_pos xy]
        exact ⟨List.mem_cons_self, fun z hz =>
          (List.mem_cons.mp hz).elim (fun h => h ▸ Int.le_refl _)
            (fun h => Int.le_trans (ih.2 z h) xy)⟩
      · simp only [best, h, if_neg xy]
        exact ⟨List.mem_cons_of_mem x ih.1, fun z hz =>
          (List.mem_cons.mp hz).elim (fun h => by subst z; omega)
            (fun h => ih.2 z h)⟩

theorem best_covers {α : Type} (value : α → Int) {xs : List α} {a : α} (mem : a ∈ xs) :
    ∃ result, best value xs = some result ∧ value a ≤ value result := by
  have spec := best_spec value xs
  cases eq : best value xs with
  | none =>
    rw [eq] at spec
    change xs = [] at spec
    simp [spec] at mem
  | some winner =>
    rw [eq] at spec
    exact ⟨winner, rfl, spec.2 a mem⟩

def zeroChoices (p : Problem) (s : State p) : List Suffix :=
  if stop p s then [Suffix.empty s.query s.reference] else []

structure GapValues where
  diagonal : Option Suffix
  insertion : Option Suffix
  deletion : Option Suffix

def GapValues.get (v : GapValues) : AlignStep → Option Suffix
  | .diagonal => v.diagonal
  | .insertion => v.insertion
  | .deletion => v.deletion

structure Grid (p : Problem) where
  cells : Vector (Vector GapValues (p.reference.size + 1)) (p.query.size + 1)

def Grid.lookup {p : Problem} (grid : Grid p) (s : State p) : Option Suffix :=
  (grid.cells[s.query.val][s.reference.val]).get s.previous

instance {p : Problem} : CoeFun (Grid p) (fun _ => State p → Option Suffix) :=
  ⟨Grid.lookup⟩

def extend (p : Problem) (prev : Grid p) (s : State p) (op : AlignStep) : Option Suffix := do
  let (t, weight) ← transition p s op
  let suffix ← prev t
  return suffix.prepend op weight

def moves : List AlignStep := [.diagonal, .insertion, .deletion]

def choices (p : Problem) (prev : Grid p) (s : State p) : List Suffix :=
  zeroChoices p s ++ moves.filterMap (extend p prev s)

/-- Materialize lookups to share subproblems across all successor requests. -/
def tabulate (p : Problem) (f : State p → Option Suffix) : Grid p :=
  ⟨Vector.ofFn fun (q : Fin (p.query.size + 1)) =>
    Vector.ofFn fun (r : Fin (p.reference.size + 1)) =>
      GapValues.mk (f ⟨q, r, .diagonal⟩) (f ⟨q, r, .insertion⟩) (f ⟨q, r, .deletion⟩)⟩

@[simp]
theorem tabulate_lookup (p : Problem) (f : State p → Option Suffix) (s : State p) :
    tabulate p f s = f s := by
  rcases s with ⟨q, r, k⟩
  cases k <;> simp [tabulate, Grid.lookup, GapValues.get]

/-- Layer n stores the optimum among admissible suffixes of at most n moves. -/
def solveGrid (p : Problem) : Nat → Grid p
  | 0 => tabulate p fun s => best Suffix.score (zeroChoices p s)
  | n + 1 =>
    let previous := solveGrid p n
    tabulate p fun s => best Suffix.score (choices p previous s)

private theorem zeroChoices_sound {p : Problem} {s : State p} {suffix : Suffix}
    (member : suffix ∈ zeroChoices p s) : Admissible p s suffix := by
  unfold zeroChoices at member
  split at member
  · rename_i finish
    have eq : suffix = Suffix.empty s.query s.reference := by simpa using member
    subst suffix
    exact .finish s finish
  · simp at member

theorem solveGrid_sound (p : Problem) (n : Nat) (s : State p) (suffix : Suffix)
    (solved : solveGrid p n s = some suffix) : Admissible p s suffix := by
  induction n generalizing s suffix with
  | zero =>
    simp only [solveGrid, tabulate_lookup] at solved
    have spec := best_spec Suffix.score (zeroChoices p s)
    rw [solved] at spec
    exact zeroChoices_sound spec.1
  | succ n ih =>
    simp only [solveGrid, tabulate_lookup] at solved
    have spec := best_spec Suffix.score (choices p (solveGrid p n) s)
    rw [solved] at spec
    rcases List.mem_append.mp spec.1 with left | right
    · exact zeroChoices_sound left
    · obtain ⟨op, _, hopped⟩ := List.mem_filterMap.mp right
      cases edge : transition p s op with
      | none => simp [extend, edge] at hopped
      | some dest =>
        obtain ⟨t, weight⟩ := dest
        cases rest : solveGrid p n t with
        | none => simp [extend, edge, rest] at hopped
        | some tail =>
          have eq : tail.prepend op weight = suffix := by simpa [extend, edge, rest] using hopped
          rw [← eq]
          exact .advance s t op weight tail edge (ih t tail rest)

theorem solveGrid_covers {p : Problem} {s : State p} {candidate : Suffix}
    (admissible : Admissible p s candidate) (n : Nat) (fits : candidate.path.length ≤ n) :
    ∃ solved, solveGrid p n s = some solved ∧ candidate.score ≤ solved.score := by
  induction admissible generalizing n with
  | finish s accept =>
    cases n with
    | zero =>
      simp only [solveGrid, tabulate_lookup]
      exact best_covers Suffix.score (by simp [zeroChoices, accept])
    | succ n =>
      simp only [solveGrid, tabulate_lookup]
      exact best_covers Suffix.score
        (List.mem_append_left _ (by simp [zeroChoices, accept]))
  | advance s t op w tail edge _ ih =>
    cases n with
    | zero => simp [Suffix.prepend] at fits
    | succ n =>
      have tailFits : tail.path.length ≤ n := by simpa [Suffix.prepend] using fits
      obtain ⟨betterTail, selected, bound⟩ := ih n tailFits
      have member : betterTail.prepend op w ∈ choices p (solveGrid p n) s := by
        apply List.mem_append_right
        exact List.mem_filterMap.mpr
          ⟨op, by cases op <;> simp [moves], by simp [extend, edge, selected]⟩
      obtain ⟨result, chosen, h⟩ := best_covers Suffix.score member
      exact ⟨result, by simpa only [solveGrid, tabulate_lookup] using chosen,
        Int.le_trans (by simpa [Suffix.prepend] using Int.add_le_add_left bound w) h⟩

def solve (p : Problem) : Grid p := solveGrid p (p.query.size + p.reference.size)

theorem solve_optimal {p : Problem} {s : State p} {result : Suffix}
    (h : solve p s = some result) :
    Admissible p s result ∧
      ∀ candidate, Admissible p s candidate → candidate.score ≤ result.score := by
  refine ⟨solveGrid_sound p _ s result h, ?_⟩
  intro candidate candidateValid
  have bound := admissible_length_le_rank candidateValid
  unfold State.rank at bound
  obtain ⟨winner, winnerSelected, winnerBound⟩ := solveGrid_covers candidateValid
    (p.query.size + p.reference.size) (by omega)
  have eq : winner = result := by
    unfold solve at h
    exact Option.some.inj (winnerSelected.symm.trans h)
  simpa [eq] using winnerBound

theorem solve_unreachable {p : Problem} {s : State p} (h : solve p s = none) :
    ¬ ∃ candidate, Admissible p s candidate := by
  rintro ⟨candidate, hc⟩
  have bound := admissible_length_le_rank hc
  unfold State.rank at bound
  obtain ⟨winner, selected, _⟩ := solveGrid_covers hc
    (p.query.size + p.reference.size) (by omega)
  unfold solve at h
  rw [selected] at h
  contradiction

def pack {q r : Nat} (s : Position q r) (suffix : Suffix) : AffineResult where
  score := suffix.score
  queryStart := s.query
  queryEnd := suffix.queryEnd
  refStart := s.reference
  refEnd := suffix.refEnd
  path := suffix.path

def bestFrom (p : Problem) (starts : List (State p)) : Option AffineResult :=
  let grid := solve p
  best AffineResult.score (starts.filterMap fun s => (grid s).map (pack s))

theorem bestFrom_optimal {p : Problem} {starts : List (State p)} {chosen : AffineResult}
    (h : bestFrom p starts = some chosen) :
    (∃ s ∈ starts, ∃ path, Admissible p s path ∧ pack s path = chosen) ∧
    ∀ s ∈ starts, ∀ path, Admissible p s path → path.score ≤ chosen.score := by
  let candidates := starts.filterMap fun s => (solve p s).map (pack s)
  change best AffineResult.score candidates = some chosen at h
  have spec := best_spec AffineResult.score candidates
  rw [h] at spec
  constructor
  · obtain ⟨s, member, packed⟩ := List.mem_filterMap.mp spec.1
    cases hs : solve p s with
    | none => simp [hs] at packed
    | some path =>
      exact ⟨s, member, path, (solve_optimal hs).1, by simpa [hs] using packed⟩
  · intro s member path valid
    cases hs : solve p s with
    | none => exact (solve_unreachable hs ⟨path, valid⟩).elim
    | some winner =>
      have hw : pack s winner ∈ candidates :=
        List.mem_filterMap.mpr ⟨s, member, by simp [hs]⟩
      exact Int.le_trans ((solve_optimal hs).2 path valid) (spec.2 _ hw)

theorem bestFrom_covers {p : Problem} {starts : List (State p)} {s : State p} {suffix : Suffix}
    (member : s ∈ starts) (valid : Admissible p s suffix) :
    ∃ chosen, bestFrom p starts = some chosen ∧ suffix.score ≤ chosen.score := by
  cases found : solve p s with
  | none => exact (solve_unreachable found ⟨suffix, valid⟩).elim
  | some winner =>
    have present : pack s winner ∈ starts.filterMap (fun spot => (solve p spot).map (pack spot)) :=
      List.mem_filterMap.mpr ⟨s, member, by simp [found]⟩
    obtain ⟨chosen, selected, wins⟩ := best_covers AffineResult.score present
    exact ⟨chosen, selected, Int.le_trans ((solve_optimal found).2 suffix valid) wins⟩

def referenceProblem (query reference : Array UInt8) (cfg : AffineConfig)
    (endpoints : ReferenceEndpoints) : Problem where
  query := query
  reference := reference
  cfg := cfg
  finish := fun q r => q == query.size && (endpoints.freeTrailing || r == reference.size)

def referenceStarts (query reference : Array UInt8) (cfg : AffineConfig)
    (ep : ReferenceEndpoints) : List (State (referenceProblem query reference cfg ep)) :=
  (List.finRange (reference.size + 1)).filterMap fun r =>
    if r.val ≤ ep.leading reference.size then some ⟨0, r, .diagonal⟩ else none

theorem reference_path_exists (query reference : Array UInt8) (cfg : AffineConfig)
    (ep : ReferenceEndpoints) (s : State (referenceProblem query reference cfg ep)) :
    ∃ suffix, Admissible (referenceProblem query reference cfg ep) s suffix := by
  let p := referenceProblem query reference cfg ep
  by_cases q : s.query.val < query.size
  · have r : s.reference.val < reference.size + 1 := s.reference.isLt
    let t : State p := ⟨⟨s.query.val + 1, by dsimp [p, referenceProblem]; omega⟩,
      s.reference, .insertion⟩
    have edge : transition p s .insertion = some (t, stepWeight p s .insertion) := by
      have next : s.query.val + 1 < query.size + 1 := by omega
      simp [transition, p, referenceProblem, AlignStep.queryDelta, AlignStep.refDelta, t, next, r]
    obtain ⟨rest, valid⟩ := reference_path_exists query reference cfg ep t
    exact ⟨rest.prepend .insertion _, .advance s t .insertion _ rest edge valid⟩
  · by_cases r : s.reference.val < reference.size
    · have qb : s.query.val < query.size + 1 := s.query.isLt
      let t : State p := ⟨s.query,
        ⟨s.reference.val + 1, by dsimp [p, referenceProblem]; omega⟩, .deletion⟩
      have edge : transition p s .deletion = some (t, stepWeight p s .deletion) := by
        have next : s.reference.val + 1 < reference.size + 1 := by omega
        simp [transition, p, referenceProblem, AlignStep.queryDelta, AlignStep.refDelta, t, next, qb]
      obtain ⟨rest, valid⟩ := reference_path_exists query reference cfg ep t
      exact ⟨rest.prepend .deletion _, .advance s t .deletion _ rest edge valid⟩
    · have qb : s.query.val < query.size + 1 := s.query.isLt
      have rb : s.reference.val < reference.size + 1 := s.reference.isLt
      have eqQ : s.query.val = query.size := by omega
      have eqR : s.reference.val = reference.size := by omega
      have accepted : stop p s = true := by simp [stop, p, referenceProblem, eqQ, eqR]
      exact ⟨Suffix.empty s.query s.reference, .finish s accepted⟩
termination_by State.rank (p := referenceProblem query reference cfg ep) s
decreasing_by
  all_goals exact transition_decreases _ _ _ _ _ edge

end DP

def affineAlign (query reference : Array UInt8) (cfg : AffineConfig)
    (ep : ReferenceEndpoints := {}) : Option AffineResult :=
  DP.bestFrom (DP.referenceProblem query reference cfg ep) (DP.referenceStarts query reference cfg ep)

theorem affineAlign_optimal {query reference : Array UInt8} {cfg : AffineConfig}
    {ep : ReferenceEndpoints} {result : AffineResult}
    (found : affineAlign query reference cfg ep = some result) :
    let p := DP.referenceProblem query reference cfg ep
    let starts := DP.referenceStarts query reference cfg ep
    (∃ s ∈ starts, ∃ path, DP.Admissible p s path ∧ DP.pack s path = result) ∧
    ∀ s ∈ starts, ∀ path, DP.Admissible p s path → path.score ≤ result.score :=
  DP.bestFrom_optimal found

theorem affineAlign_exists (query reference : Array UInt8) (cfg : AffineConfig)
    (ep : ReferenceEndpoints) :
    ∃ result, affineAlign query reference cfg ep = some result := by
  let origin : DP.State (DP.referenceProblem query reference cfg ep) := ⟨0, 0, .diagonal⟩
  have start : origin ∈ DP.referenceStarts query reference cfg ep := by
    apply List.mem_filterMap.mpr
    exact ⟨0, List.mem_ofFn.mpr ⟨0, rfl⟩, by simp [origin]⟩
  obtain ⟨suffix, path⟩ := DP.reference_path_exists query reference cfg ep origin
  obtain ⟨result, chosen, _⟩ := DP.bestFrom_covers start path
  exact ⟨result, chosen⟩

theorem affineAlign_endpoints {query reference : Array UInt8} {cfg : AffineConfig}
    {ep : ReferenceEndpoints} {result : AffineResult}
    (found : affineAlign query reference cfg ep = some result) :
    result.queryStart = 0 ∧ result.queryEnd = query.size ∧
    result.refStart ≤ ep.leading reference.size ∧
    (ep.freeTrailing = false → result.refEnd = reference.size) := by
  obtain ⟨s, start, tail, valid, packed⟩ := (affineAlign_optimal found).1
  have finish := DP.admissible_finish_allowed valid
  change (tail.queryEnd == query.size && (ep.freeTrailing || tail.refEnd == reference.size)) = true at finish
  simp only [Bool.and_eq_true] at finish
  obtain ⟨qend, rend⟩ := finish
  obtain ⟨r, _, selected⟩ := List.mem_filterMap.mp start
  split at selected
  · rename_i leading
    have same := Option.some.inj selected
    rw [← packed, ← same]
    exact ⟨rfl, beq_iff_eq.mp qend, leading, fun fixed => by simpa [fixed] using rend⟩
  · contradiction

end KiraAligner
