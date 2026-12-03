import Std.Tactic

namespace KiraAligner.Chaining

structure Anchor where
  refId : Nat
  reverse : Bool
  readStart : Nat
  readEnd : Nat
  refStart : Nat
  refEnd : Nat
  score : Int
  deriving Repr, DecidableEq

structure Config where
  maxDist : Nat
  gapOpen : Int
  gapExtend : Int
  /-- Rounded log penalty supplied by the caller. Zero models Rust with log_gap = 0. -/
  logPenalty : Nat → Int := fun _ => 0

def clampI32 (x : Int) : Int := max (-2147483648) (min 2147483647 x)

theorem clampI32_monotone {x y : Int} (h : x ≤ y) : clampI32 x ≤ clampI32 y := by
  unfold clampI32
  omega

def anchorLength (a : Anchor) : Nat :=
  min (a.readEnd - a.readStart) (a.refEnd - a.refStart)

def startScore (a : Anchor) : Int := max a.score (anchorLength a : Int)

def transition (cfg : Config) (prev cur : Anchor) : Option Int :=
  let dq := cur.readStart - prev.readStart
  let dr := cur.refStart - prev.refStart
  let overlap := max (prev.readEnd - cur.readStart) (prev.refEnd - cur.refStart)
  let contribution := anchorLength cur - overlap
  let drift := (dq - dr) + (dr - dq)
  if prev.refId != cur.refId || prev.reverse != cur.reverse ||
      dq == 0 || dr == 0 || decide (cfg.maxDist < max dq dr) || contribution == 0 then none
  else
    let penalty := if drift = 0 then 0 else
      clampI32 (clampI32 (cfg.gapOpen + clampI32 (cfg.gapExtend * drift)) +
        cfg.logPenalty drift)
    some (clampI32 ((contribution : Int) - penalty))

structure Result where
  score : Int
  pathRev : List Anchor
  deriving Repr, DecidableEq

def single (a : Anchor) : Result := ⟨startScore a, [a]⟩

def prepend (a : Anchor) (edge : Int) (r : Result) : Result :=
  ⟨clampI32 (r.score + edge), a :: r.pathRev⟩

def replayScore (cfg : Config) : List Anchor → Option Int
  | [] => none
  | [a] => some (startScore a)
  | cur :: prev :: earlier => do
    let score ← replayScore cfg (prev :: earlier)
    let edge ← transition cfg prev cur
    return clampI32 (score + edge)

/-- Paths are monotone subsequences of the reverse coordinate-sorted input.
    Every extension must have a legal transition and carries its replayed score. -/
inductive Admissible (cfg : Config) : List Anchor → Anchor → Result → Prop
  | single (a rest) : Admissible cfg (a :: rest) a (single a)
  | skip {rest : List Anchor} {endpoint : Anchor} {r : Result} (a : Anchor) :
      Admissible cfg rest endpoint r → Admissible cfg (a :: rest) endpoint r
  | extend {rest : List Anchor} {prev : Anchor} {r : Result} {cur : Anchor} {edge : Int} :
      Admissible cfg rest prev r → transition cfg prev cur = some edge →
      Admissible cfg (cur :: rest) cur (prepend cur edge r)

theorem admissible_endpoint_replay {cfg : Config} {anchors : List Anchor} {a : Anchor}
    {r : Result} (valid : Admissible cfg anchors a r) :
    r.pathRev.head? = some a ∧ replayScore cfg r.pathRev = some r.score := by
  induction valid with
  | single a rest => simp [single, replayScore]
  | skip _ _ ih => exact ih
  | @extend rest prev r cur edge valid hedge ih =>
    rcases ih with ⟨head, replay⟩
    cases hr : r.pathRev with
    | nil => simp [hr] at head
    | cons p ps =>
      simp [hr] at head
      subst p
      rw [hr] at replay
      simp [prepend, hr, replayScore, replay, hedge]

/-- Select a maximum by score while retaining the first candidate on ties. -/
def bestOf (initial : Result) (candidates : List Result) : Result :=
  candidates.foldl (fun best x => if best.score < x.score then x else best) initial

theorem bestOf_spec (initial : Result) (xs : List Result) :
    bestOf initial xs ∈ initial :: xs ∧
      ∀ x ∈ initial :: xs, x.score ≤ (bestOf initial xs).score := by
  induction xs generalizing initial with
  | nil => simp [bestOf]
  | cons x xs ih =>
    by_cases hx : initial.score < x.score
    · have hb : bestOf initial (x :: xs) = bestOf x xs := by simp [bestOf, hx]
      obtain ⟨hm, hs⟩ := ih x
      rw [hb]
      refine ⟨List.mem_cons_of_mem _ hm, ?_⟩
      intro y hy
      rcases List.mem_cons.mp hy with rfl | hy
      · exact Int.le_trans (Int.le_of_lt hx) (hs _ (by simp))
      · exact hs _ hy
    · have hb : bestOf initial (x :: xs) = bestOf initial xs := by simp [bestOf, hx]
      obtain ⟨hm, hs⟩ := ih initial
      rw [hb]
      constructor
      · rcases List.mem_cons.mp hm with hm | hm
        · simp [hm]
        · simp [hm]
      · intro y hy
        rcases List.mem_cons.mp hy with rfl | hy
        · exact hs _ (by simp)
        rcases List.mem_cons.mp hy with rfl | hy
        · exact Int.le_trans (show y.score ≤ initial.score by omega) (hs initial (by simp))
        · exact hs _ (List.mem_cons_of_mem _ hy)

def extensions (cfg : Config) (cur : Anchor) (states : List (Anchor × Result)) : List Result :=
  states.filterMap fun (prev, r) => (transition cfg prev cur).map fun edge => prepend cur edge r

def bestEnding (cfg : Config) (cur : Anchor) (states : List (Anchor × Result)) : Result :=
  bestOf (single cur) (extensions cfg cur states)

/-- Half-open index range used for a plain score range-maximum query. -/
def rangeCandidates (entries : List Result) (first stop : Nat) : List Result :=
  (entries.drop first).take (stop - first)

def rangeMaximum (entries : List Result) (first stop : Nat) : Option Result :=
  match rangeCandidates entries first stop with
  | [] => none
  | x :: xs => some (bestOf x xs)

theorem rangeMaximum_spec {entries : List Result} {first stop : Nat} {result : Result}
    (h : rangeMaximum entries first stop = some result) :
    result ∈ rangeCandidates entries first stop ∧
      ∀ x ∈ rangeCandidates entries first stop, x.score ≤ result.score := by
  unfold rangeMaximum at h
  cases he : rangeCandidates entries first stop with
  | nil => simp [he] at h
  | cons x xs =>
    simp [he] at h
    subst result
    exact bestOf_spec x xs

/-- Restrict a reverse-sorted predecessor list by the reference-distance break,
    scanned-anchor cap, and valid-transition cap in the production inner loop. -/
def boundedExtensions (cfg : Config) (cur : Anchor) (states : List (Anchor × Result))
    (scanLimit predecessorLimit : Nat) : List Result :=
  let nearby := states.takeWhile (fun p => decide (cur.refStart - p.1.refStart ≤ cfg.maxDist))
  (extensions cfg cur (nearby.take scanLimit)).take predecessorLimit

def boundedEnding (cfg : Config) (cur : Anchor) (states : List (Anchor × Result))
    (scanLimit predecessorLimit : Nat) : Result :=
  bestOf (single cur) (boundedExtensions cfg cur states scanLimit predecessorLimit)

theorem boundedExtensions_subset {cfg : Config} {cur : Anchor}
    {states : List (Anchor × Result)} {scanLimit predecessorLimit : Nat} {r : Result}
    (h : r ∈ boundedExtensions cfg cur states scanLimit predecessorLimit) :
    r ∈ extensions cfg cur states := by
  have h := List.mem_of_mem_take h
  obtain ⟨p, hp, he⟩ := List.mem_filterMap.mp h
  have hnear := List.mem_of_mem_take hp
  exact List.mem_filterMap.mpr ⟨p, List.takeWhile_subset _ hnear, he⟩

theorem boundedEnding_upper (cfg : Config) (cur : Anchor) (states : List (Anchor × Result))
    (scanLimit predecessorLimit : Nat) :
    (boundedEnding cfg cur states scanLimit predecessorLimit).score ≤
      (bestEnding cfg cur states).score := by
  have hm := (bestOf_spec (single cur) (boundedExtensions cfg cur states scanLimit predecessorLimit)).1
  apply (bestOf_spec (single cur) (extensions cfg cur states)).2
  rcases List.mem_cons.mp hm with h | h
  · exact List.mem_cons.mpr (Or.inl h)
  · exact List.mem_cons_of_mem _ (boundedExtensions_subset h)

theorem boundedEnding_optimal_of_kept {cfg : Config} {cur : Anchor}
    {states : List (Anchor × Result)} {scanLimit predecessorLimit : Nat}
    (h : bestEnding cfg cur states ∈ single cur ::
      boundedExtensions cfg cur states scanLimit predecessorLimit) :
    (boundedEnding cfg cur states scanLimit predecessorLimit).score =
      (bestEnding cfg cur states).score :=
  Int.le_antisymm (boundedEnding_upper _ _ _ _ _) ((bestOf_spec _ _).2 _ h)

/-- Unrestricted predecessor DP in reverse input order. Each candidate extension shares a
    predecessor path. For n anchors this uses O(n²) transition evaluations. -/
def solveRev (cfg : Config) : List Anchor → List (Anchor × Result)
  | [] => []
  | cur :: earlier =>
    let states := solveRev cfg earlier
    (cur, bestEnding cfg cur states) :: states

theorem solveRev_admissible (cfg : Config) (anchors : List Anchor) :
    ∀ a r, (a, r) ∈ solveRev cfg anchors → Admissible cfg anchors a r := by
  induction anchors with
  | nil => simp [solveRev]
  | cons cur rest ih =>
    intro a r h
    simp only [solveRev, List.mem_cons] at h
    rcases h with h | h
    · have ha := congrArg Prod.fst h
      have hr := congrArg Prod.snd h
      simp only at ha hr
      subst a
      subst r
      have hm := (bestOf_spec (single cur) (extensions cfg cur (solveRev cfg rest))).1
      rcases List.mem_cons.mp hm with hsingle | hext
      · unfold bestEnding
        rw [hsingle]
        exact .single _ _
      · unfold extensions at hext
        rcases List.mem_filterMap.mp hext with ⟨⟨prev, res⟩, hp, hr⟩
        have valid := ih prev res hp
        cases ht : transition cfg prev cur with
        | none => simp [ht] at hr
        | some edge =>
          simp [ht] at hr
          unfold bestEnding extensions
          rw [← hr]
          exact .extend valid ht
    · exact .skip _ (ih _ _ h)

theorem solveRev_dominates {cfg : Config} {anchors : List Anchor} {a : Anchor}
    {path : Result} (valid : Admissible cfg anchors a path) :
    ∃ found, (a, found) ∈ solveRev cfg anchors ∧ path.score ≤ found.score := by
  induction valid with
  | single a rest =>
    refine ⟨_, List.mem_cons_self, ?_⟩
    exact (bestOf_spec _ _).2 _ (by simp)
  | skip anchor _ ih =>
    obtain ⟨r, hr, hs⟩ := ih
    exact ⟨r, List.mem_cons_of_mem _ hr, hs⟩
  | @extend rest prev path cur edge hprev ht ih =>
    obtain ⟨r, hr, hs⟩ := ih
    let states := solveRev cfg rest
    have hm : prepend cur edge r ∈ extensions cfg cur states := by
      apply List.mem_filterMap.mpr
      exact ⟨(prev, r), hr, by simp [ht]⟩
    have h1 : (prepend cur edge path).score ≤ (prepend cur edge r).score :=
      clampI32_monotone (by omega)
    have h2 : (prepend cur edge r).score ≤ (bestEnding cfg cur states).score :=
      (bestOf_spec _ _).2 _ (List.mem_cons_of_mem _ hm)
    exact ⟨_, List.mem_cons_self, Int.le_trans h1 h2⟩

def bestInReverse (cfg : Config) (anchors : List Anchor) : Option Result :=
  match (solveRev cfg anchors).map Prod.snd with
  | [] => none
  | r :: rs => some (bestOf r rs)

theorem bestInReverse_optimal {cfg : Config} {anchors : List Anchor} {best : Result}
    (hbest : bestInReverse cfg anchors = some best) :
    (∃ a, Admissible cfg anchors a best) ∧
    ∀ a path, Admissible cfg anchors a path → path.score ≤ best.score := by
  unfold bestInReverse at hbest
  cases hs : (solveRev cfg anchors).map Prod.snd with
  | nil => simp [hs] at hbest
  | cons r rs =>
    simp [hs] at hbest
    subst best
    have ⟨mem, bound⟩ := bestOf_spec r rs
    rw [← hs] at mem
    obtain ⟨⟨a, best⟩, ha, hb⟩ := List.mem_map.mp mem
    simp only at hb
    refine ⟨⟨a, hb ▸ solveRev_admissible cfg anchors a best ha⟩, ?_⟩
    intro a path hpath
    obtain ⟨found, hf, hp⟩ := solveRev_dominates hpath
    have hf' : found ∈ (solveRev cfg anchors).map Prod.snd := List.mem_map.mpr ⟨_, hf, rfl⟩
    rw [hs] at hf'
    exact Int.le_trans hp (bound _ hf')

def anchorKey (a : Anchor) : Nat × Bool × Nat × Nat × Nat × Nat :=
  (a.refId, a.reverse, a.refStart, a.readStart, a.refEnd, a.readEnd)

def bestChain (cfg : Config) (anchors : List Anchor) : Option Result :=
  let sorted := anchors.mergeSort fun a b => compare (anchorKey a) (anchorKey b) != .gt
  bestInReverse cfg sorted.reverse

end KiraAligner.Chaining
