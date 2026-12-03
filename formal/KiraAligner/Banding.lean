import KiraAligner.SmithWaterman

namespace KiraAligner
namespace Banding

def fixed (offset : Int) (width : Nat) (q r : Nat) : Bool :=
  decide (-(width : Int) ≤ (r : Int) - q - offset ∧ (r : Int) - q - offset ≤ width)

def recenter (static previousBest : Int) (maxDrift : Nat) : Int :=
  max (static - maxDrift) (min (static + maxDrift) (previousBest + 1))

theorem recenter_within_drift (static previousBest : Int) (maxDrift : Nat) :
    static - maxDrift ≤ recenter static previousBest maxDrift ∧
      recenter static previousBest maxDrift ≤ static + maxDrift := by
  unfold recenter
  omega

def exploredRows (centers : Array Int) (width : Nat) (q r : Nat) : Bool :=
  match centers[q]? with
  | some center => decide (center - width ≤ (r : Int) ∧ (r : Int) ≤ center + width)
  | none => false

def bandIndex (lo hi column : Nat) : Option Nat :=
  if lo ≤ column ∧ column ≤ hi then some (column - lo) else none

theorem bandIndex_roundtrip {lo hi column localColumn : Nat}
    (h : bandIndex lo hi column = some localColumn) :
    lo + localColumn = column ∧ localColumn < hi + 1 - lo := by
  unfold bandIndex at h
  split at h
  · rename_i inBounds
    obtain ⟨lower, upper⟩ := inBounds
    have eq := Option.some.inj h
    omega
  · contradiction

def xDrop (threshold best rowBest : Int) : Bool :=
  decide (0 < threshold ∧ threshold < best - rowBest)

theorem xDrop_eq_false_of_within {threshold best rowBest : Int}
    (within : best - rowBest ≤ threshold) : xDrop threshold best rowBest = false := by
  simp [xDrop, Int.not_lt.mpr within]

/-- Each retained path replays in a search with all rows and columns enabled. -/
theorem restrict_sound {query reference : Array UInt8} {cfg : AffineConfig}
    {allowed : Nat → Nat → Bool} {s : DP.State (SW.problem query reference cfg allowed)}
    {path : DP.Suffix}
    (h : DP.Admissible (SW.problem query reference cfg allowed) s path) :
    DP.Admissible (SW.problem query reference cfg) s path := by
  induction h with
  | finish s _ => exact DP.Admissible.finish (p := SW.problem query reference cfg) s rfl
  | advance s t op w tail edge _ ih =>
    refine DP.Admissible.advance (p := SW.problem query reference cfg) s t op w tail ?_ ih
    unfold DP.transition at edge ⊢
    split at edge
    · simpa [SW.problem, DP.stepWeight] using edge
    · contradiction

theorem restricted_score_le_full {query reference : Array UInt8} {cfg : AffineConfig}
    {allowed : Nat → Nat → Bool} {restricted full : AffineResult}
    (hRestricted : SW.restrictedLocal query reference cfg allowed = some restricted)
    (hFull : smithWaterman query reference cfg = some full) :
    restricted.score ≤ full.score := by
  obtain ⟨s, member, path, valid, packed⟩ := (DP.bestFrom_optimal hRestricted).1
  rw [← packed]
  exact (smithWaterman_optimal hFull).2 s member path (restrict_sound valid)

theorem restricted_score_eq_full_of_surviving_optimum
    {query reference : Array UInt8} {cfg : AffineConfig}
    {allowed : Nat → Nat → Bool} {restricted full : AffineResult}
    (hRestricted : SW.restrictedLocal query reference cfg allowed = some restricted)
    (hFull : smithWaterman query reference cfg = some full)
    (survives : ∃ s ∈ SW.starts query.size reference.size, ∃ path,
      DP.Admissible (SW.problem query reference cfg allowed) s path ∧ path.score = full.score) :
    restricted.score = full.score := by
  obtain ⟨s, member, path, valid, score⟩ := survives
  refine Int.le_antisymm (restricted_score_le_full hRestricted hFull) ?_
  rw [← score]
  exact (DP.bestFrom_optimal hRestricted).2 s member path valid

namespace Adaptive

structure Policy where
  offset : Int := 0
  width : Nat := 1
  recenterRows : Bool := true
  maxDrift : Nat := 16
  xdrop : Int := 0
  abortScore : Option Int := none
  clipPenalty : Int := 0
  deriving Repr

structure Span where
  first : Nat
  last : Nat
  deriving Repr, DecidableEq

def rowBounds (referenceLength : Nat) (center : Int) (width : Nat) : Option Span :=
  let lo := max 1 (center - width)
  let hi := min (referenceLength : Int) (center + width)
  if lo ≤ hi then some ⟨lo.toNat, hi.toNat⟩ else none

theorem rowBounds_in_reference {r : Nat} {center : Int} {width : Nat} {span : Span}
    (h : rowBounds r center width = some span) :
    1 ≤ span.first ∧ span.first ≤ span.last ∧ span.last ≤ r := by
  unfold rowBounds at h
  dsimp only at h
  split at h
  · rename_i valid
    have eq := Option.some.inj h
    subst span
    dsimp
    omega
  · contradiction

structure Trace where
  queryStart : Nat
  refStart : Nat
  score : Int
  reversePath : List AlignStep
  deriving Repr

def Trace.emptyAt (q r : Nat) : Trace := ⟨q, r, 0, []⟩

def Trace.extend (trace : Trace) (op : AlignStep) (weight : Int) : Trace :=
  { trace with score := trace.score + weight, reversePath := op :: trace.reversePath }

def Trace.finish (trace : Trace) (q r : Nat) : AffineResult :=
  ⟨trace.score, trace.queryStart, q, trace.refStart, r, trace.reversePath.reverse⟩

structure Cell where
  best : Trace
  insertion : Option Trace
  deletion : Option Trace
  deriving Repr

structure Row where
  first : Nat
  cells : Array Cell
  deriving Repr

def Row.get (row : Row) (column : Nat) : Option Cell :=
  if row.first ≤ column then row.cells[column - row.first]? else none

def gap (cfg : AffineConfig) (op : AlignStep) (parent : Option Cell)
    (continuing : Cell → Option Trace) : Option Trace := do
  let source ← parent
  let opening := source.best.extend op (-cfg.gapOpen - cfg.gapExtend)
  let extension := (continuing source).map (fun trace => trace.extend op (-cfg.gapExtend))
  DP.best Trace.score (opening :: extension.toList)

/-- The previous diagonal falls back to a zero-valued local start when the
band omits it. Missing horizontal and vertical predecessors open no gaps. -/
def cell (query reference : Array UInt8) (cfg : AffineConfig) (previous current : Row)
    (i j : Nat) : Cell :=
  let parent := (previous.get (j - 1)).map Cell.best
  let origin := parent.getD (Trace.emptyAt (i - 1) (j - 1))
  let weight := if query[i - 1]? = reference[j - 1]? then cfg.matchReward else -cfg.mismatchPenalty
  let diagonal := origin.extend .diagonal weight
  let insertion := gap cfg .insertion (previous.get j) Cell.insertion
  let deletion := gap cfg .deletion (current.get (j - 1)) Cell.deletion
  let choices := (Trace.emptyAt i j) :: diagonal :: (insertion.toList ++ deletion.toList)
  ⟨(DP.best Trace.score choices).getD (Trace.emptyAt i j), insertion, deletion⟩

private theorem best_with_zero_nonnegative (i j : Nat) (candidates : List Trace) :
    0 ≤ ((DP.best Trace.score (Trace.emptyAt i j :: candidates)).getD (Trace.emptyAt i j)).score := by
  have member : Trace.emptyAt i j ∈ Trace.emptyAt i j :: candidates := List.mem_cons_self
  obtain ⟨winner, pick, bound⟩ := DP.best_covers Trace.score member
  rw [pick]
  exact bound

theorem cell_nonnegative (query reference : Array UInt8) (cfg : AffineConfig)
    (previous current : Row) (i j : Nat) :
    0 ≤ (cell query reference cfg previous current i j).best.score :=
  best_with_zero_nonnegative i j _

structure VisitedRow where
  queryEnd : Nat
  center : Int
  span : Option Span
  score : Int
  deriving Repr

structure SearchResult where
  alignment : AffineResult
  visitedRows : List VisitedRow
  earlyAbort : Bool
  deriving Repr

def search (query reference : Array UInt8) (cfg : AffineConfig) (policy : Policy) : SearchResult :=
  Id.run do
    let mut previous : Row := ⟨1, #[]⟩
    let mut best := (Trace.emptyAt 0 0).finish 0 0
    let mut bestAtEnd := best
    let mut adaptiveCenter := 1 + policy.offset
    let mut rows := []
    let mut earlyAbort := false
    for i in [1:query.size + 1] do
      let static := (i : Int) + policy.offset
      let center := if policy.recenterRows then recenter static (adaptiveCenter - 1) policy.maxDrift else static
      let span := rowBounds reference.size center (max 1 policy.width)
      if let some limits := span then
        let mut current : Row := ⟨limits.first, #[]⟩
        let mut rowBest := (Trace.emptyAt 0 0).finish 0 0
        for j in [limits.first:limits.last + 1] do
          let here := cell query reference cfg previous current i j
          current := { current with cells := current.cells.push here }
          if rowBest.score < here.best.score then
            rowBest := here.best.finish i j
        rows := ⟨i, center, span, rowBest.score⟩ :: rows
        previous := current
        if best.score < rowBest.score then best := rowBest
        if i == query.size then bestAtEnd := rowBest
        if policy.recenterRows then
          let column := if 0 < rowBest.score then (rowBest.refEnd : Int) else adaptiveCenter
          adaptiveCenter := recenter ((i : Int) + 1 + policy.offset) column policy.maxDrift
        let insufficient := policy.abortScore.any fun threshold =>
          best.score + cfg.matchReward * (query.size - i) < threshold
        if xDrop policy.xdrop best.score rowBest.score || insufficient then
          earlyAbort := true
          break
      else
        rows := ⟨i, center, span, 0⟩ :: rows
        previous := ⟨1, #[]⟩
    return ⟨SW.preferQueryEnd policy.clipPenalty best bestAtEnd, rows.reverse, earlyAbort⟩

end Adaptive
end Banding
end KiraAligner
