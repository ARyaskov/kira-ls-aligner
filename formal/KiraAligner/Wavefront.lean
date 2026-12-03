import KiraAligner.AffineDP

namespace KiraAligner
namespace Wavefront

structure Costs where
  mismatch : Nat
  gapOpen : Nat
  insExtend : Nat
  delExtend : Nat
  deriving Repr

def Costs.scored (cfg : AffineConfig) : Option Costs :=
  if 0 < cfg.matchReward ∧ 0 < cfg.mismatchPenalty ∧
    0 ≤ cfg.gapOpen ∧ 0 < cfg.gapExtend then
    some ⟨(cfg.matchReward + cfg.mismatchPenalty).toNat, cfg.gapOpen.toNat,
      (cfg.matchReward + cfg.gapExtend).toNat, cfg.gapExtend.toNat⟩
  else none

def Costs.lookback (c : Costs) : Nat :=
  max c.mismatch (max (c.gapOpen + c.insExtend) (c.gapOpen + c.delExtend))

inductive Source where
  | mismatch
  | insOpen
  | delOpen
  | insExtend
  | delExtend
  deriving DecidableEq

def Costs.delay (c : Costs) : Source → Nat
  | .mismatch => c.mismatch
  | .insOpen => c.gapOpen + c.insExtend
  | .delOpen => c.gapOpen + c.delExtend
  | .insExtend => c.insExtend
  | .delExtend => c.delExtend

theorem delay_le_lookback (c : Costs) (source : Source) : c.delay source ≤ c.lookback := by
  cases source <;> simp only [Costs.delay, Costs.lookback] <;> omega

theorem retired_layer_is_unreachable (c : Costs) (source : Source)
    (current future past : Nat) (later : current < future)
    (retired : past + c.lookback < current) :
    past + c.delay source ≠ future := by
  have delay := delay_le_lookback c source
  omega

/-- Underflowing score differences denote absent layers. -/
def readScore {α : Type} (history : Nat → α) (score delay : Nat) : Option α :=
  if delay ≤ score then some (history (score - delay)) else none

theorem history_window_suffices {α : Type} (c : Costs) (full retired : Nat → α)
    (score : Nat) (same : ∀ layer, layer + c.lookback ≥ score → retired layer = full layer)
    (source : Source) :
    readScore retired score (c.delay source) = readScore full score (c.delay source) := by
  unfold readScore
  split
  · rename_i present
    have bound := delay_le_lookback c source
    rw [same _ (by omega)]
  · rfl

structure Vertex where
  query : Nat
  reference : Nat
  previous : AlignStep
  deriving DecidableEq, Repr

structure Trace where
  current : Vertex
  referenceStart : Nat
  reversePath : List AlignStep
  deriving Repr

def Vertex.diagonal (v : Vertex) : Int := (v.reference : Int) - v.query
def Vertex.antidiagonal (v : Vertex) : Nat := v.query + v.reference

def Trace.move (trace : Trace) (op : AlignStep) : Trace :=
  { trace with
    current := ⟨trace.current.query + op.queryDelta, trace.current.reference + op.refDelta, op⟩
    reversePath := op :: trace.reversePath }

theorem diagonal_transition (trace : Trace) (op : AlignStep) :
    (trace.move op).current.diagonal =
      trace.current.diagonal + (op.refDelta : Int) - op.queryDelta := by
  simp only [Trace.move, Vertex.diagonal, Int.natCast_add]
  omega

/-- For equal diagonals, a greater offset has a greater antidiagonal. -/
theorem farther_has_larger_antidiagonal {first second : Vertex}
    (diagonal : first.diagonal = second.diagonal) (farther : first.query ≤ second.query) :
    first.antidiagonal ≤ second.antidiagonal := by
  unfold Vertex.diagonal at diagonal
  unfold Vertex.antidiagonal
  omega

def retained (drop best : Nat) (trace : Trace) : Bool :=
  decide (best ≤ trace.current.antidiagonal + drop)

def prune (drop : Nat) (front : List Trace) : List Trace :=
  let furthest := front.foldl (fun best trace => max best trace.current.antidiagonal) 0
  front.filter (retained drop furthest)

theorem prune_sound (drop : Nat) (front : List Trace) (trace : Trace)
    (h : trace ∈ prune drop front) : trace ∈ front :=
  (List.mem_filter.mp h).1

theorem conditional_optimality {α : Type} {path : α → Prop} {kept : α → Prop} {loss : α → Nat}
    {result optimum : α}
    (resultValid : path result) (globalLower : ∀ t, path t → loss optimum ≤ loss t)
    (keptOptimum : kept optimum) (leastKept : ∀ t, kept t → loss result ≤ loss t) :
    loss result = loss optimum :=
  Nat.le_antisymm (leastKept optimum keptOptimum) (globalLower result resultValid)

def Trace.canMove (query reference : Array UInt8) (trace : Trace) (op : AlignStep) : Bool :=
  decide (trace.current.query + op.queryDelta ≤ query.size ∧
    trace.current.reference + op.refDelta ≤ reference.size)

def Trace.exact (query reference : Array UInt8) (trace : Trace) : Bool :=
  trace.canMove query reference .diagonal &&
    query[trace.current.query]? == reference[trace.current.reference]?

/-- All zero-cost prefixes of each seed are retained. This keeps boundary
and gap-state behavior independent of furthest-offset compression. -/
def closeMatches (query reference : Array UInt8) : Nat → Trace → List Trace
  | 0, trace => [trace]
  | n + 1, trace => trace ::
    if trace.exact query reference then
      closeMatches query reference n (trace.move .diagonal)
    else []

theorem exact_extension_in_bounds (query reference : Array UInt8) (trace : Trace)
    (h : trace.exact query reference = true) :
    (trace.move .diagonal).current.query ≤ query.size ∧
    (trace.move .diagonal).current.reference ≤ reference.size := by
  simp only [Trace.exact, Trace.canMove, Bool.and_eq_true, decide_eq_true_eq] at h
  exact h.1

def Source.operation : Source → AlignStep
  | .mismatch => .diagonal
  | .insOpen | .insExtend => .insertion
  | .delOpen | .delExtend => .deletion

def paidAllowed (query reference : Array UInt8) (source : Source) (trace : Trace) : Bool :=
  let op := source.operation
  let applicable := match source with
    | .mismatch => !trace.exact query reference
    | .insOpen | .delOpen => decide (trace.current.previous ≠ op)
    | .insExtend | .delExtend => decide (trace.current.previous = op)
  trace.canMove query reference op && applicable

def paidStep (query reference : Array UInt8) (source : Source) (trace : Trace) : Option Trace :=
  if paidAllowed query reference source trace then some (trace.move source.operation) else none

def deduplicate : List Trace → List Trace
  | [] => []
  | trace :: rest =>
    let kept := deduplicate rest
    if kept.any (fun other => decide (other.current = trace.current)) then kept else trace :: kept

theorem deduplicate_sound {trace : Trace} {front : List Trace}
    (h : trace ∈ deduplicate front) : trace ∈ front := by
  induction front with
  | nil => exact h
  | cons first rest ih =>
    rw [deduplicate] at h
    split at h
    · exact List.mem_cons_of_mem _ (ih h)
    · rcases List.mem_cons.mp h with rfl | restH
      · exact List.mem_cons_self
      · exact List.mem_cons_of_mem _ (ih restH)

def Covers (front : List Trace) (trace : Trace) : Prop :=
  ∃ stored ∈ front, stored.current = trace.current

theorem deduplicate_covers {trace : Trace} {front : List Trace} (h : trace ∈ front) :
    Covers (deduplicate front) trace := by
  induction front with
  | nil => contradiction
  | cons head tail ih =>
    rw [deduplicate]
    rcases List.mem_cons.mp h with q | member
    · subst trace
      split
      · rename_i duplicate
        obtain ⟨other, kept, same⟩ := List.any_eq_true.mp duplicate
        exact ⟨other, kept, of_decide_eq_true same⟩
      · exact ⟨head, List.mem_cons_self, rfl⟩
    · obtain ⟨other, kept, same⟩ := ih member
      split
      · exact ⟨other, kept, same⟩
      · exact ⟨other, List.mem_cons_of_mem _ kept, same⟩

def sources : List Source := [.mismatch, .insOpen, .delOpen, .insExtend, .delExtend]

def paidSeeds (query reference : Array UInt8) (costs : Costs) (history : Array (List Trace))
    (score : Nat) : List Trace :=
  sources.flatMap fun source =>
    let prior := (readScore (fun s => history[s]?.getD []) score (costs.delay source)).getD []
    prior.filterMap (paidStep query reference source)

def closeSeeds (query reference : Array UInt8) (seeds : List Trace) : List Trace :=
  seeds.flatMap (closeMatches query reference query.size)

def step (query reference : Array UInt8) (costs : Costs) (history : Array (List Trace))
    (score : Nat) : List Trace :=
  deduplicate (closeSeeds query reference (paidSeeds query reference costs history score))

theorem step_history_window_suffices (query reference : Array UInt8) (costs : Costs)
    (full retired : Array (List Trace)) (score : Nat)
    (same : ∀ layer, layer + costs.lookback ≥ score →
      retired[layer]?.getD [] = full[layer]?.getD []) :
    step query reference costs retired score = step query reference costs full score := by
  unfold step paidSeeds
  simp_rw [history_window_suffices costs _ _ score same]

structure Result where
  loss : Nat
  refStart : Nat
  refEnd : Nat
  path : List AlignStep
  deriving Repr

def endpoint (query reference : Array UInt8) (ep : ReferenceEndpoints) (trace : Trace) : Bool :=
  trace.current.query == query.size &&
    (ep.freeTrailing || trace.current.reference == reference.size)

def Result.fromTrace (loss : Nat) (trace : Trace) : Result :=
  ⟨loss, trace.referenceStart, trace.current.reference, trace.reversePath.reverse⟩

def origin (r : Nat) : Trace := ⟨⟨0, r, .diagonal⟩, r, []⟩

/-- Route reachability retains the successive zero-cost and paid moves,
with the exact charged loss at every intermediate state. -/
inductive Reachable (query reference : Array UInt8) (costs : Costs) (ep : ReferenceEndpoints) :
    Nat → Trace → Prop where
  | start (r : Nat) (lead : r ≤ ep.leading reference.size) :
    Reachable query reference costs ep 0 (origin r)
  | same (loss : Nat) (trace : Trace) (before : Reachable query reference costs ep loss trace)
      (matchBase : trace.exact query reference = true) :
    Reachable query reference costs ep loss (trace.move .diagonal)
  | paid (loss : Nat) (source : Source) (trace dest : Trace)
      (before : Reachable query reference costs ep loss trace)
      (moves : paidStep query reference source trace = some dest) :
    Reachable query reference costs ep (loss + costs.delay source) dest

def keep (adaptiveDrop : Option Nat) (front : List Trace) : List Trace :=
  adaptiveDrop.elim front (fun drop => prune drop front)

theorem keep_sound {adaptiveDrop : Option Nat} {front : List Trace} {trace : Trace}
    (h : trace ∈ keep adaptiveDrop front) : trace ∈ front := by
  cases adaptiveDrop with
  | none => exact h
  | some drop => exact prune_sound drop front trace h

def zeroSeeds (reference : Array UInt8) (ep : ReferenceEndpoints) : List Trace :=
  (List.range (ep.leading reference.size + 1)).map origin

def zero (query reference : Array UInt8) (ep : ReferenceEndpoints) : List Trace :=
  deduplicate (closeSeeds query reference (zeroSeeds reference ep))

def search (query reference : Array UInt8) (costs : Costs)
    (ep : ReferenceEndpoints) (adaptiveDrop : Option Nat) :
    Nat → Array (List Trace) → Option (Nat × Trace)
  | 0, _ => none
  | fuel + 1, history =>
    let score := history.size
    let next := keep adaptiveDrop (step query reference costs history score)
    match next.find? (endpoint query reference ep) with
    | some done => some (score, done)
    | none => search query reference costs ep adaptiveDrop fuel (history.push next)

/-- A loss-ordered reference search over complete wavefront states.
Positive extension and mismatch costs make paid dependencies strictly older. -/
def align (query reference : Array UInt8) (costs : Costs) (ep : ReferenceEndpoints)
    (budget : Nat) (adaptiveDrop : Option Nat := none) : Option Result :=
  if costs.mismatch == 0 || costs.insExtend == 0 || costs.delExtend == 0 then
    none
  else
    let initial := keep adaptiveDrop (zero query reference ep)
    match initial.find? (endpoint query reference ep) with
    | some done => some (Result.fromTrace 0 done)
    | none => (search query reference costs ep adaptiveDrop budget #[initial]).map
        (fun (loss, done) => Result.fromTrace loss done)

theorem closeMatches_sound {query reference : Array UInt8} {costs : Costs}
    {ep : ReferenceEndpoints} {loss : Nat} {seed trace : Trace} (fuel : Nat)
    (hSeed : Reachable query reference costs ep loss seed)
    (hTrace : trace ∈ closeMatches query reference fuel seed) :
    Reachable query reference costs ep loss trace := by
  induction fuel generalizing seed with
  | zero =>
    have eq : trace = seed := by simpa [closeMatches] using hTrace
    simpa [eq] using hSeed
  | succ n ih =>
    rw [closeMatches] at hTrace
    rcases List.mem_cons.mp hTrace with eq | later
    · simpa [eq] using hSeed
    · split at later
      · rename_i matched
        exact ih (.same loss seed hSeed matched) later
      · simp at later

theorem zero_sound {query reference : Array UInt8} {costs : Costs}
    {ep : ReferenceEndpoints} {trace : Trace} (h : trace ∈ zero query reference ep) :
    Reachable query reference costs ep 0 trace := by
  obtain ⟨seed, fromLead, fromSeed⟩ := List.mem_flatMap.mp (deduplicate_sound h)
  obtain ⟨r, inRange, eq⟩ := List.mem_map.mp fromLead
  subst seed
  have lead := List.mem_range.mp inRange
  exact closeMatches_sound _ (.start r (by omega)) fromSeed

def Costs.positive (costs : Costs) : Prop :=
  0 < costs.mismatch ∧ 0 < costs.insExtend ∧ 0 < costs.delExtend

theorem delay_pos (costs : Costs) (h : costs.positive) (source : Source) :
    0 < costs.delay source := by
  rcases h with ⟨mismatch, insertion, deletion⟩
  cases source <;> simp only [Costs.delay] <;> omega

theorem closeMatches_self (query reference : Array UInt8) (n : Nat) (trace : Trace) :
    trace ∈ closeMatches query reference n trace := by
  cases n <;> exact List.mem_cons_self

theorem closeMatches_next {query reference : Array UInt8} {fuel : Nat}
    {seed trace : Trace} (fits : query.size ≤ fuel + seed.current.query)
    (seen : trace ∈ closeMatches query reference fuel seed)
    (matched : trace.exact query reference = true) :
    trace.move .diagonal ∈ closeMatches query reference fuel seed := by
  induction fuel generalizing seed with
  | zero =>
    have eq : trace = seed := by simpa [closeMatches] using seen
    have inBounds := (exact_extension_in_bounds query reference trace matched).1
    subst seed
    simp only [Trace.move, AlignStep.queryDelta] at inBounds
    omega
  | succ n ih =>
    rw [closeMatches] at seen ⊢
    rcases List.mem_cons.mp seen with eq | rest
    · subst seed
      apply List.mem_cons_of_mem
      simpa only [matched, if_true] using closeMatches_self query reference n (trace.move .diagonal)
    · split at rest
      · rename_i matchedSeed
        apply List.mem_cons_of_mem
        simp only [matchedSeed, if_true]
        apply ih _ rest
        simp only [Trace.move, AlignStep.queryDelta]
        omega
      · simp at rest

theorem closeSeeds_next {query reference : Array UInt8} {seeds : List Trace}
    {trace : Trace} (seen : trace ∈ closeSeeds query reference seeds)
    (matched : trace.exact query reference = true) :
    trace.move .diagonal ∈ closeSeeds query reference seeds := by
  obtain ⟨seed, member, extension⟩ := List.mem_flatMap.mp seen
  exact List.mem_flatMap.mpr ⟨seed, member, closeMatches_next (by omega) extension matched⟩

theorem exact_congr {query reference : Array UInt8} {first second : Trace}
    (same : first.current = second.current) :
    first.exact query reference = second.exact query reference := by
  simp [Trace.exact, Trace.canMove, same]

theorem move_current_congr {first second : Trace} (same : first.current = second.current)
    (op : AlignStep) : (first.move op).current = (second.move op).current := by
  simp [Trace.move, same]

theorem paidStep_transport {query reference : Array UInt8} {source : Source}
    {original alternative dest : Trace} (same : alternative.current = original.current)
    (h : paidStep query reference source original = some dest) :
    ∃ other, paidStep query reference source alternative = some other ∧ other.current = dest.current := by
  have allowed : paidAllowed query reference source alternative =
      paidAllowed query reference source original := by
    cases source <;> simp [paidAllowed, Trace.canMove, same, exact_congr same]
  unfold paidStep at h
  split at h
  · rename_i yes
    have eq := Option.some.inj h
    subst dest
    exact ⟨_, by simp [paidStep, allowed, yes], move_current_congr same _⟩
  · contradiction

theorem zero_covers {query reference : Array UInt8} {costs : Costs} (valid : costs.positive)
    {ep : ReferenceEndpoints} {score : Nat} {trace : Trace}
    (reachable : Reachable query reference costs ep score trace) (z : score = 0) :
    Covers (zero query reference ep) trace := by
  apply deduplicate_covers
  induction reachable with
  | start r leading =>
    exact List.mem_flatMap.mpr
      ⟨origin r, List.mem_map.mpr ⟨r, List.mem_range.mpr (by omega), rfl⟩,
        closeMatches_self query reference query.size _⟩
  | same s t _ matched ih => exact closeSeeds_next (ih z) matched
  | paid s source t dest _ _ ih =>
    have positive := delay_pos costs valid source
    omega

def HistorySound (query reference : Array UInt8) (costs : Costs) (ep : ReferenceEndpoints)
    (history : Array (List Trace)) : Prop :=
  ∀ score trace, trace ∈ history[score]?.getD [] →
    Reachable query reference costs ep score trace

def HistoryComplete (query reference : Array UInt8) (costs : Costs) (ep : ReferenceEndpoints)
    (history : Array (List Trace)) : Prop :=
  ∀ score trace, score < history.size → Reachable query reference costs ep score trace →
    Covers (history[score]?.getD []) trace

theorem step_covers {query reference : Array UInt8} {costs : Costs} (valid : costs.positive)
    {ep : ReferenceEndpoints} {history : Array (List Trace)} {s : Nat} {trace : Trace}
    (historyComplete : HistoryComplete query reference costs ep history)
    (reachable : Reachable query reference costs ep s trace)
    (nonzero : 0 < s) (indexed : s = history.size) :
    Covers (step query reference costs history s) trace := by
  suffices raw : Covers (closeSeeds query reference (paidSeeds query reference costs history s)) trace by
    obtain ⟨candidate, other, same⟩ := raw
    obtain ⟨stored, member, eq⟩ := deduplicate_covers other
    exact ⟨stored, member, eq.trans same⟩
  induction reachable with
  | start => omega
  | same score route _ matched ih =>
    obtain ⟨candidate, member, same⟩ := ih nonzero indexed
    have goodMatch : candidate.exact query reference = true := (exact_congr same).trans matched
    exact ⟨_, closeSeeds_next member goodMatch, move_current_congr same .diagonal⟩
  | paid score source route dest earlier moved _ =>
    have positive := delay_pos costs valid source
    obtain ⟨candidate, member, same⟩ := historyComplete score route (by omega) earlier
    obtain ⟨stepTrace, generated, eq⟩ := paidStep_transport same moved
    have inSeeds : stepTrace ∈ paidSeeds query reference costs history (score + costs.delay source) := by
      apply List.mem_flatMap.mpr
      refine ⟨source, by cases source <;> simp [sources], List.mem_filterMap.mpr ⟨candidate, ?_, generated⟩⟩
      change candidate ∈ (readScore _ (score + costs.delay source) (costs.delay source)).getD []
      unfold readScore
      have underflow : costs.delay source ≤ score + costs.delay source := by omega
      simp only [underflow, if_true, Nat.add_sub_cancel, Option.getD_some]
      exact member
    exact ⟨stepTrace, List.mem_flatMap.mpr
      ⟨stepTrace, inSeeds, closeMatches_self query reference query.size _⟩, eq⟩

theorem step_sound {query reference : Array UInt8} {costs : Costs} {ep : ReferenceEndpoints}
    {history : Array (List Trace)} {s : Nat} {trace : Trace}
    (validHistory : HistorySound query reference costs ep history)
    (h : trace ∈ step query reference costs history s) :
    Reachable query reference costs ep s trace := by
  have seeds := deduplicate_sound h
  obtain ⟨seed, fromPaid, fromSeed⟩ := List.mem_flatMap.mp seeds
  obtain ⟨source, _, fromSource⟩ := List.mem_flatMap.mp fromPaid
  obtain ⟨prior, member, paid⟩ := List.mem_filterMap.mp fromSource
  unfold readScore at member
  split at member
  · rename_i hasSource
    have old := validHistory _ prior member
    have reached := Reachable.paid _ source prior seed old paid
    have scoreEq : s - costs.delay source + costs.delay source = s := by omega
    rw [scoreEq] at reached
    exact closeMatches_sound _ reached fromSeed
  · simp at member

theorem search_sound {query reference : Array UInt8} {costs : Costs} {ep : ReferenceEndpoints}
    {adaptiveDrop : Option Nat} {history : Array (List Trace)} {loss : Nat} {trace : Trace}
    (fuel : Nat) (validHistory : HistorySound query reference costs ep history)
    (found : search query reference costs ep adaptiveDrop fuel history = some (loss, trace)) :
    Reachable query reference costs ep loss trace ∧ endpoint query reference ep trace = true := by
  induction fuel generalizing history with
  | zero => contradiction
  | succ n ih =>
    rw [search] at found
    split at found
    · rename_i done selected
      have pair := Option.some.inj found
      cases pair
      exact ⟨step_sound validHistory (keep_sound (List.mem_of_find?_eq_some selected)),
        List.find?_some selected⟩
    · refine ih ?_ found
      intro score t member
      rw [Array.getElem?_push] at member
      split at member
      · rename_i same
        subst score
        exact step_sound validHistory (keep_sound member)
      · exact validHistory score t member

theorem endpoint_congr {query reference : Array UInt8} {ep : ReferenceEndpoints}
    {first second : Trace} (same : first.current = second.current) :
    endpoint query reference ep first = endpoint query reference ep second := by
  simp [endpoint, same]

theorem no_endpoint_of_find_none {query reference : Array UInt8} {ep : ReferenceEndpoints}
    {front : List Trace} {trace : Trace} (h : front.find? (endpoint query reference ep) = none)
    (covered : Covers front trace) : endpoint query reference ep trace = false := by
  obtain ⟨candidate, member, eq⟩ := covered
  rw [← endpoint_congr eq]
  exact Bool.eq_false_iff.mpr (List.find?_eq_none.mp h candidate member)

theorem search_covers {query reference : Array UInt8} {costs : Costs} {ep : ReferenceEndpoints}
    (valid : costs.positive) {history : Array (List Trace)} {loss : Nat} {trace : Trace}
    (fuel : Nat) (complete : HistoryComplete query reference costs ep history)
    (positiveSize : 0 < history.size)
    (target : Reachable query reference costs ep loss trace)
    (endAccepted : endpoint query reference ep trace = true)
    (notYet : history.size ≤ loss) (inBudget : loss < history.size + fuel) :
    ∃ earlier stored, search query reference costs ep none fuel history = some (earlier, stored) ∧
      earlier ≤ loss := by
  induction fuel generalizing history with
  | zero => omega
  | succ n ih =>
    rw [search]
    let next := step query reference costs history history.size
    change ∃ earlier stored, (match next.find? (endpoint query reference ep) with
      | some done => some (history.size, done)
      | none => search query reference costs ep none n (history.push next)) =
        some (earlier, stored) ∧ earlier ≤ loss
    cases selected : next.find? (endpoint query reference ep) with
    | some done => exact ⟨history.size, done, rfl, notYet⟩
    | none =>
      have coversNext : ∀ t, Reachable query reference costs ep history.size t → Covers next t :=
        fun t reach => step_covers valid complete reach positiveSize rfl
      have later : history.size < loss := by
        by_cases same : loss = history.size
        · subst loss
          have rejected := no_endpoint_of_find_none selected (coversNext _ target)
          rw [endAccepted] at rejected
          contradiction
        · omega
      have size : (history.push next).size = history.size + 1 := by simp
      have completeNext : HistoryComplete query reference costs ep (history.push next) := by
        intro score route age reach
        rw [Array.getElem?_push]
        split
        · rename_i eq
          subst score
          exact coversNext route reach
        · exact complete score route (by omega) reach
      exact ih completeNext (by omega) (by omega) (by omega)

theorem align_sound {query reference : Array UInt8} {costs : Costs} {ep : ReferenceEndpoints}
    {adaptiveDrop : Option Nat} {budget : Nat} {result : Result}
    (h : align query reference costs ep budget adaptiveDrop = some result) :
    ∃ trace, Reachable query reference costs ep result.loss trace ∧
      endpoint query reference ep trace = true ∧ result = Result.fromTrace result.loss trace := by
  unfold align at h
  split at h
  · contradiction
  · dsimp only at h
    split at h
    · rename_i trace selected
      have eq := Option.some.inj h
      subst result
      exact ⟨trace, zero_sound (keep_sound (List.mem_of_find?_eq_some selected)),
        List.find?_some selected, rfl⟩
    · let initial := keep adaptiveDrop (zero query reference ep)
      cases hs : search query reference costs ep adaptiveDrop budget #[initial] with
      | none =>
        change (search query reference costs ep adaptiveDrop budget #[initial]).map _ = _ at h
        simp [hs] at h
      | some pair =>
        obtain ⟨loss, trace⟩ := pair
        have initialSound : HistorySound query reference costs ep #[initial] := by
          intro s t member
          cases s with
          | zero => exact zero_sound (keep_sound member)
          | succ n => simp at member
        obtain ⟨good, finished⟩ := search_sound budget initialSound hs
        change (search query reference costs ep adaptiveDrop budget #[initial]).map _ = _ at h
        simp only [hs, Option.map_some, Option.some.injEq] at h
        subst result
        exact ⟨trace, good, finished, rfl⟩

theorem align_covers {query reference : Array UInt8} {costs : Costs} {ep : ReferenceEndpoints}
    {budget loss : Nat} {trace : Trace}
    (valid : costs.positive) (target : Reachable query reference costs ep loss trace)
    (finished : endpoint query reference ep trace = true) (within : loss ≤ budget) :
    ∃ result, align query reference costs ep budget = some result ∧ result.loss ≤ loss := by
  obtain ⟨x, i, d⟩ := valid
  have valid : costs.positive := ⟨x, i, d⟩
  let initial := zero query reference ep
  have guard : (costs.mismatch == 0 || costs.insExtend == 0 || costs.delExtend == 0) = false := by
    simp [Nat.ne_of_gt x, Nat.ne_of_gt i, Nat.ne_of_gt d]
  simp only [align, guard, Bool.false_eq_true, if_false, keep, Option.elim]
  change ∃ result, (match initial.find? (endpoint query reference ep) with
    | some done => some (Result.fromTrace 0 done)
    | none => (search query reference costs ep none budget #[initial]).map
        (fun (layer, done) => Result.fromTrace layer done)) = some result ∧ result.loss ≤ loss
  cases h : initial.find? (endpoint query reference ep) with
  | some done => exact ⟨Result.fromTrace 0 done, rfl, Nat.zero_le _⟩
  | none =>
    have positiveLoss : 0 < loss := by
      cases loss with
      | zero =>
        have rejected := no_endpoint_of_find_none h (zero_covers valid target rfl)
        rw [finished] at rejected
        contradiction
      | succ s => omega
    have initialComplete : HistoryComplete query reference costs ep #[initial] := by
      intro layer route age reach
      have sz : (#[initial] : Array (List Trace)).size = 1 := rfl
      have zeroLoss : layer = 0 := by omega
      subst layer
      exact zero_covers valid reach rfl
    obtain ⟨layer, route, selected, score⟩ := search_covers valid budget initialComplete
      (by change 0 < 1; omega) target finished (by simpa using positiveLoss)
      (by simpa [Nat.add_comm] using Nat.lt_succ_of_le within)
    exact ⟨Result.fromTrace layer route, by simp [selected], score⟩

theorem search_within_budget {query reference : Array UInt8} {costs : Costs} {ep : ReferenceEndpoints}
    {adaptiveDrop : Option Nat} {history : Array (List Trace)} {loss : Nat} {trace : Trace}
    (fuel : Nat) (found : search query reference costs ep adaptiveDrop fuel history = some (loss, trace)) :
    loss < history.size + fuel := by
  induction fuel generalizing history with
  | zero => contradiction
  | succ n ih =>
    rw [search] at found
    split at found
    · have eq := congrArg Prod.fst (Option.some.inj found)
      simp only at eq
      omega
    · have bound := ih found
      simp only [Array.size_push] at bound
      omega

theorem align_within_budget {query reference : Array UInt8} {costs : Costs} {ep : ReferenceEndpoints}
    {adaptiveDrop : Option Nat} {budget : Nat} {result : Result}
    (h : align query reference costs ep budget adaptiveDrop = some result) :
    result.loss ≤ budget := by
  unfold align at h
  split at h
  · contradiction
  · dsimp only at h
    split at h
    · have eq := Option.some.inj h
      rw [← eq]
      exact Nat.zero_le _
    · let initial := keep adaptiveDrop (zero query reference ep)
      cases hs : search query reference costs ep adaptiveDrop budget #[initial] with
      | none =>
        change (search query reference costs ep adaptiveDrop budget #[initial]).map _ = _ at h
        simp [hs] at h
      | some pair =>
        obtain ⟨loss, trace⟩ := pair
        have bound := search_within_budget budget hs
        change (search query reference costs ep adaptiveDrop budget #[initial]).map _ = _ at h
        simp only [hs, Option.map_some, Option.some.injEq] at h
        rw [← h]
        change loss ≤ budget
        change loss < 1 + budget at bound
        omega

theorem unpruned_minimum_loss {query reference : Array UInt8} {costs : Costs}
    {ep : ReferenceEndpoints} {budget : Nat} {result : Result}
    (valid : costs.positive) (found : align query reference costs ep budget = some result)
    (loss : Nat) (trace : Trace) (reachable : Reachable query reference costs ep loss trace)
    (finished : endpoint query reference ep trace = true) : result.loss ≤ loss := by
  by_cases inBudget : loss ≤ budget
  · obtain ⟨other, selected, bound⟩ := align_covers valid reachable finished inBudget
    have eq := Option.some.inj (selected.symm.trans found)
    simpa [eq] using bound
  · have bounded := align_within_budget found
    omega

theorem unpruned_failure_below_optimum {query reference : Array UInt8} {costs : Costs}
    {ep : ReferenceEndpoints} {budget : Nat}
    (noPath : ∀ loss trace, Reachable query reference costs ep loss trace →
      endpoint query reference ep trace = true → budget < loss) :
    align query reference costs ep budget = none := by
  cases found : align query reference costs ep budget with
  | none => rfl
  | some result =>
    obtain ⟨trace, valid, finished, _⟩ := align_sound found
    have tooExpensive := noPath result.loss trace valid finished
    have bounded := align_within_budget found
    omega

def scoreOnly (query reference : Array UInt8) (costs : Costs) (ep : ReferenceEndpoints)
    (budget : Nat) : Option Nat :=
  (align query reference costs ep budget).map Result.loss

end Wavefront
end KiraAligner
