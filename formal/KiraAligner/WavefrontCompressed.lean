import KiraAligner.WavefrontAffine

namespace KiraAligner
namespace WavefrontCompressed

open Wavefront

abbrev Front := List Trace

/-- A diagonal remembers the reachable traceback with maximal query offset.
Input order settles a traceback tie. -/
def furthest (diagonal : Int) (candidates : Front) : Option Trace :=
  DP.best (fun t : Trace => t.current.query)
    (candidates.filter (fun t => decide (t.current.diagonal = diagonal)))

theorem furthest_spec (diagonal : Int) (candidates : Front) :
    match furthest diagonal candidates with
    | none => ∀ t ∈ candidates, t.current.diagonal ≠ diagonal
    | some winner => winner ∈ candidates ∧ winner.current.diagonal = diagonal ∧
        ∀ t ∈ candidates, t.current.diagonal = diagonal → t.current.query ≤ winner.current.query := by
  let front := candidates.filter (fun t : Trace => decide (t.current.diagonal = diagonal))
  have spec := DP.best_spec (fun t : Trace => (t.current.query : Int)) front
  have mem : ∀ t : Trace, t ∈ front ↔ t ∈ candidates ∧ t.current.diagonal = diagonal := by
    intro t
    simp [front]
  cases h : furthest diagonal candidates with
  | none =>
    change DP.best (fun t : Trace => (t.current.query : Int)) front = none at h
    rw [h] at spec
    intro t ht same
    have present := (mem t).mpr ⟨ht, same⟩
    simp [spec] at present
  | some winner =>
    change DP.best (fun t : Trace => (t.current.query : Int)) front = some winner at h
    rw [h] at spec
    obtain ⟨existsIn, correctDiagonal⟩ := (mem winner).mp spec.1
    refine ⟨existsIn, correctDiagonal, ?_⟩
    intro t ht same
    exact Int.ofNat_le.mp (spec.2 t ((mem t).mpr ⟨ht, same⟩))

def uniqueDiagonals : List Int → List Int
  | [] => []
  | k :: ks =>
    let tail := uniqueDiagonals ks
    if k ∈ tail then tail else k :: tail

theorem mem_uniqueDiagonals {k : Int} {diagonals : List Int} :
    k ∈ uniqueDiagonals diagonals ↔ k ∈ diagonals := by
  induction diagonals generalizing k with
  | nil => rfl
  | cons head tail ih =>
    rw [uniqueDiagonals]
    split
    · rename_i seen
      rw [ih] at seen
      rw [ih, List.mem_cons]
      exact ⟨Or.inr, fun h => h.elim (fun eq => eq ▸ seen) id⟩
    · simp [ih]

def compress (candidates : Front) : Front :=
  (uniqueDiagonals (candidates.map (fun t => t.current.diagonal))).filterMap
    (fun k => furthest k candidates)

theorem compress_sound {candidates : Front} {t : Trace} (h : t ∈ compress candidates) :
    t ∈ candidates := by
  obtain ⟨k, _, found⟩ := List.mem_filterMap.mp h
  have spec := furthest_spec k candidates
  rw [found] at spec
  exact spec.1

theorem compress_covers {candidates : Front} {t : Trace} (h : t ∈ candidates) :
    ∃ winner ∈ compress candidates,
      winner.current.diagonal = t.current.diagonal ∧ t.current.query ≤ winner.current.query := by
  have spec := furthest_spec t.current.diagonal candidates
  cases found : furthest t.current.diagonal candidates with
  | none =>
    rw [found] at spec
    exact (spec t h rfl).elim
  | some winner =>
    rw [found] at spec
    refine ⟨winner, List.mem_filterMap.mpr ⟨t.current.diagonal, ?_, found⟩, spec.2.1, spec.2.2 t h rfl⟩
    exact mem_uniqueDiagonals.mpr (List.mem_map.mpr ⟨t, h, rfl⟩)

theorem compress_unique_on_diagonal {candidates : Front} {first second : Trace}
    (a : first ∈ compress candidates) (b : second ∈ compress candidates)
    (same : first.current.diagonal = second.current.diagonal) : first = second := by
  obtain ⟨k, _, hFirst⟩ := List.mem_filterMap.mp a
  obtain ⟨j, _, hSecond⟩ := List.mem_filterMap.mp b
  have firstSpec := furthest_spec k candidates
  have secondSpec := furthest_spec j candidates
  rw [hFirst] at firstSpec
  rw [hSecond] at secondSpec
  have diagonal := firstSpec.2.1.symm.trans (same.trans secondSpec.2.1)
  rw [diagonal] at hFirst
  exact Option.some.inj (hFirst.symm.trans hSecond)

def extend (query reference : Array UInt8) : Nat → Trace → Trace
  | 0, t => t
  | n + 1, t =>
    if t.exact query reference then extend query reference n (t.move .diagonal) else t

theorem extend_preserves_diagonal (query reference : Array UInt8) (fuel : Nat) (trace : Trace) :
    (extend query reference fuel trace).current.diagonal = trace.current.diagonal := by
  induction fuel generalizing trace with
  | zero => rfl
  | succ n ih =>
    unfold extend
    split
    · rw [ih, diagonal_transition]
      simp [AlignStep.queryDelta, AlignStep.refDelta]
    · rfl

theorem extend_advances (query reference : Array UInt8) (fuel : Nat) (trace : Trace) :
    trace.current.query ≤ (extend query reference fuel trace).current.query := by
  induction fuel generalizing trace with
  | zero => rfl
  | succ n ih =>
    unfold extend
    split
    · have next := ih (trace.move .diagonal)
      change trace.current.query + 1 ≤ (extend query reference n (trace.move .diagonal)).current.query at next
      omega
    · rfl

theorem extend_in_bounds {query reference : Array UInt8} (fuel : Nat) (trace : Trace)
    (queryBound : trace.current.query ≤ query.size)
    (refBound : trace.current.reference ≤ reference.size) :
    (extend query reference fuel trace).current.query ≤ query.size ∧
      (extend query reference fuel trace).current.reference ≤ reference.size := by
  induction fuel generalizing trace with
  | zero => exact ⟨queryBound, refBound⟩
  | succ n ih =>
    unfold extend
    split
    · rename_i matched
      obtain ⟨q, r⟩ := exact_extension_in_bounds query reference trace matched
      exact ih _ q r
    · exact ⟨queryBound, refBound⟩

theorem extend_is_closed {query reference : Array UInt8} (fuel : Nat) (trace : Trace)
    (enough : query.size ≤ fuel + trace.current.query) :
    (extend query reference fuel trace).exact query reference = false := by
  induction fuel generalizing trace with
  | zero =>
    apply Bool.eq_false_iff.mpr
    intro matched
    have fits := (exact_extension_in_bounds query reference trace matched).1
    change trace.current.query + 1 ≤ query.size at fits
    omega
  | succ n ih =>
    unfold extend
    split
    · apply ih
      change query.size ≤ n + (trace.current.query + 1)
      omega
    · rename_i stopped
      exact Bool.eq_false_iff.mpr stopped

private theorem extend_not_past_blocked {query reference : Array UInt8} {first far : Trace}
    (fuel : Nat) (same : first.current.diagonal = far.current.diagonal)
    (earlier : first.current.query ≤ far.current.query)
    (blocked : far.exact query reference = false) :
    (extend query reference fuel first).current.query ≤ far.current.query := by
  induction fuel generalizing first with
  | zero => exact earlier
  | succ n ih =>
    unfold extend
    split
    · rename_i matched
      have strict : first.current.query < far.current.query := by
        by_cases q : first.current.query = far.current.query
        · have r : first.current.reference = far.current.reference := by
            unfold Vertex.diagonal at same
            omega
          have no : first.exact query reference = false := by
            simpa [Trace.exact, Trace.canMove, ← q, ← r] using blocked
          simp [matched] at no
        · omega
      have next : (first.move .diagonal).current.diagonal = far.current.diagonal := by
        rw [diagonal_transition, same]
        simp [AlignStep.queryDelta, AlignStep.refDelta]
      exact ih next (by simp only [Trace.move, AlignStep.queryDelta]; omega)
    · exact earlier

/-- Extending exact matches commutes with choosing the furthest offset on a
fixed diagonal, even when the furthest offset already hits either border. -/
theorem extend_monotone {query reference : Array UInt8} {first far : Trace} (fuel : Nat)
    (same : first.current.diagonal = far.current.diagonal)
    (earlier : first.current.query ≤ far.current.query) :
    (extend query reference fuel first).current.query ≤
      (extend query reference fuel far).current.query := by
  induction fuel generalizing first far with
  | zero => exact earlier
  | succ n ih =>
    unfold extend
    by_cases farMatch : far.exact query reference = true
    · by_cases firstMatch : first.exact query reference = true
      · simp only [firstMatch, farMatch, if_true]
        apply ih
        · rw [diagonal_transition, diagonal_transition, same]
        · simpa [Trace.move, AlignStep.queryDelta] using earlier
      · simp [firstMatch, farMatch]
        have moved := extend_advances query reference n (far.move .diagonal)
        change far.current.query + 1 ≤ (extend query reference n (far.move .diagonal)).current.query at moved
        omega
    · have farStop : far.exact query reference = false := Bool.eq_false_iff.mpr farMatch
      have bounded := extend_not_past_blocked (n + 1) same earlier farStop
      simpa [extend, farStop] using bounded

/-- Every legal paid transition from the dominating representative preserves
both diagonal equality and the offset order. -/
theorem move_preserves_offset_order {first far : Trace} (op : AlignStep)
    (same : first.current.diagonal = far.current.diagonal)
    (earlier : first.current.query ≤ far.current.query) :
    (first.move op).current.diagonal = (far.move op).current.diagonal ∧
      (first.move op).current.query ≤ (far.move op).current.query := by
  constructor
  · rw [diagonal_transition, diagonal_transition, same]
  · change first.current.query + op.queryDelta ≤ far.current.query + op.queryDelta
    omega

/-- When a dominating offset reaches the reference end, the lower offset
has at most their diagonal displacement available for diagonal steps.
Any query bases still needed by the farther state therefore fit within the
lower path's remaining insertions. -/
theorem right_border_insertion_count (lower displacement diagonals inserts queryLength : Nat)
    (originalFinish : lower + diagonals + inserts = queryLength)
    (remainingReference : diagonals ≤ displacement) :
    queryLength - (lower + displacement) ≤ inserts := by omega

/-- Once the lower path must open an insertion run, completing from the
right border with a single run costs at most its insertion penalties. -/
theorem right_border_insertion_cost (needed inserts opening extension : Nat)
    (fits : needed ≤ inserts) :
    opening + needed * extension ≤ opening + inserts * extension :=
  Nat.add_le_add_left (Nat.mul_le_mul_right extension fits) opening

/-- The separate gap channels retain their offsets when the match channel
closes a gap at zero cost. -/
structure Layer where
  aligned : Front
  insertion : Front
  deletion : Front
  deriving Repr

def readLayer (history : Array Layer) (score delay : Nat)
    (channel : Layer → Front) : Front :=
  ((readScore (fun s => history[s]?.map channel) score delay).getD none).getD []

/-- Rust's paid candidates test the destination coordinates. The match
channel can open either gap kind, and the separate gap channels extend it. -/
def paid (query reference : Array UInt8) (op : AlignStep) (states : Front) : Front :=
  states.filterMap fun t =>
    if t.canMove query reference op then some (t.move op) else none

def advance (query reference : Array UInt8) (costs : Costs) (history : Array Layer)
    (score : Nat) (adaptiveDrop : Option Nat := none) : Layer :=
  let i := compress
    (paid query reference .insertion (readLayer history score (costs.delay .insOpen) Layer.aligned) ++
      paid query reference .insertion (readLayer history score (costs.delay .insExtend) Layer.insertion))
  let d := compress
    (paid query reference .deletion (readLayer history score (costs.delay .delOpen) Layer.aligned) ++
      paid query reference .deletion (readLayer history score (costs.delay .delExtend) Layer.deletion))
  let mismatches := paid query reference .diagonal (readLayer history score costs.mismatch Layer.aligned)
  let m := (compress (mismatches ++ i ++ d)).map (extend query reference query.size)
  ⟨keep adaptiveDrop m, i, d⟩

theorem aligned_channel_is_closed {query reference : Array UInt8} {costs : Costs}
    {history : Array Layer} {score : Nat} {adaptiveDrop : Option Nat} {trace : Trace}
    (h : trace ∈ (advance query reference costs history score adaptiveDrop).aligned) :
    trace.exact query reference = false := by
  obtain ⟨seed, _, eq⟩ := List.mem_map.mp (keep_sound h)
  rw [← eq]
  exact extend_is_closed _ _ (by omega)

theorem readLayer_window_suffices (costs : Costs) (full retired : Array Layer) (score : Nat)
    (same : ∀ layer, layer + costs.lookback ≥ score → retired[layer]? = full[layer]?)
    (source : Source) (channel : Layer → Front) :
    readLayer retired score (costs.delay source) channel =
      readLayer full score (costs.delay source) channel := by
  unfold readLayer
  rw [history_window_suffices costs _ _ score (fun layer bound => by rw [same layer bound]) source]

theorem compressed_window_suffices (query reference : Array UInt8) (costs : Costs)
    (full retired : Array Layer) (score : Nat) (drop : Option Nat)
    (same : ∀ layer, layer + costs.lookback ≥ score → retired[layer]? = full[layer]?) :
    advance query reference costs retired score drop = advance query reference costs full score drop := by
  unfold advance
  change
    (let i := _
     let d := _
     let x := paid query reference AlignStep.diagonal
        (readLayer retired score (costs.delay Source.mismatch) Layer.aligned)
     Layer.mk (keep drop ((compress (x ++ i ++ d)).map (extend query reference query.size))) i d) =
      (let i := _
       let d := _
       let x := paid query reference AlignStep.diagonal
          (readLayer full score (costs.delay Source.mismatch) Layer.aligned)
       Layer.mk (keep drop ((compress (x ++ i ++ d)).map (extend query reference query.size))) i d)
  simp_rw [readLayer_window_suffices costs full retired score same]

def initial (query reference : Array UInt8) (ep : ReferenceEndpoints)
    (adaptiveDrop : Option Nat := none) : Layer :=
  ⟨keep adaptiveDrop ((zeroSeeds reference ep).map (extend query reference query.size)), [], []⟩

def search (query reference : Array UInt8) (costs : Costs) (ep : ReferenceEndpoints)
    (adaptiveDrop : Option Nat) : Nat → Array Layer → Option Result
  | 0, _ => none
  | fuel + 1, history =>
    let s := history.size
    let next := advance query reference costs history s adaptiveDrop
    match next.aligned.find? (endpoint query reference ep) with
    | some done => some (Result.fromTrace s done)
    | none => search query reference costs ep adaptiveDrop fuel (history.push next)

def align (query reference : Array UInt8) (costs : Costs) (ep : ReferenceEndpoints)
    (budget : Nat) (adaptiveDrop : Option Nat := none) : Option Result :=
  if costs.mismatch == 0 || costs.insExtend == 0 || costs.delExtend == 0 then none else
    let zero := initial query reference ep adaptiveDrop
    match zero.aligned.find? (endpoint query reference ep) with
    | some done => some (Result.fromTrace 0 done)
    | none => search query reference costs ep adaptiveDrop budget #[zero]

def retireLayer (costs : Costs) (score : Nat) (history : Array Layer) : Array Layer :=
  if costs.lookback < score then
    history.setIfInBounds (score - costs.lookback - 1) ⟨[], [], []⟩
  else history

theorem retireLayer_size (costs : Costs) (score : Nat) (history : Array Layer) :
    (retireLayer costs score history).size = history.size := by
  unfold retireLayer
  split <;> simp

theorem retireLayer_preserves_lookups (costs : Costs) (score : Nat) (history : Array Layer)
    (i : Nat) (active : i + costs.lookback ≥ score) :
    (retireLayer costs score history)[i]? = history[i]? := by
  unfold retireLayer
  split
  · apply Array.getElem?_setIfInBounds_ne
    omega
  · rfl

def searchRetiring (query reference : Array UInt8) (costs : Costs) (ep : ReferenceEndpoints)
    (adaptiveDrop : Option Nat) : Nat → Array Layer → Option Nat
  | 0, _ => none
  | fuel + 1, history =>
    let s := history.size
    let next := advance query reference costs history s adaptiveDrop
    if (next.aligned.find? (endpoint query reference ep)).isSome then some s else
      searchRetiring query reference costs ep adaptiveDrop fuel
        (retireLayer costs s (history.push next))

theorem searchRetiring_agrees (query reference : Array UInt8) (costs : Costs)
    (ep : ReferenceEndpoints) (drop : Option Nat) (fuel : Nat) (retired full : Array Layer)
    (size : retired.size = full.size)
    (active : ∀ i, i + costs.lookback ≥ full.size → retired[i]? = full[i]?) :
    searchRetiring query reference costs ep drop fuel retired =
      (search query reference costs ep drop fuel full).map Result.loss := by
  induction fuel generalizing retired full with
  | zero => rfl
  | succ n ih =>
    simp only [searchRetiring, search, size, compressed_window_suffices query reference costs full retired
      full.size drop active]
    let next := advance query reference costs full full.size drop
    cases next.aligned.find? (endpoint query reference ep) with
    | none =>
      simp only [Option.isSome_none, Bool.false_eq_true, if_false]
      apply ih
      · rw [retireLayer_size]
        simp [size]
      · intro i hi
        have level : i + costs.lookback ≥ full.size := by
          simp only [Array.size_push] at hi
          omega
        rw [retireLayer_preserves_lookups costs full.size _ i level,
          Array.getElem?_push, Array.getElem?_push, size]
        simp only [active i level]
    | some trace =>
      simp only [Option.isSome_some, if_true, Option.map_some, Result.fromTrace]

def scoreOnly (query reference : Array UInt8) (costs : Costs) (ep : ReferenceEndpoints)
    (budget : Nat) (adaptiveDrop : Option Nat := none) : Option Nat :=
  if costs.mismatch == 0 || costs.insExtend == 0 || costs.delExtend == 0 then none else
    let zero := initial query reference ep adaptiveDrop
    if (zero.aligned.find? (endpoint query reference ep)).isSome then some 0 else
      searchRetiring query reference costs ep adaptiveDrop budget #[zero]

theorem scoreOnly_agrees (query reference : Array UInt8) (costs : Costs)
    (ep : ReferenceEndpoints) (budget : Nat) (drop : Option Nat) :
    scoreOnly query reference costs ep budget drop =
      (align query reference costs ep budget drop).map Result.loss := by
  unfold scoreOnly align
  split
  · simp
  · let zero := initial query reference ep drop
    dsimp only
    cases zero.aligned.find? (endpoint query reference ep) with
    | none =>
      simp only [Option.isSome_none, Bool.false_eq_true, if_false]
      exact searchRetiring_agrees query reference costs ep drop budget _ _ rfl (fun _ _ => rfl)
    | some trace =>
      simp only [Option.isSome_some, if_true, Option.map_some, Result.fromTrace]

/-- At the right border one representative can lose a legal deletion.
This rules out layer-by-layer equality of reachable coordinate sets. -/
theorem compression_can_discard_border_edge :
    let q : Array UInt8 := #[65, 67]
    let r : Array UInt8 := #[65]
    let ep : ReferenceEndpoints := {}
    let costs : Costs := ⟨5, 6, 2, 1⟩
    (advance q r costs #[initial q r ep] 7).deletion.length = 0 ∧
      (paid q r .deletion (Wavefront.zero q r ep)).length = 1 := by
  decide

namespace Survival

theorem reachable_in_bounds {query reference : Array UInt8} {costs : Costs}
    {ep : ReferenceEndpoints} {loss : Nat} {trace : Trace}
    (h : Reachable query reference costs ep loss trace) :
    trace.current.query ≤ query.size ∧ trace.current.reference ≤ reference.size := by
  induction h with
  | start r lead =>
    have upper := Nat.min_le_right ep.maxLeading (reference.size - 1)
    unfold ReferenceEndpoints.leading at lead
    exact ⟨Nat.zero_le _, by change r ≤ reference.size; omega⟩
  | same loss prior _ matched _ =>
    exact exact_extension_in_bounds query reference prior matched
  | paid loss source prior dest _ step _ =>
    unfold paidStep at step
    split at step
    · rename_i allowed
      have eq := Option.some.inj step
      subst dest
      simp only [paidAllowed, Bool.and_eq_true, Trace.canMove, decide_eq_true_eq] at allowed
      exact allowed.1
    · contradiction

private theorem front_antidiagonal_bound (front : Front) (cap seed : Nat)
    (seedBound : seed ≤ cap) (fits : ∀ t ∈ front, t.current.antidiagonal ≤ cap) :
    front.foldl (fun best (t : Trace) => max best t.current.antidiagonal) seed ≤ cap := by
  induction front generalizing seed with
  | nil => exact seedBound
  | cons t more ih =>
    apply ih
    · exact Nat.max_le.mpr ⟨seedBound, fits t List.mem_cons_self⟩
    · intro other member
      exact fits other (List.mem_cons_of_mem _ member)

theorem prune_keeps_bounded_front (front : Front) (drop : Nat)
    (fits : ∀ t ∈ front, t.current.antidiagonal ≤ drop) :
    prune drop front = front := by
  unfold prune
  apply List.filter_eq_self.mpr
  intro trace member
  have cap := front_antidiagonal_bound front drop 0 (Nat.zero_le _) fits
  simp only [retained, decide_eq_true_eq]
  omega

theorem prune_keeps_reachable_front {query reference : Array UInt8} {costs : Costs}
    {ep : ReferenceEndpoints} {s drop : Nat} {front : Front}
    (wide : query.size + reference.size ≤ drop)
    (valid : ∀ t ∈ front, Reachable query reference costs ep s t) :
    prune drop front = front := by
  apply prune_keeps_bounded_front front drop
  intro t member
  obtain ⟨q, r⟩ := reachable_in_bounds (valid t member)
  unfold Vertex.antidiagonal
  omega

theorem wide_drop_search_eq {query reference : Array UInt8} {costs : Costs}
    {ep : ReferenceEndpoints} {drop : Nat} {history : Array Front} (fuel : Nat)
    (wide : query.size + reference.size ≤ drop)
    (valid : HistorySound query reference costs ep history) :
    Wavefront.search query reference costs ep (some drop) fuel history =
      Wavefront.search query reference costs ep none fuel history := by
  induction fuel generalizing history with
  | zero => rfl
  | succ n ih =>
    let front := Wavefront.step query reference costs history history.size
    have keeps : prune drop front = front :=
      prune_keeps_reachable_front (s := history.size) wide fun _ member => step_sound valid member
    have validNext : HistorySound query reference costs ep (history.push front) := by
      intro score trace member
      rw [Array.getElem?_push] at member
      split at member
      · rename_i same
        subst score
        exact step_sound valid member
      · exact valid score trace member
    simp only [Wavefront.search, keep, Option.elim]
    rw [show prune drop (Wavefront.step query reference costs history history.size) =
      Wavefront.step query reference costs history history.size from keeps, ih validNext]

theorem wide_drop_align_eq {query reference : Array UInt8} {costs : Costs}
    {ep : ReferenceEndpoints} {drop budget : Nat} (wide : query.size + reference.size ≤ drop) :
    Wavefront.align query reference costs ep budget (some drop) =
      Wavefront.align query reference costs ep budget none := by
  let front := Wavefront.zero query reference ep
  have keeps : prune drop front = front :=
    prune_keeps_reachable_front (costs := costs) (s := 0) wide fun _ member => zero_sound member
  have valid : HistorySound query reference costs ep #[front] := by
    intro score trace member
    cases score with
    | zero => exact zero_sound member
    | succ n => simp at member
  simp only [Wavefront.align, keep, Option.elim]
  rw [show prune drop (Wavefront.zero query reference ep) = Wavefront.zero query reference ep from keeps,
    wide_drop_search_eq budget wide valid]

/-- Inspect the actual post-pruning layers at a given distance from the
current history. This evaluator does not stop when an early endpoint exists. -/
def layerAfter (query reference : Array UInt8) (costs : Costs) (drop : Option Nat) :
    Nat → Array (List Trace) → Array (List Trace)
  | 0, history => history
  | n + 1, history =>
    let next := keep drop (Wavefront.step query reference costs history history.size)
    layerAfter query reference costs drop n (history.push next)

theorem layerAfter_size (query reference : Array UInt8) (costs : Costs) (drop : Option Nat)
    (n : Nat) (history : Array (List Trace)) :
    (layerAfter query reference costs drop n history).size = history.size + n := by
  induction n generalizing history with
  | zero => simp [layerAfter]
  | succ n ih => simp [layerAfter, ih]; omega

theorem search_finds_surviving_endpoint {query reference : Array UInt8} {costs : Costs}
    {ep : ReferenceEndpoints} {drop : Option Nat} {history : Array (List Trace)}
    {target : Trace} (distance fuel : Nat) (within : distance < fuel)
    (survives :
      let later := layerAfter query reference costs drop distance history
      target ∈ keep drop (Wavefront.step query reference costs later later.size))
    (finished : endpoint query reference ep target = true) :
    ∃ loss trace, Wavefront.search query reference costs ep drop fuel history = some (loss, trace) ∧
      loss ≤ history.size + distance := by
  induction distance generalizing fuel history with
  | zero =>
    cases fuel with
    | zero => omega
    | succ n =>
      rw [Wavefront.search]
      split
      · rename_i found _
        exact ⟨history.size, found, rfl, by omega⟩
      · rename_i absent
        have rejected := no_endpoint_of_find_none absent ⟨target, survives, rfl⟩
        rw [finished] at rejected
        contradiction
  | succ d ih =>
    cases fuel with
    | zero => omega
    | succ n =>
      rw [Wavefront.search]
      split
      · rename_i found _
        exact ⟨history.size, found, rfl, by omega⟩
      · obtain ⟨loss, trace, found, bound⟩ := ih n (by omega) survives
        exact ⟨loss, trace, found, by simpa [Array.size_push, Nat.add_assoc, Nat.add_comm 1] using bound⟩

def survivesAt (query reference : Array UInt8) (costs : Costs) (ep : ReferenceEndpoints)
    (drop : Option Nat) (loss : Nat) : Prop :=
  let zero := keep drop (Wavefront.zero query reference ep)
  let front := match loss with
    | 0 => zero
    | n + 1 =>
      let history := layerAfter query reference costs drop n #[zero]
      keep drop (Wavefront.step query reference costs history history.size)
  ∃ route ∈ front, endpoint query reference ep route = true

theorem align_finds_surviving_endpoint {query reference : Array UInt8} {costs : Costs}
    {ep : ReferenceEndpoints} {drop : Option Nat} {loss budget : Nat}
    (positive : costs.positive) (within : loss ≤ budget)
    (survives : survivesAt query reference costs ep drop loss) :
    ∃ result, Wavefront.align query reference costs ep budget drop = some result ∧ result.loss ≤ loss := by
  obtain ⟨m, i, d⟩ := positive
  let initial := keep drop (Wavefront.zero query reference ep)
  have guard : (costs.mismatch == 0 || costs.insExtend == 0 || costs.delExtend == 0) = false := by
    simp [Nat.ne_of_gt m, Nat.ne_of_gt i, Nat.ne_of_gt d]
  simp only [Wavefront.align, guard, Bool.false_eq_true, if_false]
  change ∃ result, (match initial.find? (endpoint query reference ep) with
    | some done => some (Result.fromTrace 0 done)
    | none => (Wavefront.search query reference costs ep drop budget #[initial]).map
        (fun (layer, trace) => Result.fromTrace layer trace)) = some result ∧ result.loss ≤ loss
  cases first : initial.find? (endpoint query reference ep) with
  | some trace => exact ⟨Result.fromTrace 0 trace, rfl, Nat.zero_le _⟩
  | none =>
    cases loss with
    | zero =>
      obtain ⟨trace, member, endAccepted⟩ := survives
      have rejected := no_endpoint_of_find_none first ⟨trace, member, rfl⟩
      rw [endAccepted] at rejected
      contradiction
    | succ n =>
      obtain ⟨trace, member, endAccepted⟩ := survives
      obtain ⟨layer, route, found, bound⟩ :=
        search_finds_surviving_endpoint (history := #[initial]) n budget (by omega) member endAccepted
      refine ⟨Result.fromTrace layer route, by simp [found], ?_⟩
      change layer ≤ n + 1
      change layer ≤ 1 + n at bound
      omega

theorem adaptive_affine_optimal_of_surviving_endpoint {query reference : Array UInt8}
    {cfg : AffineConfig} {ep : ReferenceEndpoints} {drop budget optimumLoss : Nat}
    {optimal : AffineResult} (valid : cfg.admissible)
    (foundDP : affineAlign query reference cfg ep = some optimal)
    (atOptimum : (optimumLoss : Int) = cfg.matchReward * query.size - optimal.score)
    (within : optimumLoss ≤ budget)
    (survives : survivesAt query reference (affineCosts cfg) ep (some drop) optimumLoss) :
    ∃ result, Wavefront.align query reference (affineCosts cfg) ep budget (some drop) = some result ∧
      cfg.matchReward * query.size - result.loss = optimal.score := by
  obtain ⟨result, found, atMost⟩ :=
    align_finds_surviving_endpoint (affineCosts_positive valid) within survives
  have upper := wavefront_score_le_affine_dp valid foundDP found
  exact ⟨result, found, by omega⟩

end Survival

end WavefrontCompressed
end KiraAligner
