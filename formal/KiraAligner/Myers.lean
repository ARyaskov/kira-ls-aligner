import KiraAligner.Bitpacked
import Std.Tactic

namespace KiraAligner.Myers

variable {width : Nat}

/-- Ambiguous symbols match no pattern character in the bounded Myers interface. -/
def canonicalEqual (a b : UInt8) : Bool :=
  match Bitpacked.encode a, Bitpacked.encode b with
  | some x, some y => x == y
  | _, _ => false

def cell (above left diagonal : Nat) (equal : Bool) : Nat :=
  min (above + 1) (min (left + 1) (diagonal + if equal then 0 else 1))

/-- Fill one DP column from the top, retaining the old north-west value. -/
def fillColumn (equal : UInt8 → Bool) :
    List UInt8 → List Nat → Nat → Nat → List Nat
  | q :: qs, left :: ls, above, diagonal =>
    let next := cell above left diagonal (equal q)
    next :: fillColumn equal qs ls next left
  | _, _, _, _ => []

def column (equal : UInt8 → Bool) (pattern : List UInt8) (old : List Nat)
    (top : Nat) : List Nat :=
  top :: fillColumn equal pattern (old.drop 1) top (old.headD 0)

def initialColumn (pattern : List UInt8) : List Nat := List.range (pattern.length + 1)

theorem fillColumn_length (equal : UInt8 → Bool) (pattern : List UInt8)
    (old : List Nat) (above diagonal : Nat) (hl : pattern.length = old.length) :
    (fillColumn equal pattern old above diagonal).length = pattern.length := by
  induction pattern generalizing old above diagonal with
  | nil => simp [fillColumn]
  | cons q qs ih =>
    cases old with
    | nil => simp at hl
    | cons x xs =>
      simp only [List.length_cons, Nat.add_right_cancel_iff] at hl
      simp [fillColumn, ih _ _ _ hl]

theorem fillColumn_recurrence (equal : UInt8 → Bool) (pattern : List UInt8)
    (old : List Nat) (above diagonal : Nat) (i : Nat)
    (hq : i < pattern.length) (ho : i < old.length) :
    let previous := diagonal :: old
    let current := above :: fillColumn equal pattern old above diagonal
    current.getD (i + 1) 0 =
      cell (current.getD i 0) (previous.getD (i + 1) 0) (previous.getD i 0)
        (equal (pattern.getD i 0)) := by
  induction pattern generalizing old above diagonal i with
  | nil => simp at hq
  | cons q qs ih =>
    cases old with
    | nil => simp at ho
    | cons x xs =>
      cases i with
      | zero => simp [fillColumn]
      | succ i =>
        let next := cell above x diagonal (equal q)
        have hq' : i < qs.length := by simp only [List.length_cons] at hq; omega
        have ho' : i < xs.length := by simp only [List.length_cons] at ho; omega
        simpa only [fillColumn, List.getD_cons_succ, List.getD_cons_zero] using
          ih xs next x i hq' ho'

/-- Full-length Levenshtein distance with byte equality and penalized leading text. -/
def editDistance (pattern text : List UInt8) : Nat :=
  let last := text.foldl (fun old b =>
    column (· == b) pattern old (old.headD 0 + 1)) (initialColumn pattern)
  last.getLastD 0

structure BestEnd where
  distance : Nat
  endpoint : Nat
  deriving Repr, DecidableEq

def chooseEnd (best current : BestEnd) : BestEnd :=
  if current.distance ≤ best.distance then current else best

theorem chooseEnd_min (best current : BestEnd) :
    (chooseEnd best current).distance = min best.distance current.distance := by
  unfold chooseEnd
  split
  · rw [Nat.min_eq_right (by assumption)]
  · rw [Nat.min_eq_left (by omega)]

theorem chooseEnd_latest_on_tie (best current : BestEnd)
    (h : current.distance = best.distance) : chooseEnd best current = current := by
  simp [chooseEnd, h]

private structure ScalarState where
  cells : List Nat
  best : BestEnd
  position : Nat

private def initialScalar (pattern : List UInt8) : ScalarState :=
  ⟨initialColumn pattern, ⟨pattern.length, 0⟩, 0⟩

private def scalarAdvance (pattern : List UInt8) (state : ScalarState) (b : UInt8) :
    ScalarState :=
  let next := column (canonicalEqual b) pattern state.cells 0
  let endPos := state.position + 1
  ⟨next, chooseEnd state.best ⟨next.getD pattern.length 0, endPos⟩, endPos⟩

/-- Free leading and trailing text, full pattern consumption, and the latest minimum. -/
def bestSubstring (pattern text : List UInt8) : BestEnd :=
  if pattern.isEmpty then ⟨0, 0⟩
  else (text.foldl (scalarAdvance pattern) (initialScalar pattern)).best

def boundedEditDistance (pattern text : List UInt8) (maxEdits : Nat) : Option (Nat × Nat) :=
  let best := bestSubstring pattern text
  if best.distance ≤ maxEdits then some (best.distance, best.endpoint) else none

theorem boundedEditDistance_rejects_iff (pattern text : List UInt8) (maxEdits : Nat) :
    boundedEditDistance pattern text maxEdits = none ↔
      maxEdits < (bestSubstring pattern text).distance := by
  dsimp only [boundedEditDistance]
  split <;> simp [*] <;> omega

theorem column_cell_decrease_le_one (above left diagonal : Nat) (equal : Bool)
    (hd : left ≤ diagonal + 1) (ha : diagonal ≤ above + 1) :
    left ≤ cell above left diagonal equal + 1 := by
  cases equal <;> simp [cell, Nat.min_def] <;> split <;> split <;> omega

/-- Early rejection from a lower bound on the decrease per remaining column. -/
theorem early_rejection_sound (distance : Nat → Nat) (position remaining best budget : Nat)
    (hstep : ∀ j, distance j ≤ distance (j + 1) + 1)
    (hbest : ∀ j ≤ position, best ≤ distance j) (hb : budget < best)
    (hc : budget < distance position - remaining) :
    ∀ j ≤ position + remaining, budget < distance j := by
  have progress (k : Nat) : distance position ≤ distance (position + k) + k := by
    induction k with
    | zero => simp
    | succ k ih =>
      have hs := hstep (position + k)
      rw [Nat.add_assoc] at hs
      omega
  intro j hj
  by_cases h : j ≤ position
  · have hj' := hbest j h
    omega
  · have hindex : position + (j - position) = j := by omega
    have hp := progress (j - position)
    rw [hindex] at hp
    omega

def equalityAt (pattern : List UInt8) (base : UInt8) (bit : Nat) : Bool :=
  (pattern[bit]?).any (canonicalEqual base)

theorem equalityAt_some {pattern : List UInt8} {base q : UInt8} {i : Nat}
    (h : pattern[i]? = some q) : equalityAt pattern base i = canonicalEqual base q := by
  simp [equalityAt, h]

def equalityMask (offset : Nat) (pattern : List UInt8) (base : UInt8) :
    (w : Nat) → BitVec w
  | 0 => 0
  | w + 1 => BitVec.cons (equalityAt pattern base (offset + w)) (equalityMask offset pattern base w)

theorem equalityMask_bit (pattern : List UInt8) (base : UInt8) (offset w i : Nat)
    (hi : i < w) :
    (equalityMask offset pattern base w).getLsbD i = equalityAt pattern base (offset + i) := by
  induction w with
  | zero => omega
  | succ w ih =>
    rw [equalityMask, BitVec.getLsbD_cons]
    by_cases hiw : i = w
    · subst i
      simp
    · simp [hiw, ih (by omega)]

structure Vertical (width : Nat) where
  positive : BitVec width
  negative : BitVec width

structure BitStep (width : Nat) where
  next : Vertical width
  horizontalPositive : BitVec width
  horizontalNegative : BitVec width

private def zeroOrDiagonal (v : Vertical width) (eq : BitVec width) : BitVec width :=
  ((((eq &&& v.positive) + v.positive) ^^^ v.positive) ||| (eq ||| v.negative))

/-- One Myers column using width-parametric addition and a free top boundary. -/
def bitStep (previous : Vertical width) (eq : BitVec width) : BitStep width :=
  let vp := previous.positive
  let vn := previous.negative
  let d0 := zeroOrDiagonal previous eq
  let hp := vn ||| ~~~(d0 ||| vp)
  let hn := d0 &&& vp
  let hpShift := hp <<< 1
  let hnShift := hn <<< 1
  ⟨⟨hnShift ||| ~~~(d0 ||| hpShift), d0 &&& hpShift⟩, hp, hn⟩

def scoreAfter (step : BitStep width) (old : Int) : Int :=
  old + (if step.horizontalPositive.getLsbD (width - 1) then 1 else 0) -
    (if step.horizontalNegative.getLsbD (width - 1) then 1 else 0)

theorem scoreAfter_decrease_le_one (step : BitStep width) (old : Int) :
    old ≤ scoreAfter step old + 1 := by
  unfold scoreAfter
  split <;> split <;> omega

private def up (x : Int) : Bool := decide (x = 1)
private def down (x : Int) : Bool := decide (x = -1)

private def d0At (eq vp vn carry : Bool) : Bool :=
  (((eq && vp) ^^ (vp ^^ carry)) ^^ vp) || (eq || vn)

/-- The scalar DP stencil expressed relative to the old north-west cell. -/
def relativeCell (v h : Int) (eq : Bool) : Int :=
  min (h + 1) (min (v + 1) (if eq then 0 else 1))

private theorem localStencil (v h : Int) (eq : Bool)
    (hv : -1 ≤ v ∧ v ≤ 1) (hh : -1 ≤ h ∧ h ≤ 1) :
    let d := d0At eq (up v) (down v) (down h)
    let t := relativeCell v h eq
    ((down v || !(d || up v)) = up (t - v)) ∧
    ((d && up v) = down (t - v)) ∧
    (Bool.atLeastTwo (eq && up v) (up v) (down h) = down (t - v)) ∧
    ((down h || !(d || up h)) = up (t - h)) ∧
    ((d && up h) = down (t - h)) ∧
    (-1 ≤ t - v ∧ t - v ≤ 1) ∧ (-1 ≤ t - h ∧ t - h ≤ 1) := by
  have hv' : v = -1 ∨ v = 0 ∨ v = 1 := by omega
  have hh' : h = -1 ∨ h = 0 ∨ h = 1 := by omega
  rcases hv' with rfl | rfl | rfl <;> rcases hh' with rfl | rfl | rfl <;>
    cases eq <;> decide

/-- Bit flags represent vertical differences of a scalar column. -/
def Encodes (bits : Vertical width) (cost : Nat → Int) : Prop :=
  ∀ i < width,
    let v := cost (i + 1) - cost i
    bits.positive.getLsbD i = up v ∧ bits.negative.getLsbD i = down v

/-- One arbitrary-width bit-vector update agrees with the integer edit-distance
    recurrence, including the carry identity used by inter-block propagation. -/
theorem bitStep_matches_column (bits : Vertical width) (eq : BitVec width)
    (previous current : Nat → Int)
    (encodes : Encodes bits previous)
    (unit : ∀ i < width, -1 ≤ previous (i + 1) - previous i ∧
      previous (i + 1) - previous i ≤ 1)
    (top : current 0 = previous 0)
    (scalar : ∀ i < width, current (i + 1) = previous i +
      relativeCell (previous (i + 1) - previous i) (current i - previous i) (eq.getLsbD i)) :
    let step := bitStep bits eq
    Encodes step.next current ∧
      (∀ i < width, let h := current (i + 1) - previous (i + 1)
        step.horizontalPositive.getLsbD i = up h ∧ step.horizontalNegative.getLsbD i = down h ∧
        -1 ≤ h ∧ h ≤ 1) ∧
      (∀ i < width, -1 ≤ current (i + 1) - current i ∧ current (i + 1) - current i ≤ 1) := by
  let step := bitStep bits eq
  let carry (i : Nat) := BitVec.carry i (eq &&& bits.positive) bits.positive false
  let h (i : Nat) := current i - previous i
  let v (i : Nat) := previous (i + 1) - previous i
  let conclusions (i : Nat) : Prop :=
    carry (i + 1) = down (h (i + 1)) ∧
    step.horizontalPositive.getLsbD i = up (h (i + 1)) ∧
    step.horizontalNegative.getLsbD i = down (h (i + 1)) ∧
    (-1 ≤ h (i + 1) ∧ h (i + 1) ≤ 1) ∧
    step.next.positive.getLsbD i = up (current (i + 1) - current i) ∧
    step.next.negative.getLsbD i = down (current (i + 1) - current i) ∧
    (-1 ≤ current (i + 1) - current i ∧ current (i + 1) - current i ≤ 1)
  have advance (i : Nat) (hi : i < width) (hc : carry i = down (h i))
      (hu : -1 ≤ h i ∧ h i ≤ 1)
      (hs : (step.horizontalPositive <<< 1).getLsbD i = up (h i))
      (hs' : (step.horizontalNegative <<< 1).getLsbD i = down (h i)) :
      conclusions i := by
    obtain ⟨vp, vn⟩ := encodes i hi
    obtain ⟨hp, hn, hc', hvp, hvn, hh, hv⟩ :=
      localStencil (v i) (h i) (eq.getLsbD i) (unit i hi) hu
    let t := relativeCell (v i) (h i) (eq.getLsbD i)
    have cellValue : current (i + 1) = previous i + t := scalar i hi
    have hdiff : h (i + 1) = t - v i := by dsimp only [h, v]; omega
    have vdiff : current (i + 1) - current i = t - h i := by dsimp only [h]; omega
    have hadd : ((eq &&& bits.positive) + bits.positive).getLsbD i =
        ((eq.getLsbD i && up (v i)) ^^ (up (v i) ^^ down (h i))) := by
      change BitVec.carry i _ _ false = _ at hc
      rw [BitVec.getLsbD_add hi, BitVec.getLsbD_and, hc, vp]
    have hd0 : (zeroOrDiagonal bits eq).getLsbD i = d0At (eq.getLsbD i) (up (v i)) (down (v i)) (down (h i)) := by
      simp only [zeroOrDiagonal, BitVec.getLsbD_or, BitVec.getLsbD_xor, hadd, vp, vn, d0At]
      rfl
    refine ⟨?_, ?_, ?_, hdiff ▸ hh, ?_, ?_, vdiff ▸ hv⟩
    · change BitVec.carry i _ _ false = _ at hc
      change BitVec.carry (i + 1) _ _ false = _
      rw [BitVec.carry_succ, BitVec.getLsbD_and, vp, hc, hdiff]
      exact hc'
    · dsimp only [step, bitStep]
      rw [BitVec.getLsbD_or, BitVec.getLsbD_not, BitVec.getLsbD_or, hd0, vp, vn, hdiff]
      simpa only [hi, decide_true, Bool.true_and] using hp
    · dsimp only [step, bitStep]
      rw [BitVec.getLsbD_and, hd0, vp, hdiff]
      exact hn
    · dsimp only [step, bitStep] at hs hs' ⊢
      rw [BitVec.getLsbD_or, hs', BitVec.getLsbD_not, BitVec.getLsbD_or, hs, hd0, vdiff]
      simpa only [hi, decide_true, Bool.true_and] using hvp
    · dsimp only [step, bitStep] at hs ⊢
      rw [BitVec.getLsbD_and, hs, hd0, vdiff]
      exact hvn
  have row (i : Nat) (hi : i < width) : conclusions i := by
    induction i with
    | zero =>
      apply advance 0 hi
      · simp [carry, h, top, down]
      · simp [h, top]
      · simp [h, top, up]
      · simp [h, top, down]
    | succ i ih =>
      obtain ⟨hc, hprev, hnrev, hu, _, _, _⟩ := ih (by omega)
      apply advance (i + 1) hi hc hu
      · simpa only [BitVec.getLsbD_shiftLeft, hi, decide_true, Bool.true_and,
          show ¬ i + 1 < 1 by omega, decide_false, Bool.not_false, Nat.add_sub_cancel] using hprev
      · simpa only [BitVec.getLsbD_shiftLeft, hi, decide_true, Bool.true_and,
          show ¬ i + 1 < 1 by omega, decide_false, Bool.not_false, Nat.add_sub_cancel] using hnrev
  exact ⟨fun i hi => ⟨(row i hi).2.2.2.2.1, (row i hi).2.2.2.2.2.1⟩,
    fun i hi => ⟨(row i hi).2.1, (row i hi).2.2.1, (row i hi).2.2.2.1⟩,
    fun i hi => (row i hi).2.2.2.2.2.2⟩

/-- Finite DP columns use the free leading-text boundary at row zero. -/
def scalarColumn (previous : Nat → Int) (eq : BitVec width) : Nat → Int
  | 0 => previous 0
  | i + 1 =>
    previous i + relativeCell (previous (i + 1) - previous i)
      (scalarColumn previous eq i - previous i) (eq.getLsbD i)

theorem column_as_scalar (pattern : List UInt8) (old : List Nat) (base : UInt8)
    (hshape : old.length = pattern.length + 1) (htop : old.getD 0 0 = 0)
    (i : Nat) (hi : i ≤ pattern.length) :
    ((column (canonicalEqual base) pattern old 0).getD i 0 : Int) =
      scalarColumn (fun j => (old.getD j 0 : Int)) (equalityMask 0 pattern base pattern.length) i := by
  cases old with
  | nil => simp at hshape
  | cons a as =>
    have htail : as.length = pattern.length := by simpa using hshape
    induction i with
    | zero =>
      change a = 0 at htop
      simp [column, scalarColumn, htop]
    | succ i ih =>
      have hb : i < pattern.length := by omega
      have hold : i < as.length := by omega
      have step := fillColumn_recurrence (canonicalEqual base) pattern as 0 a i hb hold
      have step' :
          (column (canonicalEqual base) pattern (a :: as) 0).getD (i + 1) 0 =
            cell ((column (canonicalEqual base) pattern (a :: as) 0).getD i 0)
              ((a :: as).getD (i + 1) 0) ((a :: as).getD i 0)
              (canonicalEqual base (pattern.getD i 0)) := step
      have eqBit :
          (equalityMask 0 pattern base pattern.length).getLsbD i =
            canonicalEqual base (pattern.getD i 0) := by
        simp [equalityMask_bit pattern base 0 _ i hb, equalityAt, List.getD, List.getElem?_eq_getElem hb]
      rw [step', scalarColumn, eqBit, cell]
      simp only [Lean.Omega.Int.ofNat_min, Int.natCast_add]
      rw [ih (by omega)]
      unfold relativeCell
      cases canonicalEqual base (pattern.getD i 0) <;> simp <;> omega

theorem bitStep_score_matches_column (bits : Vertical width) (eq : BitVec width)
    (previous : Nat → Int) (nonempty : 0 < width)
    (encodes : Encodes bits previous)
    (unit : ∀ i < width, -1 ≤ previous (i + 1) - previous i ∧
      previous (i + 1) - previous i ≤ 1) :
    let current := scalarColumn previous eq
    let step := bitStep bits eq
    Encodes step.next current ∧
      (∀ i < width, -1 ≤ current (i + 1) - current i ∧ current (i + 1) - current i ≤ 1) ∧
      scoreAfter step (previous width) = current width := by
  dsimp only
  obtain ⟨next, h, diffs⟩ := bitStep_matches_column bits eq previous
    (scalarColumn previous eq) encodes unit rfl (fun _ _ => rfl)
  refine ⟨next, diffs, ?_⟩
  have hi : width - 1 < width := by omega
  have hw : width - 1 + 1 = width := by omega
  obtain ⟨hp, hn, hmin, hmax⟩ := h (width - 1) hi
  rw [hw] at hp hn hmin hmax
  unfold scoreAfter
  rw [hp, hn]
  unfold up down
  by_cases hone : scalarColumn previous eq width - previous width = 1 <;>
    by_cases hneg : scalarColumn previous eq width - previous width = -1 <;>
    simp [hone, hneg] <;> omega

theorem initialVertical_encodes (w : Nat) :
    Encodes (⟨BitVec.allOnes w, 0⟩ : Vertical w) (fun i => (i : Int)) := by
  intro i hi
  have he : ((i : Int) + 1) - i = 1 := by omega
  simp [up, down, hi, he]

private structure PackedState (w : Nat) where
  bits : Vertical w
  score : Int
  best : BestEnd
  position : Nat

private def initialPacked (w : Nat) : PackedState w :=
  ⟨⟨BitVec.allOnes w, 0⟩, w, ⟨w, 0⟩, 0⟩

private def packedAdvance (pattern : List UInt8) (state : PackedState pattern.length)
    (base : UInt8) : PackedState pattern.length :=
  let next := bitStep state.bits (equalityMask 0 pattern base pattern.length)
  let score := scoreAfter next state.score
  let pos := state.position + 1
  ⟨next.next, score, chooseEnd state.best ⟨score.toNat, pos⟩, pos⟩

/-- Executable wide-word Myers model used independently of the 64-bit Rust buffers. -/
def bitBestSubstring (pattern text : List UInt8) : BestEnd :=
  if pattern.isEmpty then ⟨0, 0⟩
  else (text.foldl (packedAdvance pattern) (initialPacked pattern.length)).best

private def agrees (w : Nat) (d : ScalarState) (p : PackedState w) : Prop :=
  let costs (i : Nat) : Int := d.cells.getD i 0
  d.cells.length = w + 1 ∧ costs 0 = 0 ∧ Encodes p.bits costs ∧
  (∀ i < w, -1 ≤ costs (i + 1) - costs i ∧ costs (i + 1) - costs i ≤ 1) ∧
  p.score = costs w ∧ p.best = d.best ∧ p.position = d.position

private theorem initial_agrees (pattern : List UInt8) :
    agrees pattern.length (initialScalar pattern) (initialPacked pattern.length) := by
  let w := pattern.length
  have cells (i : Nat) (hi : i ≤ w) :
      ((initialColumn pattern).getD i 0 : Int) = (i : Int) := by
    unfold initialColumn List.getD
    rw [List.getElem?_range (by omega : i < pattern.length + 1)]
    rfl
  refine ⟨by simp [initialScalar, initialColumn], cells 0 (by omega), ?_, ?_, ?_, rfl, rfl⟩
  · intro i hi
    dsimp only [initialScalar]
    rw [cells i (by omega), cells (i + 1) (by omega)]
    exact initialVertical_encodes w i hi
  · intro i hi
    dsimp only [initialScalar]
    rw [cells i (by omega), cells (i + 1) (by omega)]
    omega
  · exact (cells w (by omega)).symm

private theorem advance_agrees (pattern : List UInt8) (d : ScalarState)
    (p : PackedState pattern.length) (b : UInt8) (hw : 0 < pattern.length)
    (h : agrees pattern.length d p) :
    agrees pattern.length (scalarAdvance pattern d b) (packedAdvance pattern p b) := by
  let w := pattern.length
  let eq := equalityMask 0 pattern b w
  let next := scalarAdvance pattern d b
  let old (i : Nat) : Int := d.cells.getD i 0
  obtain ⟨shape, top, enc, unit, score, best, pos⟩ := h
  have htop : d.cells.getD 0 0 = 0 := Int.ofNat_eq_zero.mp top
  have correspondence (i : Nat) (hi : i ≤ w) :
      ((next.cells.getD i 0 : Nat) : Int) = scalarColumn old eq i :=
    column_as_scalar pattern d.cells b shape htop i hi
  obtain ⟨nEnc, nUnit, nScore⟩ := bitStep_score_matches_column p.bits eq old hw enc unit
  have replay : scoreAfter (bitStep p.bits eq) p.score = (next.cells.getD w 0 : Int) := by
    rw [score, correspondence w (by omega)]
    exact nScore
  have nshape : next.cells.length = w + 1 := by
    have hlen : pattern.length = (d.cells.drop 1).length := by simp [shape]
    simp only [next, scalarAdvance, column, List.length_cons, fillColumn_length _ _ _ _ _ hlen]
    rfl
  refine ⟨nshape, rfl, ?_, ?_, replay, ?_, ?_⟩
  · intro i hi
    dsimp only [packedAdvance]
    rw [correspondence i (by omega), correspondence (i + 1) (by omega)]
    exact nEnc i hi
  · intro i hi
    dsimp only
    rw [correspondence i (by omega), correspondence (i + 1) (by omega)]
    exact nUnit i hi
  · dsimp only [packedAdvance]
    change chooseEnd p.best ⟨(scoreAfter (bitStep p.bits eq) p.score).toNat, p.position + 1⟩ = _
    rw [replay, best, pos, Int.toNat_natCast]
    rfl
  · exact congrArg (· + 1) pos

theorem bitBestSubstring_eq_scalar (pattern text : List UInt8) :
    bitBestSubstring pattern text = bestSubstring pattern text := by
  have loop (xs : List UInt8) (hw : 0 < pattern.length) (d : ScalarState)
      (p : PackedState pattern.length) (h : agrees pattern.length d p) :
      agrees pattern.length (xs.foldl (scalarAdvance pattern) d)
        (xs.foldl (packedAdvance pattern) p) := by
    induction xs generalizing d p with
    | nil => exact h
    | cons b xs ih => exact ih _ _ (advance_agrees pattern d p b hw h)
  cases pattern with
  | nil => rfl
  | cons b bs =>
    let q := b :: bs
    have hw : 0 < q.length := by simp [q]
    have h := loop text hw (initialScalar q) (initialPacked q.length) (initial_agrees q)
    exact h.2.2.2.2.2.1

def wordRadix : Nat := 18446744073709551616

/-- A low word and carry, independent of the host type used to hold the sum. -/
def addWord (a b carry : Nat) : Nat × Nat :=
  ((a + b + carry) % wordRadix, (a + b + carry) / wordRadix)

theorem addWord_recompose (a b carry : Nat) :
    (addWord a b carry).1 + wordRadix * (addWord a b carry).2 = a + b + carry := by
  exact Nat.mod_add_div _ _

theorem addWord_bounds (a b carry : Nat) (ha : a < wordRadix) (hb : b < wordRadix)
    (hc : carry ≤ 1) : (addWord a b carry).1 < wordRadix ∧ (addWord a b carry).2 ≤ 1 := by
  unfold addWord wordRadix at *
  constructor <;> omega

/-- Carry from two wrapping additions, as in the fixed buffer implementation. -/
def addWordSplit (a b carry : Nat) : Nat × Nat :=
  let first := addWord a b 0
  let second := addWord first.1 carry 0
  (second.1, if 0 < first.2 ∨ 0 < second.2 then 1 else 0)

theorem addWordSplit_eq (a b carry : Nat) (ha : a < wordRadix) (hb : b < wordRadix)
    (hc : carry ≤ 1) : addWordSplit a b carry = addWord a b carry := by
  unfold addWordSplit addWord wordRadix at *
  simp only [Nat.add_zero]
  apply Prod.ext
  · change ((a + b) % 18446744073709551616 + carry) % 18446744073709551616 =
        (a + b + carry) % 18446744073709551616
    omega
  · change (if 0 < (a + b) / 18446744073709551616 ∨
        0 < ((a + b) % 18446744073709551616 + carry) / 18446744073709551616
      then 1 else 0) = (a + b + carry) / 18446744073709551616
    split <;> omega

def wordsValue : List Nat → Nat
  | [] => 0
  | x :: xs => x + wordRadix * wordsValue xs

/-- Least-significant words first. The last carry is returned separately. -/
def addWordsWith (add : Nat → Nat → Nat → Nat × Nat) :
    List Nat → List Nat → Nat → List Nat × Nat
  | a :: as, b :: bs, carry =>
    let (word, carry) := add a b carry
    let (rest, finalCarry) := addWordsWith add as bs carry
    (word :: rest, finalCarry)
  | _, _, carry => ([], carry)

theorem addWords_recompose (as bs : List Nat) (carry : Nat) (hs : as.length = bs.length) :
    let result := addWordsWith addWord as bs carry
    wordsValue result.1 + wordRadix ^ as.length * result.2 =
      wordsValue as + wordsValue bs + carry := by
  induction as generalizing bs carry with
  | nil =>
    cases bs with
    | nil => simp [addWordsWith, wordsValue]
    | cons b bs => simp at hs
  | cons a as ih =>
    cases bs with
    | nil => simp at hs
    | cons b bs =>
      let word := addWord a b carry
      let rest := addWordsWith addWord as bs word.2
      have hlen : as.length = bs.length := by simpa using hs
      have tail := ih bs word.2 hlen
      have head := addWord_recompose a b carry
      change word.1 + wordRadix * wordsValue rest.1 + wordRadix ^ (as.length + 1) * rest.2 =
        a + wordRadix * wordsValue as + (b + wordRadix * wordsValue bs) + carry
      rw [Nat.pow_succ', Nat.mul_assoc, Nat.add_assoc, ← Nat.mul_add]
      change wordsValue rest.1 + wordRadix ^ as.length * rest.2 =
        wordsValue as + wordsValue bs + word.2 at tail
      rw [tail]
      simp only [Nat.mul_add]
      change word.1 + wordRadix * word.2 = a + b + carry at head
      omega

theorem addWordsSplit_eq (as bs : List Nat) (carry : Nat) (hc : carry ≤ 1)
    (ha : ∀ a ∈ as, a < wordRadix) (hb : ∀ b ∈ bs, b < wordRadix) :
    addWordsWith addWordSplit as bs carry = addWordsWith addWord as bs carry := by
  induction as generalizing bs carry with
  | nil => simp [addWordsWith]
  | cons a as ih =>
    cases bs with
    | nil => simp [addWordsWith]
    | cons b bs =>
      have h1 := ha a (by simp)
      have h2 := hb b (by simp)
      dsimp only [addWordsWith]
      rw [addWordSplit_eq a b carry h1 h2 hc]
      rw [ih bs (addWord a b carry).2 (addWord_bounds a b carry h1 h2 hc).2
        (fun x hx => ha x (List.mem_cons_of_mem _ hx))
        (fun x hx => hb x (List.mem_cons_of_mem _ hx))]

private def carryWord (b : Bool) : BitVec 64 := (BitVec.ofBool b).zeroExtend 64

theorem addWord_matches_bits (a b : BitVec 64) (carry : Bool) :
    addWord a.toNat b.toNat carry.toNat =
      ((a + b + carryWord carry).toNat, (BitVec.carry 64 a b carry).toNat) := by
  have ha : a.toNat < wordRadix := a.isLt
  have hb : b.toNat < wordRadix := b.isLt
  apply Prod.ext
  · have hcarry : (carryWord carry).toNat = carry.toNat := by cases carry <;> rfl
    simp only [addWord, BitVec.toNat_add, hcarry]
    change (a.toNat + b.toNat + carry.toNat) % 18446744073709551616 =
      ((a.toNat + b.toNat) % 18446744073709551616 + carry.toNat) % 18446744073709551616
    omega
  · simp only [addWord, BitVec.carry_width]
    change (a.toNat + b.toNat + carry.toNat) / 18446744073709551616 =
      (decide (a.toNat + b.toNat + carry.toNat ≥ 18446744073709551616)).toNat
    unfold wordRadix at ha hb
    cases carry
    · by_cases h : 18446744073709551616 ≤ a.toNat + b.toNat <;> simp [h] <;> omega
    · by_cases h : 18446744073709551615 ≤ a.toNat + b.toNat <;> simp [h] <;> omega

def shiftWord (word : BitVec 64) (incoming : Bool) : BitVec 64 :=
  (word <<< 1) ||| carryWord incoming

theorem shiftWord_bit (word : BitVec 64) (incoming : Bool) (i : Nat) (hi : i < 64) :
    (shiftWord word incoming).getLsbD i =
      if i = 0 then incoming else word.getLsbD (i - 1) := by
  cases i with
  | zero => simp [shiftWord, carryWord, BitVec.zeroExtend]
  | succ i =>
    simp [shiftWord, carryWord, BitVec.zeroExtend, hi]
    exact (BitVec.getLsbD_eq_getElem (by omega)).symm

theorem shiftWord_outgoing (word : BitVec 64) :
    (word >>> 63).getLsbD 0 = word.getLsbD 63 := by
  simp

def clipWord (active : Nat) (word : BitVec 64) : BitVec 64 :=
  (word.truncate active).zeroExtend 64

theorem clipWord_bit (active : Nat) (word : BitVec 64) (i : Nat) (hi : i < 64) :
    (clipWord active word).getLsbD i = (decide (i < active) && word.getLsbD i) := by
  simp only [clipWord, BitVec.truncate, BitVec.zeroExtend, BitVec.getLsbD_setWidth,
    hi, decide_true, Bool.true_and]

theorem clipWord_eq_mask (active : Nat) (word : BitVec 64) :
    clipWord active word = word &&& (BitVec.allOnes active).zeroExtend 64 := by
  apply BitVec.eq_of_getLsbD_eq_iff.mpr
  intro i hi
  simp only [clipWord_bit active word i hi, BitVec.zeroExtend, BitVec.getLsbD_and,
    BitVec.getLsbD_setWidth, BitVec.getLsbD_allOnes, hi, decide_true, Bool.true_and, Bool.and_comm]

structure BlockCarry where
  add : Bool
  hp : Bool
  hn : Bool

/-- One Rust-layout 64-bit block. The top block retains only active pattern bits. -/
def blockStep (bits : Vertical 64) (eq : BitVec 64) (incoming : BlockCarry)
    (active : Nat) : BitStep 64 × BlockCarry :=
  let vp := bits.positive
  let vn := bits.negative
  let av := eq &&& vp
  let sum := av + vp + carryWord incoming.add
  let d0 := (sum ^^^ vp) ||| (eq ||| vn)
  let hp := vn ||| ~~~(d0 ||| vp)
  let hn := d0 &&& vp
  let hpShift := shiftWord hp incoming.hp
  let hnShift := shiftWord hn incoming.hn
  let next : Vertical 64 := ⟨clipWord active (hnShift ||| ~~~(d0 ||| hpShift)),
    clipWord active (d0 &&& hpShift)⟩
  (⟨next, hp, hn⟩, ⟨BitVec.carry 64 av vp incoming.add, hp.getLsbD 63, hn.getLsbD 63⟩)

theorem initial_block_eq_wide_step (bits : Vertical 64) (eq : BitVec 64) :
    (blockStep bits eq ⟨false, false, false⟩ 64).1 = bitStep bits eq := by
  have cleared : carryWord false = 0 := rfl
  simp [blockStep, bitStep, shiftWord, clipWord, zeroOrDiagonal, cleared,
    BitVec.truncate, BitVec.zeroExtend]

end KiraAligner.Myers
