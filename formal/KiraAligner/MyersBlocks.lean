import KiraAligner.Myers

namespace KiraAligner.Myers

structure WordInput where
  bits : Vertical 64
  equality : BitVec 64

/-- The live bits of a word represent a contiguous interval of the full pattern. -/
def WordInput.Agrees (word : WordInput) {width : Nat} (bits : Vertical width) (eq : BitVec width)
    (offset active : Nat) : Prop :=
  ∀ i < active,
    word.bits.positive.getLsbD i = bits.positive.getLsbD (offset + i) ∧
    word.bits.negative.getLsbD i = bits.negative.getLsbD (offset + i) ∧
    word.equality.getLsbD i = eq.getLsbD (offset + i)

def wideBoundary {width : Nat} (bits : Vertical width) (eq : BitVec width) (offset : Nat) : BlockCarry :=
  let step := bitStep bits eq
  ⟨BitVec.carry offset (eq &&& bits.positive) bits.positive false,
    if offset = 0 then false else step.horizontalPositive.getLsbD (offset - 1),
    if offset = 0 then false else step.horizontalNegative.getLsbD (offset - 1)⟩

@[simp] theorem wideBoundary_zero {width : Nat} (bits : Vertical width) (eq : BitVec width) :
    wideBoundary bits eq 0 = ⟨false, false, false⟩ := by
  simp [wideBoundary]

private theorem addCarry_agrees {width : Nat} {word : WordInput} {bits : Vertical width}
    {eq : BitVec width} {offset active : Nat} (inputs : word.Agrees bits eq offset active) (i : Nat)
    (hi : i ≤ active) :
    BitVec.carry i (word.equality &&& word.bits.positive) word.bits.positive
        (wideBoundary bits eq offset).add =
      BitVec.carry (offset + i) (eq &&& bits.positive) bits.positive false := by
  induction i with
  | zero => simp [wideBoundary]
  | succ i ih =>
    have ⟨vp, _, peq⟩ := inputs i (by omega)
    rw [← Nat.add_assoc offset i 1, BitVec.carry_succ, BitVec.carry_succ, ih (by omega)]
    simp only [BitVec.getLsbD_and, vp, peq]

private theorem shift_agrees {width : Nat} (word : BitVec 64) (wide : BitVec width)
    (offset active : Nat) (fits : offset + active ≤ width) (wordFits : active ≤ 64)
    (inputs : ∀ i < active, word.getLsbD i = wide.getLsbD (offset + i)) (i : Nat) (hi : i < active) :
    (shiftWord word (if offset = 0 then false else wide.getLsbD (offset - 1))).getLsbD i =
      (wide <<< 1).getLsbD (offset + i) := by
  have inWide : offset + i < width := by omega
  rw [shiftWord_bit word _ i (by omega), BitVec.getLsbD_shiftLeft]
  cases i with
  | zero =>
    by_cases first : offset = 0
    · subst offset
      simp
    · simp [first, show ¬offset < 1 by omega, show offset < width by omega]
  | succ i =>
    simp only [Nat.succ_ne_zero, if_false, Nat.succ_sub_one, inWide, decide_true, Bool.true_and]
    rw [inputs i (by omega)]
    simp [show ¬offset + (i + 1) < 1 by omega, show offset + (i + 1) - 1 = offset + i by omega]

/-- The live vertical and horizontal flags of a block agree with the full-width column. -/
def FlagsAgree {width : Nat} (word : BitStep 64) (wide : BitStep width) (offset active : Nat) : Prop :=
  ∀ i < active,
    word.next.positive.getLsbD i = wide.next.positive.getLsbD (offset + i) ∧
    word.next.negative.getLsbD i = wide.next.negative.getLsbD (offset + i) ∧
    word.horizontalPositive.getLsbD i = wide.horizontalPositive.getLsbD (offset + i) ∧
    word.horizontalNegative.getLsbD i = wide.horizontalNegative.getLsbD (offset + i)

/-- Block execution transports all three carry bits. The partial final word's
    inactive VP/VN bits are masked and its outgoing carry is immaterial. -/
theorem block_matches_wide {width : Nat} (word : WordInput) (bits : Vertical width) (eq : BitVec width)
    (offset active : Nat) (fits : offset + active ≤ width) (wordFits : active ≤ 64)
    (inputs : word.Agrees bits eq offset active) :
    let result := blockStep word.bits word.equality (wideBoundary bits eq offset) active
    FlagsAgree result.1 (bitStep bits eq) offset active ∧
      (active = 64 → result.2 = wideBoundary bits eq (offset + 64)) := by
  let incoming := wideBoundary bits eq offset
  let wp := word.bits.positive
  let wn := word.bits.negative
  let we := word.equality
  let localDiagonal := (((we &&& wp) + wp + (BitVec.ofBool incoming.add).zeroExtend 64) ^^^ wp) ||| (we ||| wn)
  let wideDiagonal := ((((eq &&& bits.positive) + bits.positive) ^^^ bits.positive) ||| (eq ||| bits.negative))
  let localStep := (blockStep word.bits word.equality incoming active).1
  let wideStep := bitStep bits eq
  have diagonal (i : Nat) (hi : i < active) :
      localDiagonal.getLsbD i = wideDiagonal.getLsbD (offset + i) := by
    have ⟨vp, vn, peq⟩ := inputs i hi
    have inWord : i < 64 := by omega
    have inWide : offset + i < width := by omega
    simp only [localDiagonal, wideDiagonal, BitVec.getLsbD_or, BitVec.getLsbD_xor]
    rw [BitVec.getLsbD_add_add_bool inWord, BitVec.getLsbD_add inWide]
    have carry := addCarry_agrees inputs i (by omega)
    change BitVec.carry i (we &&& wp) wp incoming.add = _ at carry
    simp only [BitVec.getLsbD_and, carry]
    change wp.getLsbD i = _ at vp
    change wn.getLsbD i = _ at vn
    change we.getLsbD i = _ at peq
    rw [vp, vn, peq]
  have pos (i : Nat) (hi : i < active) :
      localStep.horizontalPositive.getLsbD i = wideStep.horizontalPositive.getLsbD (offset + i) := by
    have ⟨vp, vn, _⟩ := inputs i hi
    have inWord : i < 64 := by omega
    have inWide : offset + i < width := by omega
    change (wn ||| ~~~(localDiagonal ||| wp)).getLsbD i =
      (bits.negative ||| ~~~(wideDiagonal ||| bits.positive)).getLsbD (offset + i)
    change wp.getLsbD i = _ at vp
    change wn.getLsbD i = _ at vn
    simp only [BitVec.getLsbD_or, BitVec.getLsbD_not, inWord, inWide, decide_true, Bool.true_and,
      diagonal i hi, vp, vn]
  have neg (i : Nat) (hi : i < active) :
      localStep.horizontalNegative.getLsbD i = wideStep.horizontalNegative.getLsbD (offset + i) := by
    have vp := (inputs i hi).1
    change (localDiagonal &&& wp).getLsbD i = (wideDiagonal &&& bits.positive).getLsbD (offset + i)
    change wp.getLsbD i = _ at vp
    simp only [BitVec.getLsbD_and, diagonal i hi, vp]
  constructor
  · intro i hi
    have inWord : i < 64 := by omega
    have inWide : offset + i < width := by omega
    have shiftPos := shift_agrees localStep.horizontalPositive wideStep.horizontalPositive
      offset active fits wordFits pos i hi
    have shiftNeg := shift_agrees localStep.horizontalNegative wideStep.horizontalNegative
      offset active fits wordFits neg i hi
    refine ⟨?_, ?_, pos i hi, neg i hi⟩
    · change (clipWord active (shiftWord localStep.horizontalNegative incoming.hn |||
        ~~~(localDiagonal ||| shiftWord localStep.horizontalPositive incoming.hp))).getLsbD i =
          ((wideStep.horizontalNegative <<< 1) |||
          ~~~(wideDiagonal ||| (wideStep.horizontalPositive <<< 1))).getLsbD (offset + i)
      change (shiftWord localStep.horizontalPositive incoming.hp).getLsbD i = _ at shiftPos
      change (shiftWord localStep.horizontalNegative incoming.hn).getLsbD i = _ at shiftNeg
      simp only [clipWord_bit active _ i inWord, hi, decide_true, Bool.true_and, BitVec.getLsbD_or,
        BitVec.getLsbD_not, inWord, inWide, shiftPos, shiftNeg, diagonal i hi]
    · change (clipWord active (localDiagonal &&& shiftWord localStep.horizontalPositive incoming.hp)).getLsbD i =
        (wideDiagonal &&& (wideStep.horizontalPositive <<< 1)).getLsbD (offset + i)
      change (shiftWord localStep.horizontalPositive incoming.hp).getLsbD i = _ at shiftPos
      simp only [clipWord_bit active _ i inWord, hi, decide_true, Bool.true_and, BitVec.getLsbD_and,
        shiftPos, diagonal i hi]
  · intro full
    subst active
    have index : offset + 64 - 1 = offset + 63 := by omega
    have nonzero : offset + 64 ≠ 0 := by omega
    change (⟨BitVec.carry 64 (we &&& wp) wp incoming.add,
      localStep.horizontalPositive.getLsbD 63,
      localStep.horizontalNegative.getLsbD 63⟩ : BlockCarry) = wideBoundary bits eq (offset + 64)
    simp only [wideBoundary, nonzero, if_false, index, BlockCarry.mk.injEq]
    exact ⟨addCarry_agrees inputs 64 (by decide), pos 63 (by decide), neg 63 (by decide)⟩

/-- Active pattern rows in word `i`. Positions are measured from the low word. -/
def activeWidth (width i : Nat) : Nat := min 64 (width - 64 * i)

structure WordRun where
  steps : Array (BitStep 64)
  outgoing : BlockCarry

/-- Iterate over the words once from low to high, as in both Rust storage paths. -/
def runWordsUsing (update : WordInput → BlockCarry → Nat → BitStep 64 × BlockCarry)
    (width : Nat) (words : Nat → WordInput) : Nat → WordRun
  | 0 => ⟨#[], ⟨false, false, false⟩⟩
  | count + 1 =>
    let prior := runWordsUsing update width words count
    let updated := update (words count) prior.outgoing (activeWidth width count)
    ⟨prior.steps.push updated.1, updated.2⟩

def runWords (width : Nat) (words : Nat → WordInput) (count : Nat) : WordRun :=
  runWordsUsing (fun word => blockStep word.bits word.equality) width words count

private theorem runWords_succ (width : Nat) (words : Nat → WordInput) (count : Nat) :
    runWords width words (count + 1) =
      let prior := runWords width words count
      let updated := blockStep (words count).bits (words count).equality prior.outgoing (activeWidth width count)
      ⟨prior.steps.push updated.1, updated.2⟩ := rfl

theorem runWords_count (width : Nat) (words : Nat → WordInput) (count : Nat) :
    (runWords width words count).steps.size = count := by
  induction count with
  | zero => rfl
  | succ count ih => simp [runWords_succ, ih]

private theorem visited_word (width : Nat) (words : Nat → WordInput) (count j : Nat) (hj : j < count) :
    (runWords width words count).steps[j]? = some
      (blockStep (words j).bits (words j).equality (runWords width words j).outgoing (activeWidth width j)).1 := by
  induction count with
  | zero => omega
  | succ count ih =>
    by_cases last : j = count
    · subst j
      simp only [runWords_succ, Array.getElem?_push, runWords_count, if_true]
    · simp [runWords_succ, Array.getElem?_push, runWords_count, last, ih (by omega)]

def WordsAgree {width : Nat} (words : Nat → WordInput) (bits : Vertical width) (eq : BitVec width) : Prop :=
  ∀ j, (words j).Agrees bits eq (64 * j) (activeWidth width j)

theorem runWords_boundary {width : Nat} {words : Nat → WordInput} {bits : Vertical width}
    {eq : BitVec width} (inputs : WordsAgree words bits eq) (count : Nat) (full : 64 * count ≤ width) :
    (runWords width words count).outgoing = wideBoundary bits eq (64 * count) := by
  induction count with
  | zero => simp [runWords, runWordsUsing]
  | succ count ih =>
    have prefixFull : 64 * count ≤ width := by omega
    have band : activeWidth width count = 64 := by unfold activeWidth; omega
    have endpoint : 64 * (count + 1) = 64 * count + 64 := by omega
    have localStep := block_matches_wide (words count) bits eq (64 * count) (activeWidth width count)
      (by omega) (by omega) (inputs count)
    simp only [runWords_succ, ih prefixFull, endpoint]
    exact localStep.2 band

theorem runWords_live_flags {width : Nat} {words : Nat → WordInput} {bits : Vertical width}
    {eq : BitVec width} (inputs : WordsAgree words bits eq) (count j : Nat)
    (visited : j < count) (used : 64 * j ≤ width) :
    ∃ step, (runWords width words count).steps[j]? = some step ∧
      FlagsAgree step (bitStep bits eq) (64 * j) (activeWidth width j) := by
  have incoming := runWords_boundary inputs j used
  have localStep := block_matches_wide (words j) bits eq (64 * j) (activeWidth width j)
    (by unfold activeWidth; omega) (by unfold activeWidth; omega) (inputs j)
  exact ⟨_, by rw [visited_word width words count j visited, incoming], localStep.1⟩

/-- Reconstruct exactly the active bits, choosing the word and position of each row. -/
def recomposeFlag (width : Nat) (step : Array (BitStep 64)) (flag : BitStep 64 → BitVec 64) : BitVec width :=
  (BitVec.ofBoolListLE (List.ofFn fun i : Fin width =>
    step[i.val / 64]?.any (fun word => (flag word).getLsbD (i.val % 64)))).cast List.length_ofFn

theorem recomposeFlag_bit (width : Nat) (step : Array (BitStep 64)) (flag : BitStep 64 → BitVec 64)
    (i : Nat) (hi : i < width) :
    (recomposeFlag width step flag).getLsbD i = step[i / 64]?.any (fun word => (flag word).getLsbD (i % 64)) := by
  simp only [recomposeFlag, BitVec.getLsbD_cast, BitVec.getLsbD_ofBoolListLE, List.getD,
    List.getElem?_ofFn, dif_pos hi, Option.getD_some]

def recomposeStep (width : Nat) (steps : Array (BitStep 64)) : BitStep width :=
  ⟨⟨recomposeFlag width steps (·.next.positive), recomposeFlag width steps (·.next.negative)⟩,
    recomposeFlag width steps (·.horizontalPositive), recomposeFlag width steps (·.horizontalNegative)⟩

/-- Arbitrary block counts and any partial top word give the same column as wide Myers. -/
theorem runWords_matches_wide {width : Nat} {words : Nat → WordInput} {bits : Vertical width}
    {eq : BitVec width} (inputs : WordsAgree words bits eq) (count : Nat) (covers : width ≤ 64 * count) :
    recomposeStep width (runWords width words count).steps = bitStep bits eq := by
  have flags (i : Nat) (hi : i < width) :
      ∃ word, (runWords width words count).steps[i / 64]? = some word ∧
        word.next.positive.getLsbD (i % 64) = (bitStep bits eq).next.positive.getLsbD i ∧
        word.next.negative.getLsbD (i % 64) = (bitStep bits eq).next.negative.getLsbD i ∧
        word.horizontalPositive.getLsbD (i % 64) = (bitStep bits eq).horizontalPositive.getLsbD i ∧
        word.horizontalNegative.getLsbD (i % 64) = (bitStep bits eq).horizontalNegative.getLsbD i := by
    have idx : 64 * (i / 64) + i % 64 = i := by omega
    have ⟨step, word, equal⟩ := runWords_live_flags inputs count (i / 64) (by omega) (by omega)
    have live : i % 64 < activeWidth width (i / 64) := by unfold activeWidth; omega
    exact ⟨step, word, by simpa only [idx] using equal (i % 64) live⟩
  have matchFlag (flag : BitStep 64 → BitVec 64) (wide : BitVec width)
      (bits : ∀ (i : Nat), i < width → ∃ word,
        (runWords width words count).steps[i / 64]? = some word ∧
        (flag word).getLsbD (i % 64) = wide.getLsbD i) :
      recomposeFlag width (runWords width words count).steps flag = wide := by
    apply BitVec.eq_of_getLsbD_eq_iff.mpr
    intro i hi
    have ⟨step, atWord, val⟩ := bits i hi
    simpa only [recomposeFlag_bit width _ flag i hi, atWord, Option.any_some] using val
  have vp := matchFlag (·.next.positive) (bitStep bits eq).next.positive
    (fun i hi => let ⟨word, atWord, val, _⟩ := flags i hi; ⟨word, atWord, val⟩)
  have vn := matchFlag (·.next.negative) (bitStep bits eq).next.negative
    (fun i hi => let ⟨word, atWord, _, val, _⟩ := flags i hi; ⟨word, atWord, val⟩)
  have hp := matchFlag (·.horizontalPositive) (bitStep bits eq).horizontalPositive
    (fun i hi => let ⟨word, atWord, _, _, val, _⟩ := flags i hi; ⟨word, atWord, val⟩)
  have hn := matchFlag (·.horizontalNegative) (bitStep bits eq).horizontalNegative
    (fun i hi => let ⟨word, atWord, _, _, _, val⟩ := flags i hi; ⟨word, atWord, val⟩)
  unfold recomposeStep
  rw [vp, vn, hp, hn]

def wordsFromWide {width : Nat} (bits : Vertical width) (eq : BitVec width) (j : Nat) : WordInput :=
  ⟨⟨bits.positive.extractLsb' (64 * j) 64, bits.negative.extractLsb' (64 * j) 64⟩,
    eq.extractLsb' (64 * j) 64⟩

theorem wordsFromWide_agree {width : Nat} (bits : Vertical width) (eq : BitVec width) :
    WordsAgree (wordsFromWide bits eq) bits eq := by
  intro j i hi
  have inWord : i < 64 := by unfold activeWidth at hi; omega
  simp [wordsFromWide, inWord]

def wordColumn {width : Nat} (bits : Vertical width) (eq : BitVec width) : BitStep width :=
  recomposeStep width (runWords width (wordsFromWide bits eq) ((width + 63) / 64)).steps

theorem wordColumn_eq_bitStep {width : Nat} (bits : Vertical width) (eq : BitVec width) :
    wordColumn bits eq = bitStep bits eq :=
  runWords_matches_wide (wordsFromWide_agree bits eq) _ (by omega)

theorem wordColumn_matches_scalar {width : Nat} (bits : Vertical width) (eq : BitVec width)
    (previous : Nat → Int) (nonempty : 0 < width) (encodes : Encodes bits previous)
    (unit : ∀ i < width, -1 ≤ previous (i + 1) - previous i ∧ previous (i + 1) - previous i ≤ 1) :
    let current := scalarColumn previous eq
    let step := wordColumn bits eq
    Encodes step.next current ∧
      (∀ i < width, -1 ≤ current (i + 1) - current i ∧ current (i + 1) - current i ≤ 1) ∧
      scoreAfter step (previous width) = current width := by
  simp only [wordColumn_eq_bitStep]
  exact bitStep_score_matches_column bits eq previous nonempty encodes unit

theorem blockStep_masks_inactive (word : WordInput) (carry : BlockCarry) (active i : Nat)
    (unused : active ≤ i) (inWord : i < 64) :
    let step := (blockStep word.bits word.equality carry active).1
    step.next.positive.getLsbD i = false ∧ step.next.negative.getLsbD i = false := by
  simp only [blockStep, clipWord_bit active _ i inWord, show ¬i < active by omega, decide_false, Bool.false_and,
    and_self]

abbrev WordAdder := Nat → Nat → Nat → Nat × Nat

/-- A storage-independent block update with the specified implementation of addition and carry. -/
def blockStepUsing (add : WordAdder) (word : WordInput) (incoming : BlockCarry) (active : Nat) :
    BitStep 64 × BlockCarry :=
  let vp := word.bits.positive
  let vn := word.bits.negative
  let peq := word.equality
  let (sum, carry) := add (peq &&& vp).toNat vp.toNat incoming.add.toNat
  let d0 := (BitVec.ofNat 64 sum ^^^ vp) ||| (peq ||| vn)
  let hp := vn ||| ~~~(d0 ||| vp)
  let hn := d0 &&& vp
  let hpShift := shiftWord hp incoming.hp
  let hnShift := shiftWord hn incoming.hn
  let next := ⟨clipWord active (hnShift ||| ~~~(d0 ||| hpShift)), clipWord active (d0 &&& hpShift)⟩
  (⟨next, hp, hn⟩, ⟨carry == 1, hp.getLsbD 63, hn.getLsbD 63⟩)

def ImplementsWordAdder (add : WordAdder) : Prop :=
  ∀ (a b : BitVec 64) (c : Bool), add a.toNat b.toNat c.toNat = addWord a.toNat b.toNat c.toNat

theorem splitAdder_correct : ImplementsWordAdder addWordSplit := by
  intro a b c
  exact addWordSplit_eq a.toNat b.toNat c.toNat a.isLt b.isLt (Bool.toNat_le c)

theorem wideAdder_correct : ImplementsWordAdder addWord := fun _ _ _ => rfl

/-- The heap-path addition is representable before converting it to low word and carry. -/
theorem wideAdder_fits_u128 (a b : BitVec 64) (carry : Bool) :
    a.toNat + b.toNat + carry.toNat < 2 ^ 128 := by
  have left := a.isLt
  have right := b.isLt
  have incoming := Bool.toNat_le carry
  omega

theorem blockStepUsing_eq_blockStep {add : WordAdder} (agrees : ImplementsWordAdder add)
    (word : WordInput) (carry : BlockCarry) (active : Nat) :
    blockStepUsing add word carry active = blockStep word.bits word.equality carry active := by
  let a := word.equality &&& word.bits.positive
  let b := word.bits.positive
  dsimp only [blockStepUsing]
  rw [agrees a b carry.add, addWord_matches_bits a b carry.add]
  have flag : ((BitVec.carry 64 a b carry.add).toNat == 1) = BitVec.carry 64 a b carry.add := by
    cases BitVec.carry 64 a b carry.add <;> rfl
  dsimp only
  simp only [BitVec.ofNat_toNat, BitVec.setWidth_eq, flag] <;> rfl

theorem runWordsUsing_eq_runWords {add : WordAdder} (agrees : ImplementsWordAdder add)
    (width : Nat) (words : Nat → WordInput) (count : Nat) :
    runWordsUsing (blockStepUsing add) width words count = runWords width words count := by
  unfold runWords
  congr 1
  funext word carry active
  exact blockStepUsing_eq_blockStep agrees word carry active

/-- Twinned wrapping additions (fixed path) and one wide addition (heap path) produce the same
    word states and carry at every processed prefix, given the same active inputs. -/
theorem fixed_heap_block_runs_agree (width : Nat) (words : Nat → WordInput) (count : Nat) :
    runWordsUsing (blockStepUsing addWordSplit) width words count =
      runWordsUsing (blockStepUsing addWord) width words count := by
  rw [runWordsUsing_eq_runWords splitAdder_correct, runWordsUsing_eq_runWords wideAdder_correct]

/-- The recomposed result from either addition implementation is the DP-equivalent wide update. -/
theorem storage_block_run_matches_wide {width : Nat} {add : WordAdder} (adder : ImplementsWordAdder add)
    {words : Nat → WordInput} {bits : Vertical width} {eq : BitVec width}
    (inputs : WordsAgree words bits eq) (count : Nat) (covers : width ≤ 64 * count) :
    recomposeStep width (runWordsUsing (blockStepUsing add) width words count).steps = bitStep bits eq := by
  rw [runWordsUsing_eq_runWords adder]
  exact runWords_matches_wide inputs count covers

/-- The PEQ word starts at row `64 * j`, including in the short final block. -/
theorem equalityMask_word_agrees (pattern : List UInt8) (base : UInt8) (j i : Nat)
    (live : i < activeWidth pattern.length j) :
    (equalityMask (64 * j) pattern base 64).getLsbD i =
      (equalityMask 0 pattern base pattern.length).getLsbD (64 * j + i) := by
  have word : i < 64 := by unfold activeWidth at live; omega
  have row : 64 * j + i < pattern.length := by unfold activeWidth at live; omega
  rw [equalityMask_bit pattern base _ _ _ word, equalityMask_bit pattern base _ _ _ row, Nat.zero_add]

/-- Rust updates the score from the last live HP and HN bits of the high word. -/
def highWordScore (width : Nat) (run : WordRun) (old : Int) : Int :=
  let top := (width - 1) / 64
  let last := activeWidth width top - 1
  let hp := run.steps[top]?.any (fun word => word.horizontalPositive.getLsbD last)
  let hn := run.steps[top]?.any (fun word => word.horizontalNegative.getLsbD last)
  old + (if hp then 1 else 0) - (if hn then 1 else 0)

theorem highWordScore_eq_scoreAfter (width : Nat) (run : WordRun) (old : Int) (nonempty : 0 < width) :
    highWordScore width run old = scoreAfter (recomposeStep width run.steps) old := by
  have live : width - 1 < width := by omega
  have topBit : activeWidth width ((width - 1) / 64) - 1 = (width - 1) % 64 := by
    unfold activeWidth
    omega
  simp only [highWordScore, scoreAfter, recomposeStep, topBit, recomposeFlag_bit width _ _ _ live]

theorem storage_block_run_matches_scalar_score {width : Nat} {add : WordAdder}
    (adder : ImplementsWordAdder add) {words : Nat → WordInput} {bits : Vertical width} {eq : BitVec width}
    (inputs : WordsAgree words bits eq) (count : Nat) (covers : width ≤ 64 * count)
    (previous : Nat → Int) (nonempty : 0 < width) (encodes : Encodes bits previous)
    (unit : ∀ i < width, -1 ≤ previous (i + 1) - previous i ∧ previous (i + 1) - previous i ≤ 1) :
    highWordScore width (runWordsUsing (blockStepUsing add) width words count) (previous width) =
      scalarColumn previous eq width := by
  rw [highWordScore_eq_scoreAfter _ _ _ nonempty, storage_block_run_matches_wide adder inputs count covers]
  exact (bitStep_score_matches_column bits eq previous nonempty encodes unit).2.2

end KiraAligner.Myers
