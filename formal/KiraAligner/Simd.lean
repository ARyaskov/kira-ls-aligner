import Std.Tactic

namespace KiraAligner.Simd

variable {α β γ : Type} {m n : Nat}

/-- A lane-level model with an explicit vector width. -/
abbrev Lanes (n : Nat) (α : Type) := Fin n → α

def laneMap₂ (f : α → β → γ) (x : Lanes n α) (y : Lanes n β) : Lanes n γ :=
  fun lane => f (x lane) (y lane)

def shuffle (indices : Fin m → Fin n) (x : Lanes n α) : Lanes m α :=
  fun lane => x (indices lane)

def blend (select : Lanes n Bool) (a b : Lanes n α) : Lanes n α :=
  fun lane => if select lane then b lane else a lane

def tailMask (used : Nat) : Lanes n Bool :=
  fun lane => decide (lane.val < used)

theorem shuffle_laneMap₂ (f : α → β → γ) (indices : Fin m → Fin n)
    (x : Lanes n α) (y : Lanes n β) :
    shuffle indices (laneMap₂ f x y) =
      laneMap₂ f (shuffle indices x) (shuffle indices y) := rfl

theorem tailMask_blend_active (lane : Fin n) (zero data : Lanes n α)
    {used : Nat} (h : lane.val < used) :
    blend (tailMask used) zero data lane = data lane := by
  simp [blend, tailMask, h]

theorem tailMask_blend_inactive (lane : Fin n) (zero data : Lanes n α)
    {used : Nat} (h : used ≤ lane.val) :
    blend (tailMask used) zero data lane = zero lane := by
  simp [blend, tailMask, Nat.not_lt.mpr h]

def clampI8 (x : Int) : Int := max (-128) (min 127 x)

theorem clampI8_exact (x : Int) (hlo : -128 ≤ x) (hhi : x ≤ 127) :
    clampI8 x = x := by
  simp [clampI8, Int.min_eq_right hhi, Int.max_eq_right hlo]

def satAddI8 (x y : Int) : Int := clampI8 (x + y)

theorem satAddI8_exact (x y : Int) (hlo : -128 ≤ x + y) (hhi : x + y ≤ 127) :
    satAddI8 x y = x + y :=
  clampI8_exact _ hlo hhi

/-- Matches the arithmetic part of the dispatch predicate. -/
def viableI8 (readLen : Nat) (reward mismatch gapOpen gapExtend : Int) : Prop :=
  (readLen : Int) * max 1 reward < 120 ∧
    0 ≤ reward ∧ reward ≤ 32 ∧ 0 ≤ mismatch ∧ mismatch ≤ 32 ∧
    0 ≤ gapOpen ∧ gapOpen ≤ 32 ∧ 0 ≤ gapExtend ∧ gapExtend ≤ 32

theorem viableI8_substitution_exact {readLen : Nat} {reward mismatch gapOpen gapExtend h : Int}
    (viable : viableI8 readLen reward mismatch gapOpen gapExtend)
    (hlow : 0 ≤ h) (hupper : h + reward ≤ (readLen : Int) * max 1 reward)
    (equal : Bool) :
    satAddI8 h (if equal then reward else -mismatch) =
      h + (if equal then reward else -mismatch) := by
  rcases viable with ⟨hu, hr, _, hm, hmmax, _, _, _, _⟩
  apply satAddI8_exact <;> split <;> omega

/-- A fresh gap always wins over an extension that saturates below the lane minimum. -/
theorem i8_gap_exact {h gap openExtend extend : Int}
    (hlo : 0 ≤ h) (hhi : h ≤ 127) (glo : 0 ≤ openExtend) (ghi : openExtend ≤ 64)
    (he : 0 ≤ extend) (hg : gap ≤ 127) :
    max (satAddI8 h (-openExtend)) (satAddI8 gap (-extend)) =
      max (h - openExtend) (gap - extend) := by
  rw [satAddI8_exact h (-openExtend) (by omega) (by omega)]
  by_cases hfit : -128 ≤ gap + -extend
  · rw [satAddI8_exact gap (-extend) hfit (by omega)]
    simp [Int.sub_eq_add_neg]
  · have hsat : satAddI8 gap (-extend) = -128 := by
      unfold satAddI8 clampI8
      rw [Int.min_eq_right (by omega), Int.max_eq_left (by omega)]
    rw [hsat, Int.max_eq_left (by omega), Int.max_eq_left (by omega)]
    rfl

structure LocalInput where
  above : Int
  left : Int
  diagonal : Int
  insertion : Int
  deletion : Int
  equal : Bool

structure LocalCell where
  score : Int
  insertion : Int
  deletion : Int

/-- One affine Smith–Waterman cell with a supplied addition operator. -/
def localCell (add : Int → Int → Int) (reward mismatch gapOpen gapExtend : Int)
    (previous : LocalInput) : LocalCell :=
  let gapStart := -(gapOpen + gapExtend)
  let gapStep := -gapExtend
  let ins := max (add previous.above gapStart) (add previous.insertion gapStep)
  let del := max (add previous.left gapStart) (add previous.deletion gapStep)
  let sub := if previous.equal then reward else -mismatch
  ⟨max 0 (max (add previous.diagonal sub) (max ins del)), ins, del⟩

theorem localCellI8_eq_scalar {readLen : Nat} {reward mismatch gapOpen gapExtend : Int}
    (p : LocalInput) (v : viableI8 readLen reward mismatch gapOpen gapExtend)
    (hdlo : 0 ≤ p.diagonal)
    (hdhi : p.diagonal + reward ≤ (readLen : Int) * max 1 reward)
    (ha0 : 0 ≤ p.above) (ha1 : p.above ≤ 127)
    (hl0 : 0 ≤ p.left) (hl1 : p.left ≤ 127)
    (hi : p.insertion ≤ 127) (he : p.deletion ≤ 127) :
    localCell satAddI8 reward mismatch gapOpen gapExtend p =
      localCell (· + ·) reward mismatch gapOpen gapExtend p := by
  have hm := viableI8_substitution_exact v hdlo hdhi p.equal
  rcases v with ⟨_, _, _, _, _, ho0, ho1, hx0, hx1⟩
  have hgap (h g : Int) (h0 : 0 ≤ h) (h1 : h ≤ 127) (hg : g ≤ 127) :=
    i8_gap_exact h0 h1 (show 0 ≤ gapOpen + gapExtend by omega)
      (show gapOpen + gapExtend ≤ 64 by omega) hx0 hg
  dsimp only [localCell]
  rw [hm, hgap _ _ ha0 ha1 hi, hgap _ _ hl0 hl1 he]
  simp [Int.sub_eq_add_neg]

def localVectorCell (add : Int → Int → Int) (reward mismatch gapOpen gapExtend : Int)
    (inputs : Lanes n LocalInput) : Lanes n LocalCell :=
  fun lane => localCell add reward mismatch gapOpen gapExtend (inputs lane)

theorem localVectorCell_lane_independence (add : Int → Int → Int)
    (reward mismatch gapOpen gapExtend : Int) (a b : Lanes n LocalInput)
    (lane : Fin n) (h : a lane = b lane) :
    localVectorCell add reward mismatch gapOpen gapExtend a lane =
      localVectorCell add reward mismatch gapOpen gapExtend b lane := by
  simp only [localVectorCell, h]

/-- An unrepresentable signed byte changes a positive addition result. -/
theorem i8_overflow_requires_wider_lane (h reward : Int) (overflow : 127 < h + reward) :
    satAddI8 h reward ≠ h + reward := by
  simp only [satAddI8, clampI8, Int.min_eq_left (by omega : 127 ≤ h + reward)]
  omega

end KiraAligner.Simd
