import Std

namespace KiraAligner

def FitsUnsigned (bits value : Nat) : Prop := value < 2 ^ bits

/-- Representability in signed two's complement with one sign bit and `magnitude` other bits. -/
def FitsSigned (magnitude : Nat) (value : Int) : Prop :=
  -(2 ^ magnitude) ≤ value ∧ value < 2 ^ magnitude

def checkedAddUnsigned (bits left right : Nat) : Option Nat :=
  if left + right < 2 ^ bits then some (left + right) else none

theorem checkedAddUnsigned_eq_some {bits left right total : Nat} :
    checkedAddUnsigned bits left right = some total ↔
      left + right = total ∧ FitsUnsigned bits total := by
  unfold checkedAddUnsigned FitsUnsigned
  split <;> simp_all <;> omega

theorem checkedAddUnsigned_toBitVec {bits left right sum : Nat}
    (h : checkedAddUnsigned bits left right = some sum) :
    ((BitVec.ofNat bits left) + (BitVec.ofNat bits right)).toNat = sum := by
  rcases checkedAddUnsigned_eq_some.mp h with ⟨rfl, inside⟩
  unfold FitsUnsigned at inside
  have leftInside : left < 2 ^ bits := by omega
  have rightInside : right < 2 ^ bits := by omega
  simp [BitVec.toNat_add, Nat.mod_eq_of_lt leftInside, Nat.mod_eq_of_lt rightInside,
    Nat.mod_eq_of_lt inside]

def saturateSigned (magnitude : Nat) (value : Int) : Int :=
  max (-(2 ^ magnitude)) (min (2 ^ magnitude - 1) value)

theorem saturateSigned_eq_of_fits {magnitude : Nat} {value : Int}
    (h : FitsSigned magnitude value) : saturateSigned magnitude value = value := by
  rcases h with ⟨lower, upper⟩
  unfold saturateSigned
  rw [Int.min_eq_right (by omega), Int.max_eq_right lower]

/-- A narrower bound implies representability at the wider signed width. -/
theorem FitsSigned.widen {n m : Nat} {value : Int} (h : FitsSigned n value) (width : n ≤ m) :
    FitsSigned m value := by
  have hp : (2 : Nat)^n ≤ 2^m := Nat.pow_le_pow_right (by decide) width
  have hp' : (2 : Int)^n ≤ 2^m := by exact_mod_cast hp
  rcases h with ⟨lower, upper⟩
  exact ⟨by omega, by omega⟩

end KiraAligner
