import KiraAligner.DNA

namespace KiraAligner

structure Interval where
  start : Nat
  stop : Nat
  deriving DecidableEq, Repr

def Interval.valid (i : Interval) (length : Nat) : Prop :=
  i.start ≤ i.stop ∧ i.stop ≤ length

def Interval.length (i : Interval) : Nat := i.stop - i.start

def Interval.toGlobal (i : Interval) (base : Nat) : Interval :=
  ⟨base + i.start, base + i.stop⟩

def Interval.toLocal (i : Interval) (base : Nat) : Interval :=
  ⟨i.start - base, i.stop - base⟩

def Interval.reverse (i : Interval) (length : Nat) : Interval :=
  ⟨length - i.stop, length - i.start⟩

def Interval.orient (i : Interval) (length : Nat) (strand : Strand) : Interval :=
  match strand with
  | .forward => i
  | .reverse => i.reverse length

theorem Interval.toGlobal_valid {i : Interval} {windowLength base : Nat}
    (h : i.valid windowLength) : (i.toGlobal base).valid (base + windowLength) := by
  rcases h with ⟨ordered, inside⟩
  exact ⟨by simp [toGlobal, Nat.add_le_add_left ordered base], by
    simp [toGlobal, Nat.add_le_add_left inside base]⟩

@[simp] theorem Interval.toGlobal_length (i : Interval) (base : Nat) :
    (i.toGlobal base).length = i.length := by
  simp only [toGlobal, length]
  omega

@[simp] theorem Interval.toGlobal_toLocal (i : Interval) (base : Nat) :
    (i.toGlobal base).toLocal base = i := by
  cases i <;> simp [toGlobal, toLocal]

theorem Interval.toLocal_toGlobal {i : Interval} {base : Nat}
    (hs : base ≤ i.start) (he : base ≤ i.stop) : (i.toLocal base).toGlobal base = i := by
  cases i
  simp [toGlobal, toLocal] at *
  exact ⟨by omega, by omega⟩

theorem Interval.reverse_valid {i : Interval} {length : Nat} (h : i.valid length) :
    (i.reverse length).valid length := by
  rcases h with ⟨ordered, inside⟩
  constructor <;> simp only [reverse] <;> omega

theorem Interval.reverse_length {i : Interval} {length : Nat} (h : i.valid length) :
    (i.reverse length).length = i.length := by
  rcases h with ⟨ordered, inside⟩
  simp only [reverse, Interval.length]
  omega

theorem Interval.reverse_reverse {i : Interval} {length : Nat} (h : i.valid length) :
    (i.reverse length).reverse length = i := by
  rcases i with ⟨start, stop⟩
  rcases h with ⟨ordered, inside⟩
  simp [reverse] at *
  exact ⟨by omega, by omega⟩

theorem Interval.orient_valid {i : Interval} {length : Nat} (h : i.valid length) (s : Strand) :
    (i.orient length s).valid length := by
  cases s
  · exact h
  · exact reverse_valid h

theorem Interval.orient_length {i : Interval} {length : Nat} (h : i.valid length) (s : Strand) :
    (i.orient length s).length = i.length := by
  cases s
  · rfl
  · exact reverse_length h

theorem Interval.orient_orient {i : Interval} {length : Nat} (h : i.valid length) (s : Strand) :
    (i.orient length s).orient length s = i := by
  cases s
  · rfl
  · exact reverse_reverse h

end KiraAligner
