import Std.Tactic

namespace KiraAligner.Bitpacked

variable {α : Type}

/-- The two-bit alphabet shared by packed scanning and the Myers equality masks. -/
def encode (b : UInt8) : Option (BitVec 2) :=
  match b.toNat with
  | 65 | 97 => some 0
  | 67 | 99 => some 1
  | 71 | 103 => some 2
  | 84 | 116 => some 3
  | _ => none

def decode (b : BitVec 2) : UInt8 :=
  match b.toNat with
  | 0 => 65
  | 1 => 67
  | 2 => 71
  | _ => 84

theorem encode_decode (b : BitVec 2) : encode (decode b) = some b := by
  have hb : b.toNat < 4 := b.isLt
  have h : b.toNat = 0 ∨ b.toNat = 1 ∨ b.toNat = 2 ∨ b.toNat = 3 := by omega
  rcases h with h | h | h | h
  · have he : b = 0 := BitVec.toNat_inj.mp h
    subst b
    decide
  · have he : b = 1 := BitVec.toNat_inj.mp h
    subst b
    decide
  · have he : b = 2 := BitVec.toNat_inj.mp h
    subst b
    decide
  · have he : b = 3 := BitVec.toNat_inj.mp h
    subst b
    decide

/-- Four bases per byte, in increasing order from the least significant pair. -/
def packByte (a b c d : BitVec 2) : BitVec 8 :=
  a.zeroExtend 8 ||| (b.zeroExtend 8 <<< 2) |||
    (c.zeroExtend 8 <<< 4) ||| (d.zeroExtend 8 <<< 6)

def pair0 (word : BitVec 8) : BitVec 2 := word.truncate 2
def pair1 (word : BitVec 8) : BitVec 2 := (word >>> 2).truncate 2
def pair2 (word : BitVec 8) : BitVec 2 := (word >>> 4).truncate 2
def pair3 (word : BitVec 8) : BitVec 2 := (word >>> 6).truncate 2

private theorem twoBits {x y : BitVec 2} :
    x = y ↔ x.getLsbD 0 = y.getLsbD 0 ∧ x.getLsbD 1 = y.getLsbD 1 := by
  rw [BitVec.eq_of_getLsbD_eq_iff]
  constructor
  · intro h
    exact ⟨h 0 (by decide), h 1 (by decide)⟩
  · rintro ⟨h0, h1⟩ i hi
    have he : i = 0 ∨ i = 1 := by omega
    rcases he with rfl | rfl <;> assumption

private theorem byteBits (p : Nat → Prop) (h0 : p 0) (h1 : p 1) (h2 : p 2) (h3 : p 3)
    (h4 : p 4) (h5 : p 5) (h6 : p 6) (h7 : p 7) :
    ∀ i < 8, p i := by
  intro i hi
  have h : i = 0 ∨ i = 1 ∨ i = 2 ∨ i = 3 ∨ i = 4 ∨ i = 5 ∨ i = 6 ∨ i = 7 := by omega
  rcases h with rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl <;> assumption

theorem packByte_roundtrip (a b c d : BitVec 2) :
    pair0 (packByte a b c d) = a ∧ pair1 (packByte a b c d) = b ∧
      pair2 (packByte a b c d) = c ∧ pair3 (packByte a b c d) = d := by
  simp [twoBits, packByte, pair0, pair1, pair2, pair3, BitVec.zeroExtend, BitVec.truncate]

def mismatchMask (query reference : BitVec 8) : BitVec 8 :=
  let diff := query ^^^ reference
  (diff ||| (diff >>> 1)) &&& 0x55

theorem mismatchMask_pairs (q r : BitVec 8) :
    (mismatchMask q r).getLsbD 0 = (pair0 q != pair0 r) ∧
    (mismatchMask q r).getLsbD 2 = (pair1 q != pair1 r) ∧
    (mismatchMask q r).getLsbD 4 = (pair2 q != pair2 r) ∧
    (mismatchMask q r).getLsbD 6 = (pair3 q != pair3 r) := by
  simp only [mismatchMask, BitVec.getLsbD_and, BitVec.getLsbD_or, BitVec.getLsbD_xor,
    BitVec.getLsbD_ushiftRight, pair0, pair1, pair2, pair3, BitVec.truncate]
  repeat' apply And.intro
  all_goals rw [Bool.eq_iff_iff, bne_iff_ne]
  all_goals simp [ne_eq, twoBits] <;> grind

def pairMaskCount (mask : BitVec 8) (used : Nat) : Nat :=
  ([mask.getLsbD 0, mask.getLsbD 2, mask.getLsbD 4, mask.getLsbD 6].take used).count true

def byteCodes (word : BitVec 8) : List (BitVec 2) :=
  [pair0 word, pair1 word, pair2 word, pair3 word]

def packCodes : List (BitVec 2) → List (BitVec 8)
  | [] => []
  | [a] => [packByte a 0 0 0]
  | [a, b] => [packByte a b 0 0]
  | [a, b, c] => [packByte a b c 0]
  | a :: b :: c :: d :: rest => packByte a b c d :: packCodes rest

def unpackCodes (used : Nat) : List (BitVec 8) → List (BitVec 2)
  | [] => []
  | byte :: rest => (byteCodes byte).take used ++ unpackCodes (used - 4) rest

theorem packed_codes_roundtrip (codes : List (BitVec 2)) :
    unpackCodes codes.length (packCodes codes) = codes := by
  fun_induction packCodes codes <;> simp_all [unpackCodes, byteCodes, packByte_roundtrip]

/-- Count exactly the unequal active pairs, even if the unused pairs contain data. -/
theorem pairMaskCount_eq (q r : BitVec 8) (used : Nat) :
    pairMaskCount (mismatchMask q r) used =
      (((byteCodes q).zipWith (· != ·) (byteCodes r)).take used).count true := by
  obtain ⟨h0, h1, h2, h3⟩ := mismatchMask_pairs q r
  simp only [pairMaskCount, byteCodes, h0, h1, h2, h3, List.zipWith_cons_cons, List.zipWith_nil_left]

def packedCount (used : Nat) : List (BitVec 8) → List (BitVec 8) → Nat
  | q :: qs, r :: rs => pairMaskCount (mismatchMask q r) used + packedCount (used - 4) qs rs
  | _, _ => 0

theorem packedCount_eq_unpacked (q r : List (BitVec 8)) (used : Nat) :
    packedCount used q r =
      ((unpackCodes used q).zipWith (· != ·) (unpackCodes used r)).count true := by
  induction q generalizing r used with
  | nil => simp [packedCount, unpackCodes]
  | cons q qs ih =>
    cases r with
    | nil => simp [packedCount, unpackCodes]
    | cons r rs =>
      simp only [packedCount, unpackCodes]
      rw [List.zipWith_append (by simp [byteCodes]), List.count_append, ← ih,
        pairMaskCount_eq, List.take_zipWith]

/-- Rust's tail masks for one, two, and three valid base pairs. -/
theorem mismatchMask_tail (q r : BitVec 8) :
    mismatchMask q r &&& 0x01 = mismatchMask (q &&& 0x03) (r &&& 0x03) ∧
    mismatchMask q r &&& 0x05 = mismatchMask (q &&& 0x0F) (r &&& 0x0F) ∧
    mismatchMask q r &&& 0x15 = mismatchMask (q &&& 0x3F) (r &&& 0x3F) := by
  repeat' apply And.intro
  all_goals
    apply BitVec.eq_of_getLsbD_eq_iff.mpr
    apply byteBits
    all_goals simp [mismatchMask]

def shiftByte (lo hi : BitVec 8) (bits : Nat) : BitVec 8 :=
  (lo >>> bits) ||| (hi <<< (8 - bits))

theorem shiftByte_windows (lo hi : BitVec 8) :
    shiftByte lo hi 2 = packByte (pair1 lo) (pair2 lo) (pair3 lo) (pair0 hi) ∧
    shiftByte lo hi 4 = packByte (pair2 lo) (pair3 lo) (pair0 hi) (pair1 hi) ∧
    shiftByte lo hi 6 = packByte (pair3 lo) (pair0 hi) (pair1 hi) (pair2 hi) := by
  repeat' apply And.intro
  all_goals
    apply BitVec.eq_of_getLsbD_eq_iff.mpr
    apply byteBits
    all_goals
      simp [shiftByte, packByte, pair0, pair1, pair2, pair3, BitVec.zeroExtend, BitVec.truncate]

def mismatches [DecidableEq α] (query reference : List α) : Nat :=
  match query, reference with
  | q :: qs, r :: rs => (if q = r then 0 else 1) + mismatches qs rs
  | _, _ => 0

theorem mismatches_le_length [DecidableEq α] (q r : List α) :
    mismatches q r ≤ q.length := by
  induction q generalizing r with
  | nil => simp [mismatches]
  | cons b bs ih =>
    cases r with
    | nil => simp [mismatches]
    | cons c cs =>
      have h := ih cs
      simp only [mismatches, List.length_cons]
      split <;> omega

theorem mismatches_eq_count [DecidableEq α] (q r : List α) :
    mismatches q r = (q.zipWith (· != ·) r).count true := by
  induction q generalizing r with
  | nil => simp [mismatches]
  | cons b bs ih =>
    cases r with
    | nil => simp [mismatches]
    | cons c cs =>
      by_cases h : b = c
      · subst c
        simp [mismatches, ih]
      · have hb : (b != c) = true := bne_iff_ne.mpr h
        simp [mismatches, ih, h, hb, Nat.add_comm]

theorem packedCount_eq_hamming (q r : List (BitVec 2)) (h : q.length = r.length) :
    packedCount q.length (packCodes q) (packCodes r) = mismatches q r := by
  rw [packedCount_eq_unpacked, packed_codes_roundtrip, h, packed_codes_roundtrip, mismatches_eq_count]

/-- Equal-length raw bytes use case-sensitive equality, as in the scalar SIMD specification. -/
def hammingDistance (query reference : List UInt8) : Option Nat :=
  if query.length = reference.length then some (mismatches query reference) else none

abbrev Candidate := Nat × Nat

/-- Increasing mismatch count, then increasing shift. -/
def better (a b : Candidate) : Prop := a.2 < b.2 ∨ a.2 = b.2 ∧ a.1 ≤ b.1

instance (a b : Candidate) : Decidable (better a b) :=
  inferInstanceAs (Decidable (_ ∨ _ ∧ _))

theorem better_refl (a : Candidate) : better a a := Or.inr ⟨rfl, Nat.le_refl _⟩

theorem better_trans {a b c : Candidate} (hab : better a b) (hbc : better b c) :
    better a c := by
  unfold better at *
  omega

theorem better_total_of_not {a b : Candidate} (h : ¬ better a b) : better b a := by
  unfold better at *
  omega

def bestHit : List Candidate → Option Candidate
  | [] => none
  | a :: rest =>
    match bestHit rest with
    | none => some a
    | some b => some (if better a b then a else b)

theorem bestHit_none_iff (xs : List Candidate) : bestHit xs = none ↔ xs = [] := by
  cases xs with
  | nil => simp [bestHit]
  | cons a xs =>
    cases h : bestHit xs <;> simp [bestHit, h]

theorem bestHit_spec {xs : List Candidate} {win : Candidate}
    (h : bestHit xs = some win) : win ∈ xs ∧ ∀ x ∈ xs, better win x := by
  induction xs generalizing win with
  | nil => simp [bestHit] at h
  | cons a xs ih =>
    cases hb : bestHit xs with
    | none =>
      have he := (bestHit_none_iff xs).mp hb
      subst xs
      simp [bestHit] at h
      subst win
      simp [better_refl]
    | some b =>
      have ⟨hmem, hmin⟩ := ih hb
      by_cases hab : better a b
      · simp [bestHit, hb, hab] at h
        subst win
        refine ⟨by simp, ?_⟩
        intro x hx
        rcases List.mem_cons.mp hx with rfl | hx
        · exact better_refl _
        · exact better_trans hab (hmin x hx)
      · simp [bestHit, hb, hab] at h
        subst win
        refine ⟨List.mem_cons_of_mem _ hmem, ?_⟩
        intro x hx
        rcases List.mem_cons.mp hx with rfl | hx
        · exact better_total_of_not hab
        · exact hmin x hx

def windowCounts (query reference : List (BitVec 2)) : List Candidate :=
  (List.range (reference.length - query.length + 1)).map fun shift =>
    (shift, mismatches query ((reference.drop shift).take query.length))

theorem mem_windowCounts (q r : List (BitVec 2)) (shift distance : Nat) :
    (shift, distance) ∈ windowCounts q r ↔
      shift < r.length - q.length + 1 ∧
      distance = mismatches q ((r.drop shift).take q.length) := by
  unfold windowCounts
  constructor
  · intro h
    rcases List.mem_map.mp h with ⟨i, hi, he⟩
    obtain ⟨rfl, hdist⟩ := Prod.mk.inj he
    exact ⟨List.mem_range.mp hi, hdist.symm⟩
  · rintro ⟨h, rfl⟩
    exact List.mem_map.mpr ⟨shift, List.mem_range.mpr h, rfl⟩

theorem best_window_is_minimum {q r : List (BitVec 2)} {best : Candidate}
    (hit : bestHit (windowCounts q r) = some best) :
    best.1 < r.length - q.length + 1 ∧
    best.2 = mismatches q ((r.drop best.1).take q.length) ∧
    ∀ shift < r.length - q.length + 1,
      better best (shift, mismatches q ((r.drop shift).take q.length)) := by
  obtain ⟨mem, dominates⟩ := bestHit_spec hit
  have ⟨hshift, hdist⟩ := (mem_windowCounts q r best.1 best.2).mp mem
  exact ⟨hshift, hdist, fun shift h =>
    dominates _ ((mem_windowCounts q r shift _).mpr ⟨h, rfl⟩)⟩

theorem second_window_is_distinct_minimum {counts : List Candidate} {best second : Candidate}
    (h : bestHit (counts.filter fun x => x.1 != best.1) = some second) :
    second ∈ counts ∧ second.1 ≠ best.1 ∧
      ∀ x ∈ counts, x.1 ≠ best.1 → better second x := by
  obtain ⟨mem, dominates⟩ := bestHit_spec h
  simp only [List.mem_filter, bne_iff_ne] at mem dominates
  exact ⟨mem.1, mem.2, fun x hx hpos => dominates x ⟨hx, hpos⟩⟩

/-- Independent sliding-window oracle. Both inputs must use the canonical alphabet. -/
def scanBest (query reference : List UInt8) : Option (Nat × Nat × Option Nat) := do
  let q ← query.mapM encode
  let r ← reference.mapM encode
  if q.isEmpty || q.length > r.length then none
  else
    let counts := windowCounts q r
    let best ← bestHit counts
    let second := bestHit (counts.filter fun x => x.1 != best.1)
    return (best.1, best.2, second.map Prod.snd)

end KiraAligner.Bitpacked
