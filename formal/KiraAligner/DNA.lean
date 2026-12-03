import Std

namespace KiraAligner

/-- Rust's internal sequence representation is a sequence of bytes. -/
abbrev DNA := List UInt8

inductive Strand where
  | forward | reverse
  deriving DecidableEq, Repr

/-- Alphabet after the internal reverse-complement policy has folded case and ambiguity. -/
inductive Base where
  | a | c | g | t | n
  deriving DecidableEq, Repr

def Base.ofByte (b : UInt8) : Base :=
  match b.toNat with
  | 65 | 97 => .a
  | 67 | 99 => .c
  | 71 | 103 => .g
  | 84 | 116 => .t
  | _ => .n

def Base.toByte : Base → UInt8
  | .a => 65
  | .c => 67
  | .g => 71
  | .t => 84
  | .n => 78

def Base.complement : Base → Base
  | .a => .t
  | .c => .g
  | .g => .c
  | .t => .a
  | .n => .n

@[simp] theorem Base.ofByte_toByte (b : Base) : ofByte b.toByte = b := by
  cases b <;> decide

@[simp] theorem Base.complement_complement (b : Base) : b.complement.complement = b := by
  cases b <;> rfl

def reverseComplementBases (seq : List Base) : List Base := seq.reverse.map Base.complement

@[simp] theorem reverseComplementBases_involutive (seq : List Base) :
    reverseComplementBases (reverseComplementBases seq) = seq := by
  simp [reverseComplementBases, List.map_reverse, List.map_map, Function.comp_def]

def reverseComplement (seq : DNA) : DNA :=
  (reverseComplementBases (seq.map Base.ofByte)).map Base.toByte

@[simp] theorem reverseComplement_length (seq : DNA) : (reverseComplement seq).length = seq.length := by
  simp [reverseComplement, reverseComplementBases]

/-- Applying Rust's internal reverse complement twice normalizes the original bytes. -/
theorem reverseComplement_twice (seq : DNA) :
    reverseComplement (reverseComplement seq) = seq.map (fun b => (Base.ofByte b).toByte) := by
  simp [reverseComplement, List.map_map, Function.comp_def]

def orientDNA (strand : Strand) (seq : DNA) : DNA :=
  match strand with
  | .forward => seq
  | .reverse => reverseComplement seq

@[simp] theorem orientDNA_length (strand : Strand) (seq : DNA) :
    (orientDNA strand seq).length = seq.length := by
  cases strand <;> simp [orientDNA]

def asciiUpper (b : UInt8) : UInt8 :=
  if 97 ≤ b.toNat && b.toNat ≤ 122 then b - 32 else b

def isCanonical (b : UInt8) : Bool :=
  match (asciiUpper b).toNat with
  | 65 | 67 | 71 | 84 => true
  | _ => false

def isUpperCanonical (b : UInt8) : Bool :=
  match b.toNat with
  | 65 | 67 | 71 | 84 => true
  | _ => false

theorem asciiUpper_of_upperCanonical (b : UInt8) (canonical : isUpperCanonical b = true) :
    asciiUpper b = b := by
  have small : b.toNat < 97 := by
    unfold isUpperCanonical at canonical
    split at canonical <;> simp_all
  have notLower : ¬97 ≤ b.toNat := by omega
  simp [asciiUpper, notLower]

theorem isCanonical_of_upperCanonical (b : UInt8) (canonical : isUpperCanonical b = true) :
    isCanonical b = true := by
  change isUpperCanonical (asciiUpper b) = true
  rwa [asciiUpper_of_upperCanonical b canonical]

/-- Output orientation preserves uppercase IUPAC symbols and case on canonical bases. -/
def outputComplement (b : UInt8) : UInt8 :=
  match Char.ofNat b.toNat with
  | 'A' => 84 | 'a' => 116
  | 'C' => 71 | 'c' => 103
  | 'G' => 67 | 'g' => 99
  | 'T' | 'U' => 65 | 't' | 'u' => 97
  | 'R' => 89 | 'Y' => 82
  | 'S' => 83 | 'W' => 87
  | 'K' => 77 | 'M' => 75
  | 'B' => 86 | 'V' => 66
  | 'D' => 72 | 'H' => 68
  | _ => 78

/-- The lossless domain of the SAM complement policy, including uppercase IUPAC ambiguity. -/
def outputDnaAlphabet : List UInt8 :=
  ['A', 'C', 'G', 'T', 'N', 'R', 'Y', 'S', 'W', 'K', 'M', 'B', 'D', 'H', 'V', 'a', 'c', 'g', 't'].map
    Char.toUInt8

theorem outputComplement_involutive (b : UInt8) (supported : b ∈ outputDnaAlphabet) :
    outputComplement (outputComplement b) = b := by
  simp [outputDnaAlphabet] at supported
  rcases supported with rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl |
    rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl <;> decide

def orientOutputDNA (strand : Strand) (seq : DNA) : DNA :=
  match strand with
  | .forward => seq
  | .reverse => seq.reverse.map outputComplement

@[simp] theorem orientOutputDNA_length (strand : Strand) (seq : DNA) :
    (orientOutputDNA strand seq).length = seq.length := by
  cases strand <;> simp [orientOutputDNA]

theorem orientOutputDNA_reverse_reverse (seq : DNA) (supported : ∀ b ∈ seq, b ∈ outputDnaAlphabet) :
    orientOutputDNA .reverse (orientOutputDNA .reverse seq) = seq := by
  simp only [orientOutputDNA, List.map_reverse, List.reverse_reverse, List.map_map, Function.comp_def]
  calc
    _ = seq.map id := List.map_congr_left (fun b hb => outputComplement_involutive b (supported b hb))
    _ = seq := List.map_id seq

end KiraAligner
