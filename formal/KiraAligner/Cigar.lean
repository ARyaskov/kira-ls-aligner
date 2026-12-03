import KiraAligner.Coordinates

namespace KiraAligner

/-- Internal operations. Terminal hard clips are an output-format transformation. -/
inductive CigarKind where
  | matchCol | ins | del | softClip | skip
  deriving DecidableEq, Repr

structure CigarOp where
  kind : CigarKind
  len : Nat
  deriving DecidableEq, Repr

abbrev Cigar := List CigarOp

def CigarKind.queryStep : CigarKind → Nat
  | .matchCol | .ins | .softClip => 1
  | .del | .skip => 0

def CigarKind.refStep : CigarKind → Nat
  | .matchCol | .del | .skip => 1
  | .ins | .softClip => 0

def expandCigar : Cigar → List CigarKind
  | [] => []
  | op :: rest => List.replicate op.len op.kind ++ expandCigar rest

theorem expandCigar_append (a b : Cigar) : expandCigar (a ++ b) = expandCigar a ++ expandCigar b := by
  induction a with
  | nil => rfl
  | cons op rest ih => simp [expandCigar, ih, List.append_assoc]

private def prependUnit (kind : CigarKind) : Cigar → Cigar
  | [] => [⟨kind, 1⟩]
  | op :: rest =>
    if kind = op.kind then ⟨kind, op.len + 1⟩ :: rest
    else ⟨kind, 1⟩ :: op :: rest

def encodeCigar : List CigarKind → Cigar
  | [] => []
  | kind :: rest => prependUnit kind (encodeCigar rest)

private theorem expandCigar_prependUnit (kind : CigarKind) (cigar : Cigar) :
    expandCigar (prependUnit kind cigar) = kind :: expandCigar cigar := by
  cases cigar with
  | nil => rfl
  | cons op rest =>
    by_cases eq : kind = op.kind
    · simp [prependUnit, eq, expandCigar, List.replicate_succ]
    · simp [prependUnit, eq, expandCigar]

@[simp] theorem expandCigar_encodeCigar (ops : List CigarKind) : expandCigar (encodeCigar ops) = ops := by
  induction ops with
  | nil => rfl
  | cons kind rest ih => rw [encodeCigar, expandCigar_prependUnit, ih]

def compactCigar (cigar : Cigar) : Cigar := encodeCigar (expandCigar cigar)

@[simp] theorem expandCigar_compactCigar (cigar : Cigar) :
    expandCigar (compactCigar cigar) = expandCigar cigar := by
  simp [compactCigar]

theorem cigar_compaction_idempotent (cigar : Cigar) :
    compactCigar (compactCigar cigar) = compactCigar cigar := by
  unfold compactCigar at ⊢
  simp

def CigarCanonical : Cigar → Prop
  | [] => True
  | op :: rest =>
    op.len > 0 ∧ rest.head?.map CigarOp.kind ≠ some op.kind ∧ CigarCanonical rest

private def canonicalDecidable : (cigar : Cigar) → Decidable (CigarCanonical cigar)
  | [] => isTrue trivial
  | head :: tail =>
    letI := canonicalDecidable tail
    show Decidable (head.len > 0 ∧ tail.head?.map CigarOp.kind ≠ some head.kind ∧ CigarCanonical tail) from
      inferInstance

instance (cigar : Cigar) : Decidable (CigarCanonical cigar) := canonicalDecidable cigar

private theorem prependUnit_canonical (kind : CigarKind) (cigar : Cigar) (h : CigarCanonical cigar) :
    CigarCanonical (prependUnit kind cigar) := by
  cases cigar with
  | nil => simp [CigarCanonical, prependUnit]
  | cons op rest =>
    rcases h with ⟨positive, separated, tailCanonical⟩
    by_cases same : kind = op.kind
    · simp [prependUnit, same, CigarCanonical, separated, tailCanonical]
    · simp [prependUnit, same, Ne.symm same, CigarCanonical, positive, separated, tailCanonical]

theorem compactCigar_canonical (cigar : Cigar) : CigarCanonical (compactCigar cigar) := by
  unfold compactCigar
  induction expandCigar cigar with
  | nil => trivial
  | cons kind rest ih => exact prependUnit_canonical kind (encodeCigar rest) ih

theorem CigarCanonical.op_positive {cigar : Cigar} (h : CigarCanonical cigar) (op : CigarOp)
    (occurs : op ∈ cigar) : 0 < op.len := by
  induction cigar with
  | nil => simp at occurs
  | cons head rest ih =>
    rcases h with ⟨positive, _, canonical⟩
    rcases List.mem_cons.mp occurs with rfl | inside
    · exact positive
    · exact ih canonical inside

private theorem encodeCigar_prependRun (kind : CigarKind) (len : Nat) (tail : List CigarKind)
    (rest : Cigar) (encoded : encodeCigar tail = rest)
    (distinct : rest.head?.map CigarOp.kind ≠ some kind) :
    encodeCigar (List.replicate (len + 1) kind ++ tail) = ⟨kind, len + 1⟩ :: rest := by
  induction len with
  | zero =>
    cases rest with
    | nil => simp [List.replicate_succ, encodeCigar, prependUnit, encoded]
    | cons next rest =>
      simp only [List.head?_cons, Option.map_some] at distinct
      have unequal : kind ≠ next.kind := fun h => distinct (congrArg some h.symm)
      simp [List.replicate_succ, encodeCigar, prependUnit, encoded, unequal]
  | succ len ih =>
    rw [List.replicate_succ, List.cons_append, encodeCigar, ih]
    simp [prependUnit]

theorem CigarCanonical.compact_eq {cigar : Cigar} (canonical : CigarCanonical cigar) :
    compactCigar cigar = cigar := by
  induction cigar with
  | nil => rfl
  | cons op rest ih =>
    rcases canonical with ⟨positive, distinct, tailCanonical⟩
    rcases op with ⟨kind, len⟩
    cases len with
    | zero => simp at positive
    | succ len =>
      exact encodeCigar_prependRun kind len (expandCigar rest) rest (ih tailCanonical) distinct

/-- Prepend a nonempty run to an already compact suffix. -/
def prependRun (op : CigarOp) : Cigar → Cigar
  | [] => [op]
  | next :: rest =>
    if op.kind = next.kind then ⟨op.kind, op.len + next.len⟩ :: rest
    else op :: next :: rest

theorem prependRun_head (op : CigarOp) (cigar : Cigar) :
    (prependRun op cigar).head?.map CigarOp.kind = some op.kind := by
  cases cigar with
  | nil => rfl
  | cons next rest => by_cases eq : op.kind = next.kind <;> simp [prependRun, eq]

private theorem prependRun_expand (op : CigarOp) (cigar : Cigar) :
    expandCigar (prependRun op cigar) = expandCigar (op :: cigar) := by
  cases cigar with
  | nil => rfl
  | cons next rest =>
    by_cases eq : op.kind = next.kind
    · simp [prependRun, eq, expandCigar, ← List.replicate_append_replicate, List.append_assoc]
    · simp [prependRun, eq]

private theorem prependRun_isCanonical (op : CigarOp) (cigar : Cigar) (positive : 0 < op.len)
    (canonical : CigarCanonical cigar) : CigarCanonical (prependRun op cigar) := by
  cases cigar with
  | nil => simp [CigarCanonical, prependRun, positive]
  | cons next rest =>
    rcases canonical with ⟨nextPositive, distinct, tailCanonical⟩
    by_cases eq : op.kind = next.kind
    · simp only [prependRun, if_pos eq, CigarCanonical]
      exact ⟨by omega, eq ▸ distinct, tailCanonical⟩
    · have unequal : next.kind ≠ op.kind := Ne.symm eq
      simp [prependRun, eq, CigarCanonical, unequal, positive, nextPositive, distinct, tailCanonical]

theorem compactCigar_cons_positive (op : CigarOp) (cigar : Cigar) (positive : 0 < op.len) :
    compactCigar (op :: cigar) = prependRun op (compactCigar cigar) := by
  have canon := prependRun_isCanonical op (compactCigar cigar) positive (compactCigar_canonical cigar)
  rw [← canon.compact_eq]
  unfold compactCigar at ⊢
  rw [prependRun_expand]
  simp only [expandCigar, expandCigar_encodeCigar]

def unitConsumption (step : CigarKind → Nat) : List CigarKind → Nat
  | [] => 0
  | kind :: rest => step kind + unitConsumption step rest

theorem unitConsumption_append (step : CigarKind → Nat) (a b : List CigarKind) :
    unitConsumption step (a ++ b) = unitConsumption step a + unitConsumption step b := by
  induction a with
  | nil => simp [unitConsumption]
  | cons kind rest ih => simp [unitConsumption, ih, Nat.add_assoc]

def runConsumption (step : CigarKind → Nat) : Cigar → Nat
  | [] => 0
  | op :: rest => step op.kind * op.len + runConsumption step rest

theorem unitConsumption_replicate (step : CigarKind → Nat) (kind : CigarKind) (len : Nat) :
    unitConsumption step (List.replicate len kind) = step kind * len := by
  induction len with
  | zero => simp [unitConsumption]
  | succ len ih => simp [List.replicate_succ, unitConsumption, ih, Nat.mul_succ, Nat.add_comm]

theorem runConsumption_expandCigar (step : CigarKind → Nat) (cigar : Cigar) :
    unitConsumption step (expandCigar cigar) = runConsumption step cigar := by
  induction cigar with
  | nil => rfl
  | cons op rest ih =>
    simp [expandCigar, unitConsumption_append, unitConsumption_replicate, runConsumption, ih]

def queryConsumption (cigar : Cigar) : Nat := runConsumption CigarKind.queryStep cigar

def refConsumption (cigar : Cigar) : Nat := runConsumption CigarKind.refStep cigar

theorem cigar_query_consumption_append (a b : Cigar) :
    queryConsumption (a ++ b) = queryConsumption a + queryConsumption b := by
  simp [queryConsumption, ← runConsumption_expandCigar, expandCigar_append, unitConsumption_append]

theorem cigar_ref_consumption_append (a b : Cigar) :
    refConsumption (a ++ b) = refConsumption a + refConsumption b := by
  simp [refConsumption, ← runConsumption_expandCigar, expandCigar_append, unitConsumption_append]

theorem cigar_compaction_preserves_query_span (cigar : Cigar) :
    queryConsumption (compactCigar cigar) = queryConsumption cigar := by
  simp [queryConsumption, ← runConsumption_expandCigar]

theorem cigar_compaction_preserves_ref_span (cigar : Cigar) :
    refConsumption (compactCigar cigar) = refConsumption cigar := by
  simp [refConsumption, ← runConsumption_expandCigar]

structure Cursor where
  query : Nat
  ref : Nat
  deriving DecidableEq, Repr

def Cursor.advance (pos : Cursor) (kind : CigarKind) : Cursor :=
  ⟨pos.query + kind.queryStep, pos.ref + kind.refStep⟩

def unitsEnd (start : Cursor) (units : List CigarKind) : Cursor :=
  ⟨start.query + unitConsumption CigarKind.queryStep units,
    start.ref + unitConsumption CigarKind.refStep units⟩

theorem unitsEnd_cons (start : Cursor) (kind : CigarKind) (rest : List CigarKind) :
    unitsEnd start (kind :: rest) = unitsEnd (start.advance kind) rest := by
  simp [unitsEnd, Cursor.advance, unitConsumption, Nat.add_assoc]

theorem unitsEnd_append (start : Cursor) (a b : List CigarKind) :
    unitsEnd start (a ++ b) = unitsEnd (unitsEnd start a) b := by
  simp [unitsEnd, unitConsumption_append, Nat.add_assoc]

def cigarEnd (start : Cursor) (cigar : Cigar) : Cursor :=
  ⟨start.query + queryConsumption cigar, start.ref + refConsumption cigar⟩

/-- Every operation column carries the coordinate before it is consumed. -/
def replayUnits (start : Cursor) : List CigarKind → List (Cursor × CigarKind)
  | [] => []
  | kind :: rest => (start, kind) :: replayUnits (start.advance kind) rest

theorem replayUnits_append (start : Cursor) (a b : List CigarKind) :
    replayUnits start (a ++ b) = replayUnits start a ++ replayUnits (unitsEnd start a) b := by
  induction a generalizing start with
  | nil => rfl
  | cons kind rest ih => simp [replayUnits, ih, unitsEnd_cons]

def cigarReplay (start : Cursor) (cigar : Cigar) : List (Cursor × CigarKind) :=
  replayUnits start (expandCigar cigar)

theorem cigar_compaction_preserves_replay (start : Cursor) (cigar : Cigar) :
    cigarReplay start (compactCigar cigar) = cigarReplay start cigar := by
  simp [cigarReplay]

private theorem replayUnits_respects_bounds (start : Cursor) (units : List CigarKind)
    (columns : Nat) (rows : Nat)
    (hq : start.query + unitConsumption CigarKind.queryStep units ≤ columns)
    (hr : start.ref + unitConsumption CigarKind.refStep units ≤ rows)
    (p : Cursor) (op : CigarKind) (h : (p, op) ∈ replayUnits start units) :
    p.query + op.queryStep ≤ columns ∧ p.ref + op.refStep ≤ rows := by
  induction units generalizing start with
  | nil => simp [replayUnits] at h
  | cons kind rest ih =>
    simp only [replayUnits, List.mem_cons, Prod.mk.injEq] at h
    simp only [unitConsumption] at hq hr
    rcases h with ⟨rfl, rfl⟩ | later
    · exact ⟨by omega, by omega⟩
    · apply ih (start.advance kind) _ _ later
      · simp only [Cursor.advance]
        omega
      · simp only [Cursor.advance]
        omega

theorem cigar_replay_respects_bounds (start : Cursor) (cigar : Cigar) (lengths : Cursor)
    (hq : (cigarEnd start cigar).query ≤ lengths.query)
    (hr : (cigarEnd start cigar).ref ≤ lengths.ref)
    (p : Cursor) (op : CigarKind) (h : (p, op) ∈ cigarReplay start cigar) :
    p.query + op.queryStep ≤ lengths.query ∧ p.ref + op.refStep ≤ lengths.ref := by
  simp only [cigarEnd, queryConsumption, refConsumption, ← runConsumption_expandCigar] at hq hr
  exact replayUnits_respects_bounds start (expandCigar cigar) lengths.query lengths.ref hq hr p op h

def clippingValid (cigar : Cigar) : Bool :=
  let interior := ((cigar.dropWhile (fun op => op.kind == .softClip)).reverse.dropWhile
    (fun op => op.kind == .softClip))
  interior.all (fun op => op.kind != .softClip)

def CigarValid (cigar : Cigar) (start stop lengths : Cursor) (fullQuery : Bool) : Prop :=
  CigarCanonical cigar ∧ clippingValid cigar = true ∧ cigarEnd start cigar = stop ∧
  stop.query ≤ lengths.query ∧ stop.ref ≤ lengths.ref ∧
  (fullQuery = true → start.query = 0 ∧ stop.query = lengths.query)

instance (cigar : Cigar) (start stop lengths : Cursor) (fullQuery : Bool) :
    Decidable (CigarValid cigar start stop lengths fullQuery) := by
  unfold CigarValid
  infer_instance

theorem CigarValid.canonical {cigar : Cigar} {start stop lengths : Cursor} {fullQuery : Bool}
    (h : CigarValid cigar start stop lengths fullQuery) : CigarCanonical cigar :=
  h.1

theorem cigar_valid_implies_correct_query_endpoint {cigar : Cigar} {start stop lengths : Cursor}
    {fullQuery : Bool} (h : CigarValid cigar start stop lengths fullQuery) :
    stop.query = start.query + queryConsumption cigar :=
  (congrArg Cursor.query h.2.2.1).symm

theorem cigar_valid_implies_correct_reference_endpoint {cigar : Cigar} {start stop lengths : Cursor}
    {fullQuery : Bool} (h : CigarValid cigar start stop lengths fullQuery) :
    stop.ref = start.ref + refConsumption cigar :=
  (congrArg Cursor.ref h.2.2.1).symm

def CigarKind.toChar : CigarKind → Char
  | .matchCol => 'M' | .ins => 'I' | .del => 'D' | .softClip => 'S' | .skip => 'N'

def CigarKind.ofChar : Char → Option CigarKind
  | 'M' => some .matchCol | 'I' => some .ins | 'D' => some .del
  | 'S' => some .softClip | 'N' => some .skip | _ => none

@[simp] theorem CigarKind.ofChar_toChar (kind : CigarKind) : ofChar kind.toChar = some kind := by
  cases kind <;> decide

/-- Build an ASCII character from its code point without a replacement-character branch. -/
def asciiChar (code : Nat) (ascii : code < 128) : Char :=
  let valid : Char.isValidCharNat code := Or.inl (by omega)
  ⟨UInt32.ofNatLT code (Char.isValidUInt32 code valid), Char.isValidChar_of_isValidCharNat code valid⟩

@[simp] theorem asciiChar_toNat (code : Nat) (ascii : code < 128) :
    (asciiChar code ascii).toNat = code := by
  simp [asciiChar, Char.toNat]

private def decimalDigit (n : Nat) (h : n < 10) : Char := asciiChar (48 + n) (by omega)

private theorem decimalDigit_isDigit (n : Nat) (h : n < 10) : (decimalDigit n h).isDigit = true := by
  simp only [decimalDigit, Char.isDigit, Bool.and_eq_true, decide_eq_true_eq, UInt32.le_iff_toNat_le]
  simp [asciiChar]
  omega

def decimalChars (n : Nat) : List Char :=
  if h : n < 10 then [decimalDigit n h]
  else decimalChars (n / 10) ++ [decimalDigit (n % 10) (Nat.mod_lt _ (by decide))]
termination_by n
decreasing_by exact Nat.div_lt_self (by omega) (by decide)

theorem decimalChars_nonempty (n : Nat) : decimalChars n ≠ [] := by
  rw [decimalChars]
  split <;> simp

theorem decimalChars_all_digits (n : Nat) : (decimalChars n).all Char.isDigit = true := by
  rw [decimalChars]
  split
  · simp [decimalDigit_isDigit]
  · simp [decimalDigit_isDigit, decimalChars_all_digits (n / 10)]
termination_by n
decreasing_by exact Nat.div_lt_self (by omega) (by decide)

private def serializeCigarChars : Cigar → List Char
  | [] => []
  | op :: rest => decimalChars op.len ++ op.kind.toChar :: serializeCigarChars rest

def serializeCigar (cigar : Cigar) : String := String.mk (serializeCigarChars cigar)

private def parseCigarChars : List Char → Option Nat → Option Cigar
  | [], none => some []
  | [], some _ => none
  | ch :: rest, pending =>
    if ch.isDigit then
      parseCigarChars rest (some (pending.getD 0 * 10 + (ch.toNat - '0'.toNat)))
    else do
      let len ← pending
      let kind ← CigarKind.ofChar ch
      let tail ← parseCigarChars rest none
      return ⟨kind, len⟩ :: tail

/-- Parses internal CIGAR text. `CigarValid` separately checks structure and bounds. -/
def parseCigar (text : String) : Option Cigar := parseCigarChars text.toList none

private theorem parseCigarChars_digit (n : Nat) (h : n < 10) (rest : List Char) (acc : Option Nat) :
    parseCigarChars (decimalDigit n h :: rest) acc = parseCigarChars rest (some (acc.getD 0 * 10 + n)) := by
  have code : '0'.toNat = 48 := rfl
  simp only [parseCigarChars, decimalDigit_isDigit, if_true]
  simp only [decimalDigit, asciiChar_toNat, code]
  rw [Nat.add_sub_cancel_left]

private theorem parseCigarChars_decimalChars (n : Nat) (rest : List Char) :
    parseCigarChars (decimalChars n ++ rest) none = parseCigarChars rest (some n) := by
  rw [decimalChars]
  split
  · simp [parseCigarChars_digit]
  · rw [List.append_assoc, parseCigarChars_decimalChars (n / 10)]
    simp [parseCigarChars_digit, Nat.div_add_mod']
termination_by n
decreasing_by exact Nat.div_lt_self (by omega) (by decide)

private theorem CigarKind.toChar_not_digit (kind : CigarKind) : kind.toChar.isDigit = false := by
  cases kind <;> decide

theorem cigar_serialization_roundtrip (cigar : Cigar) : parseCigar (serializeCigar cigar) = some cigar := by
  change parseCigarChars (serializeCigarChars cigar) none = some cigar
  induction cigar with
  | nil => rfl
  | cons op rest ih =>
    rw [serializeCigarChars, parseCigarChars_decimalChars]
    cases op
    simp [parseCigarChars, CigarKind.toChar_not_digit, ih]

end KiraAligner
