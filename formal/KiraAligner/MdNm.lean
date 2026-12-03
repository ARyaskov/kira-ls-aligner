import KiraAligner.Cigar

namespace KiraAligner

/-- A letter in the SAM MD alphabet `[A-Z]`. -/
abbrev MdLetter := Fin 26

def mdReferenceLetter (b : UInt8) : MdLetter :=
  let code := (asciiUpper b).toNat
  if h : 65 ≤ code ∧ code < 91 then ⟨code - 65, by omega⟩ else 13

def mdLetterChar (letter : MdLetter) : Char := asciiChar (65 + letter.val) (by omega)

@[simp] theorem mdLetterChar_isUpper (letter : MdLetter) : (mdLetterChar letter).isUpper = true := by
  simp only [mdLetterChar, Char.isUpper, Bool.and_eq_true, decide_eq_true_eq, UInt32.le_iff_toNat_le]
  simp [asciiChar]
  omega

def mdMatches (query reference : UInt8) : Bool :=
  query == 61 || asciiUpper query == asciiUpper reference

def nmMatches (query reference : UInt8) : Bool :=
  query == 61 || (isCanonical query && asciiUpper query == asciiUpper reference)

theorem nmMatches_self_of_upperCanonical (b : UInt8) (canonical : isUpperCanonical b = true) :
    nmMatches b b = true := by
  simp [nmMatches, isCanonical_of_upperCanonical b canonical]

theorem nm_matches_implies_md_matches {query reference : UInt8}
    (h : nmMatches query reference = true) : mdMatches query reference = true := by
  simp only [nmMatches, mdMatches, Bool.or_eq_true, Bool.and_eq_true] at *
  exact h.elim Or.inl (fun both => Or.inr both.2)

inductive MdChange where
  | mismatch (letter : MdLetter)
  | deletion (first : MdLetter) (rest : List MdLetter)
  deriving DecidableEq, Repr

inductive TagEvent where
  | matched (nmEdit : Bool)
  | mismatch (letter : MdLetter)
  | insertion (count : Nat)
  | deletion (first : MdLetter) (rest : List MdLetter)
  deriving DecidableEq, Repr

def tagColumn (query reference : UInt8) : TagEvent :=
  if mdMatches query reference then .matched (!nmMatches query reference)
  else .mismatch (mdReferenceLetter reference)

def TagEvent.nmContribution : TagEvent → Nat
  | .matched nmEdit => if nmEdit then 1 else 0
  | .mismatch _ => 1
  | .insertion count => count
  | .deletion _ rest => rest.length + 1

theorem tagColumn_nm (query reference : UInt8) :
    (tagColumn query reference).nmContribution = if nmMatches query reference then 0 else 1 := by
  by_cases h : nmMatches query reference = true
  · simp [tagColumn, nm_matches_implies_md_matches h, TagEvent.nmContribution, h]
  · simp only [tagColumn, Bool.eq_false_iff.mpr h]
    split <;> rfl

theorem tagColumn_mismatch_letter (query reference : UInt8) (h : mdMatches query reference = false) :
    tagColumn query reference = .mismatch (mdReferenceLetter reference) := by
  simp [tagColumn, h]

def tagDeletion (reference : DNA) : List TagEvent :=
  match reference.map mdReferenceLetter with
  | [] => []
  | first :: rest => [.deletion first rest]

theorem tagDeletion_sequence (first : UInt8) (rest : DNA) :
    tagDeletion (first :: rest) = [.deletion (mdReferenceLetter first) (rest.map mdReferenceLetter)] :=
  rfl

/-- The query and reference arguments begin at the supplied CIGAR's start on each axis. -/
def tagEvents (query reference : DNA) : Cigar → List TagEvent
  | [] => []
  | op :: tail =>
    match op.kind with
    | .matchCol =>
      List.zipWith tagColumn (query.take op.len) (reference.take op.len) ++
        tagEvents (query.drop op.len) (reference.drop op.len) tail
    | .ins => .insertion op.len :: tagEvents (query.drop op.len) reference tail
    | .del => tagDeletion (reference.take op.len) ++ tagEvents query (reference.drop op.len) tail
    | .softClip => tagEvents (query.drop op.len) reference tail
    | .skip => tagEvents query (reference.drop op.len) tail

theorem tagEvents_insertion (count : Nat) (query reference : DNA) (tail : Cigar) :
    tagEvents query reference (⟨.ins, count⟩ :: tail) =
      .insertion count :: tagEvents (query.drop count) reference tail := rfl

theorem tagEvents_skip (count : Nat) (query reference : DNA) (tail : Cigar) :
    tagEvents query reference (⟨.skip, count⟩ :: tail) =
      tagEvents query (reference.drop count) tail := rfl

theorem tagEvents_softClip (count : Nat) (query reference : DNA) (tail : Cigar) :
    tagEvents query reference (⟨.softClip, count⟩ :: tail) =
      tagEvents (query.drop count) reference tail := rfl

def countNm : List TagEvent → Nat
  | [] => 0
  | event :: rest => event.nmContribution + countNm rest

theorem countNm_append (left right : List TagEvent) :
    countNm (left ++ right) = countNm left + countNm right := by
  induction left with
  | nil => simp [countNm]
  | cons event rest ih => simp [countNm, ih, Nat.add_assoc]

theorem countNm_deletion (reference : DNA) : countNm (tagDeletion reference) = reference.length := by
  cases reference <;> simp [tagDeletion, countNm, TagEvent.nmContribution]

theorem countNm_aligned_columns (query reference : DNA) :
    countNm (List.zipWith tagColumn query reference) =
      (query.zip reference).countP (fun (q, r) => !nmMatches q r) := by
  induction query generalizing reference with
  | nil => rfl
  | cons q query ih =>
    cases reference with
    | nil => rfl
    | cons r reference =>
      simp only [List.zipWith_cons_cons, List.zip_cons_cons, countNm, tagColumn_nm, ih, List.countP_cons]
      cases nmMatches q r <;> simp [Nat.add_comm]

theorem countNm_tagEvents_deletion (query reference : DNA) (count : Nat) (tail : Cigar)
    (inside : count ≤ reference.length) :
    countNm (tagEvents query reference (⟨.del, count⟩ :: tail)) =
      count + countNm (tagEvents query (reference.drop count) tail) := by
  simp [tagEvents, countNm_append, countNm_deletion, List.length_take, Nat.min_eq_left inside]

def errorAt (isMatch : UInt8 → UInt8 → Bool) (query reference : DNA)
    (pos : Cursor) (kind : CigarKind) : Bool :=
  kind == .matchCol && match query[pos.query]?, reference[pos.ref]? with
      | some q, some r => !isMatch q r
      | _, _ => true

def substitutionErrors (isMatch : UInt8 → UInt8 → Bool) (query reference : DNA)
    (start : Cursor) (units : List CigarKind) : Nat :=
  (replayUnits start units).countP fun (pos, kind) => errorAt isMatch query reference pos kind

theorem substitutionErrors_append (isMatch : UInt8 → UInt8 → Bool) (query reference : DNA)
    (start : Cursor) (a b : List CigarKind) :
    substitutionErrors isMatch query reference start (a ++ b) =
      substitutionErrors isMatch query reference start a +
      substitutionErrors isMatch query reference (unitsEnd start a) b := by
  simp [substitutionErrors, replayUnits_append, List.countP_append]

theorem substitutionErrors_cons (isMatch : UInt8 → UInt8 → Bool) (query reference : DNA)
    (start : Cursor) (kind : CigarKind) (rest : List CigarKind) :
    substitutionErrors isMatch query reference start (kind :: rest) =
      (if errorAt isMatch query reference start kind then 1 else 0) +
      substitutionErrors isMatch query reference (start.advance kind) rest := by
  simp [substitutionErrors, replayUnits, List.countP_cons, Nat.add_comm]

theorem substitutionErrors_drop (isMatch : UInt8 → UInt8 → Bool) (query reference : DNA)
    (offset pos : Cursor) (units : List CigarKind) :
    substitutionErrors isMatch (query.drop offset.query) (reference.drop offset.ref) pos units =
      substitutionErrors isMatch query reference ⟨offset.query + pos.query, offset.ref + pos.ref⟩ units := by
  induction units generalizing pos with
  | nil => rfl
  | cons kind rest ih =>
    simp only [substitutionErrors_cons]
    rw [ih]
    simp [Cursor.advance, errorAt, List.getElem?_drop, Nat.add_assoc]

def indelUnit : CigarKind → Nat
  | .ins | .del => 1
  | _ => 0

/-- Independently count aligned-column NM errors and indel bases. Use with bounded replay. -/
def replayNm (query reference : DNA) (start : Cursor) (units : List CigarKind) : Nat :=
  substitutionErrors nmMatches query reference start units + unitConsumption indelUnit units

theorem replayNm_append (query reference : DNA) (start : Cursor) (a b : List CigarKind) :
    replayNm query reference start (a ++ b) =
      replayNm query reference start a + replayNm query reference (unitsEnd start a) b := by
  simp only [replayNm, substitutionErrors_append, unitConsumption_append]
  omega

theorem replayNm_drop (query reference : DNA) (offset : Cursor) (units : List CigarKind) :
    replayNm (query.drop offset.query) (reference.drop offset.ref) ⟨0, 0⟩ units =
      replayNm query reference offset units := by
  rcases offset with ⟨q, r⟩
  have shifted := substitutionErrors_drop nmMatches query reference ⟨q, r⟩ ⟨0, 0⟩ units
  simp [replayNm, shifted]

private theorem substitutionErrors_nonmatch_run (query reference : DNA) (pos : Cursor)
    (kind : CigarKind) (len : Nat) (unpaired : kind ≠ .matchCol) :
    substitutionErrors nmMatches query reference pos (List.replicate len kind) = 0 := by
  induction len generalizing pos with
  | zero => rfl
  | succ len ih =>
    cases kind <;> simp [substitutionErrors_cons, List.replicate_succ, errorAt, ih] at unpaired ⊢

private theorem countNm_paired_run (query reference : DNA) (len : Nat)
    (hq : len ≤ query.length) (hr : len ≤ reference.length) :
    countNm (List.zipWith tagColumn (query.take len) (reference.take len)) =
      substitutionErrors nmMatches query reference ⟨0, 0⟩ (List.replicate len .matchCol) := by
  induction len generalizing query reference with
  | zero => rfl
  | succ len ih =>
    cases query with
    | nil => simp at hq
    | cons q query =>
      cases reference with
      | nil => simp at hr
      | cons r reference =>
        have trailing := ih query reference (by simpa using hq) (by simpa using hr)
        have translated := substitutionErrors_drop nmMatches (q :: query) (r :: reference)
          ⟨1, 1⟩ ⟨0, 0⟩ (List.replicate len .matchCol)
        change substitutionErrors nmMatches query reference ⟨0, 0⟩ (List.replicate len .matchCol) =
          substitutionErrors nmMatches (q :: query) (r :: reference) ⟨1, 1⟩ (List.replicate len .matchCol)
          at translated
        rw [List.take_succ_cons, List.take_succ_cons, List.zipWith_cons_cons, countNm, tagColumn_nm, trailing,
          translated, List.replicate_succ, substitutionErrors_cons]
        cases equal : nmMatches q r <;>
          simp [errorAt, Cursor.advance, CigarKind.queryStep, CigarKind.refStep, equal]

theorem countNm_eq_replayNm (query reference : DNA) (cigar : Cigar)
    (hq : queryConsumption cigar ≤ query.length) (hr : refConsumption cigar ≤ reference.length) :
    countNm (tagEvents query reference cigar) = replayNm query reference ⟨0, 0⟩ (expandCigar cigar) := by
  induction cigar generalizing query reference with
  | nil => rfl
  | cons op tail ih =>
    let queryAdvance := op.kind.queryStep * op.len
    let refAdvance := op.kind.refStep * op.len
    have queryBound : queryAdvance + queryConsumption tail ≤ query.length := hq
    have refBound : refAdvance + refConsumption tail ≤ reference.length := hr
    have tailQ : queryConsumption tail ≤ (query.drop queryAdvance).length := by
      simp [List.length_drop]
      omega
    have tailR : refConsumption tail ≤ (reference.drop refAdvance).length := by
      simp [List.length_drop]
      omega
    have tailCount := ih (query.drop queryAdvance) (reference.drop refAdvance) tailQ tailR
    have shift := replayNm_drop query reference ⟨queryAdvance, refAdvance⟩ (expandCigar tail)
    rw [shift] at tailCount
    have boundary : unitsEnd ⟨0, 0⟩ (List.replicate op.len op.kind) = ⟨queryAdvance, refAdvance⟩ := by
      simp [unitsEnd, unitConsumption_replicate, queryAdvance, refAdvance]
    rw [expandCigar, replayNm_append, boundary, ← tailCount]
    rcases op with ⟨kind, len⟩
    cases kind
    · have qInside : len ≤ query.length := by
        simp [queryAdvance, CigarKind.queryStep] at queryBound
        omega
      have rInside : len ≤ reference.length := by
        simp [refAdvance, CigarKind.refStep] at refBound
        omega
      simp [queryAdvance, refAdvance, CigarKind.queryStep, CigarKind.refStep, tagEvents, countNm_append,
        countNm_paired_run query reference len qInside rInside, replayNm, unitConsumption_replicate, indelUnit]
    · simp [queryAdvance, refAdvance, CigarKind.queryStep, CigarKind.refStep, tagEvents, countNm,
        TagEvent.nmContribution, replayNm, unitConsumption_replicate, indelUnit, substitutionErrors_nonmatch_run]
    · have rInside : len ≤ reference.length := by
        simp [refAdvance, CigarKind.refStep] at refBound
        omega
      simp [queryAdvance, refAdvance, CigarKind.queryStep, CigarKind.refStep, replayNm,
        countNm_tagEvents_deletion query reference len tail rInside, unitConsumption_replicate,
        indelUnit, substitutionErrors_nonmatch_run]
    · simp [queryAdvance, refAdvance, CigarKind.queryStep, CigarKind.refStep, tagEvents, replayNm,
        unitConsumption_replicate, indelUnit, substitutionErrors_nonmatch_run]
    · simp [queryAdvance, refAdvance, CigarKind.queryStep, CigarKind.refStep, tagEvents, replayNm,
        unitConsumption_replicate, indelUnit, substitutionErrors_nonmatch_run]

/-- A typed MD string alternates run lengths and differences, ending in a run length. -/
structure MdTag where
  differences : List (Nat × MdChange)
  trailing : Nat
  deriving DecidableEq, Repr

def mdTag (run : Nat) : List TagEvent → MdTag
  | [] => ⟨[], run⟩
  | .matched _ :: rest => mdTag (run + 1) rest
  | .insertion _ :: rest => mdTag run rest
  | .mismatch letter :: rest =>
    let tail := mdTag 0 rest
    ⟨(run, .mismatch letter) :: tail.differences, tail.trailing⟩
  | .deletion first letters :: rest =>
    let tail := mdTag 0 rest
    ⟨(run, .deletion first letters) :: tail.differences, tail.trailing⟩

theorem mdTag_insertion_invisible (run count : Nat) (events : List TagEvent) :
    mdTag run (.insertion count :: events) = mdTag run events := rfl

private def mdChars (trailing : Nat) : List (Nat × MdChange) → List Char
  | [] => decimalChars trailing
  | (run, .mismatch letter) :: rest => decimalChars run ++ mdLetterChar letter :: mdChars trailing rest
  | (run, .deletion first letters) :: rest =>
    decimalChars run ++ '^' :: mdLetterChar first :: (letters.map mdLetterChar ++ mdChars trailing rest)

def MdTag.serialize (tag : MdTag) : String := String.mk (mdChars tag.trailing tag.differences)

/-- Character-level grammar `[0-9]+(([A-Z]|\^[A-Z]+)[0-9]+)*` from SAMtags §1. -/
inductive MdSyntax : List Char → Prop where
  | trailing (digits : List Char) (ne : digits ≠ []) (valid : digits.all Char.isDigit = true) :
    MdSyntax digits
  | mismatch (digits : List Char) (letter : Char) (suffix : List Char)
      (ne : digits ≠ []) (valid : digits.all Char.isDigit = true) (upper : letter.isUpper = true)
      (rest : MdSyntax suffix) : MdSyntax (digits ++ letter :: suffix)
  | deletion (digits : List Char) (first : Char) (letters suffix : List Char)
      (ne : digits ≠ []) (valid : digits.all Char.isDigit = true)
      (upper : first.isUpper = true) (uppers : letters.all Char.isUpper = true)
      (rest : MdSyntax suffix) : MdSyntax (digits ++ '^' :: first :: (letters ++ suffix))

theorem md_serialization_valid (tag : MdTag) : MdSyntax tag.serialize.toList := by
  rcases tag with ⟨changes, trailing⟩
  change MdSyntax (mdChars trailing changes)
  induction changes with
  | nil => exact .trailing _ (decimalChars_nonempty _) (decimalChars_all_digits _)
  | cons next tail ih =>
    rcases next with ⟨run, change⟩
    cases change with
    | mismatch letter =>
      exact .mismatch _ _ _ (decimalChars_nonempty _) (decimalChars_all_digits _) (mdLetterChar_isUpper _) ih
    | deletion first rest =>
      apply MdSyntax.deletion _ _ _ _ (decimalChars_nonempty _) (decimalChars_all_digits _)
        (mdLetterChar_isUpper _) _ ih
      induction rest with
      | nil => rfl
      | cons head suffix step => simp [step]

/-- Invalid bounds are rejected before any query or reference slicing. -/
def nmMdFromCigar (query reference : DNA) (queryStart refStart : Nat) (cigar : Cigar) :
    Option (Nat × String) :=
  let stop := cigarEnd ⟨queryStart, refStart⟩ cigar
  if stop.query ≤ query.length && stop.ref ≤ reference.length then
    let events := tagEvents (query.drop queryStart) (reference.drop refStart) cigar
    some (countNm events, (mdTag 0 events).serialize)
  else none

theorem nmMdFromCigar_first (query reference : DNA) (qs rs : Nat) (cigar : Cigar) :
    (nmMdFromCigar query reference qs rs cigar).map Prod.fst =
      let stop := cigarEnd ⟨qs, rs⟩ cigar
      if stop.query ≤ query.length && stop.ref ≤ reference.length then
        some (replayNm query reference ⟨qs, rs⟩ (expandCigar cigar))
      else none := by
  simp only [nmMdFromCigar]
  split
  next inside =>
    simp only [Bool.and_eq_true, decide_eq_true_eq, cigarEnd] at inside
    have hq : queryConsumption cigar ≤ (query.drop qs).length := by
      rw [List.length_drop]
      have := inside.1
      omega
    have hr : refConsumption cigar ≤ (reference.drop rs).length := by
      rw [List.length_drop]
      have := inside.2
      omega
    simp only [Option.map_some, countNm_eq_replayNm _ _ _ hq hr]
    exact congrArg some (replayNm_drop query reference ⟨qs, rs⟩ (expandCigar cigar))
  next => rfl

theorem nm_compaction (query reference : DNA) (qs rs : Nat) (cigar : Cigar) :
    (nmMdFromCigar query reference qs rs (compactCigar cigar)).map Prod.fst =
    (nmMdFromCigar query reference qs rs cigar).map Prod.fst := by
  simp [nmMdFromCigar_first, cigarEnd, cigar_compaction_preserves_query_span, cigar_compaction_preserves_ref_span]

theorem md_nm_compaction_canonical (query reference : DNA) (qs rs : Nat) {cigar : Cigar}
    (canonical : CigarCanonical cigar) :
    nmMdFromCigar query reference qs rs (compactCigar cigar) = nmMdFromCigar query reference qs rs cigar := by
  rw [canonical.compact_eq]

inductive MdColumn where
  | matched
  | mismatch (letter : MdLetter)
  | deleted (letter : MdLetter)
  deriving DecidableEq, Repr

def mdEventColumns : List TagEvent → List MdColumn
  | [] => []
  | .matched _ :: rest => .matched :: mdEventColumns rest
  | .insertion _ :: rest => mdEventColumns rest
  | .mismatch letter :: rest => .mismatch letter :: mdEventColumns rest
  | .deletion first letters :: rest => (first :: letters).map MdColumn.deleted ++ mdEventColumns rest

def MdTag.replay (tag : MdTag) : List MdColumn :=
  let listed := tag.differences.flatMap fun (count, change) =>
    List.replicate count MdColumn.matched ++
      match change with
      | .mismatch letter => [.mismatch letter]
      | .deletion first letters => (first :: letters).map MdColumn.deleted
  listed ++ List.replicate tag.trailing MdColumn.matched

theorem mdTag_replay (run : Nat) (events : List TagEvent) :
    (mdTag run events).replay = List.replicate run MdColumn.matched ++ mdEventColumns events := by
  induction events generalizing run with
  | nil => simp [mdTag, MdTag.replay, mdEventColumns]
  | cons event rest ih =>
    cases event
    · rw [mdTag, ih, mdEventColumns, ← List.replicate_append_replicate, List.append_assoc]
      rfl
    · simpa [mdTag, MdTag.replay, mdEventColumns, List.append_assoc] using ih 0
    · exact ih run
    · simp only [mdTag, MdTag.replay, List.flatMap_cons, mdEventColumns, List.append_assoc]
      simpa [MdTag.replay] using ih 0

/-- Adjacent nonempty D operations introduce separate deletion tokens in MD. -/
def HasUnsplitDeletions : Cigar → Prop
  | [] => True
  | op :: tail =>
    (op.kind = .del → tail.head?.map CigarOp.kind ≠ some .del) ∧ HasUnsplitDeletions tail

private def mdEventView (preserveDeletionRuns : Bool) : TagEvent → List TagEvent
  | .insertion _ => []
  | .deletion first rest =>
    if preserveDeletionRuns then [.deletion first rest]
    else (first :: rest).map (fun letter => .deletion letter [])
  | event => [event]

private def mdProjection (preserveDeletionRuns : Bool) (events : List TagEvent) : List TagEvent :=
  events.flatMap (mdEventView preserveDeletionRuns)

@[simp] private theorem mdProjection_append (preserve : Bool) (a b : List TagEvent) :
    mdProjection preserve (a ++ b) = mdProjection preserve a ++ mdProjection preserve b := by
  simp [mdProjection]

private theorem mdProjection_cons (preserve : Bool) (event : TagEvent) (events : List TagEvent) :
    mdProjection preserve (event :: events) = mdEventView preserve event ++ mdProjection preserve events := rfl

private theorem mdTag_projection (run : Nat) (events : List TagEvent) :
    mdTag run (mdProjection true events) = mdTag run events := by
  induction events generalizing run with
  | nil => rfl
  | cons event rest ih =>
    cases event <;> simp [mdProjection_cons, mdEventView, mdTag, ih]

private theorem flattened_deletion (reference : DNA) :
    mdProjection false (tagDeletion reference) = reference.map (fun b => .deletion (mdReferenceLetter b) []) := by
  cases reference <;> simp [tagDeletion, mdProjection, mdEventView, List.map_map, Function.comp_def]

private theorem aligned_split (query reference : DNA) (a b : Nat) :
    List.zipWith tagColumn (query.take (a + b)) (reference.take (a + b)) =
      List.zipWith tagColumn (query.take a) (reference.take a) ++
        List.zipWith tagColumn ((query.drop a).take b) ((reference.drop a).take b) := by
  induction a generalizing query reference with
  | zero => simp
  | succ a ih =>
    cases query <;> cases reference <;> simp [Nat.succ_add, ih]

private theorem mdProjection_merge (preserve : Bool) (query reference : DNA) (kind : CigarKind)
    (first second : Nat) (tail : Cigar) (safe : preserve = true → kind ≠ .del) :
    mdProjection preserve (tagEvents query reference (⟨kind, first + second⟩ :: tail)) =
      mdProjection preserve (tagEvents query reference (⟨kind, first⟩ :: ⟨kind, second⟩ :: tail)) := by
  cases kind
  · simp only [tagEvents, aligned_split, List.drop_drop, List.append_assoc]
  · simp [tagEvents, mdProjection_cons, mdEventView]
  · cases preserve with
    | true => exact False.elim (safe rfl rfl)
    | false => simp [tagEvents, flattened_deletion, List.take_add]
  · simp [tagEvents]
  · simp [tagEvents]

private theorem tagEvents_cons (query reference : DNA) (op : CigarOp) (tail : Cigar) :
    tagEvents query reference (op :: tail) = tagEvents query reference [op] ++
      tagEvents (query.drop (op.kind.queryStep * op.len)) (reference.drop (op.kind.refStep * op.len)) tail := by
  rcases op with ⟨kind, count⟩
  cases kind <;> simp [tagEvents, CigarKind.queryStep, CigarKind.refStep]

private theorem mdProjection_prependRun (preserve : Bool) (query reference : DNA) (op : CigarOp)
    (tail : Cigar) (safe : preserve = true → op.kind = .del → tail.head?.map CigarOp.kind ≠ some .del) :
    mdProjection preserve (tagEvents query reference (prependRun op tail)) =
      mdProjection preserve (tagEvents query reference (op :: tail)) := by
  cases tail with
  | nil => rfl
  | cons next rest =>
    by_cases same : op.kind = next.kind
    · rcases op with ⟨kind, first⟩
      rcases next with ⟨nextKind, second⟩
      change kind = nextKind at same
      subst nextKind
      have allowed (h : preserve = true) (isDel : kind = .del) : False := by
        apply safe h isDel
        simp [isDel]
      rw [prependRun, if_pos rfl]
      exact mdProjection_merge preserve query reference kind first second rest allowed
    · simp [prependRun, same]

private theorem mdProjection_compaction (preserve : Bool) (query reference : DNA) (cigar : Cigar)
    (positive : ∀ op ∈ cigar, 0 < op.len) (safe : preserve = true → HasUnsplitDeletions cigar) :
    mdProjection preserve (tagEvents query reference (compactCigar cigar)) =
      mdProjection preserve (tagEvents query reference cigar) := by
  induction cigar generalizing query reference with
  | nil => rfl
  | cons op tail ih =>
    have opPositive := positive op (by simp)
    have tailPositive (next : CigarOp) (h : next ∈ tail) : 0 < next.len := positive next (by simp [h])
    have tailSafe (h : preserve = true) : HasUnsplitDeletions tail := (safe h).2
    have compactedSafe (h : preserve = true) (deletion : op.kind = .del) :
        (compactCigar tail).head?.map CigarOp.kind ≠ some .del := by
      cases tail with
      | nil => simp [compactCigar, expandCigar, encodeCigar]
      | cons next rest =>
        rw [compactCigar_cons_positive next rest (tailPositive next (by simp)), prependRun_head]
        exact (safe h).1 deletion
    rw [compactCigar_cons_positive op tail opPositive, mdProjection_prependRun _ _ _ _ _ compactedSafe]
    rw [tagEvents_cons query reference op (compactCigar tail), tagEvents_cons query reference op tail]
    simp only [mdProjection_append, ih _ _ tailPositive tailSafe]

/-- The encoded MD tag ignores regrouping of positive runs with no split deletion. -/
theorem md_compaction_preserves_text (query reference : DNA) (qs rs : Nat) (cigar : Cigar)
    (positive : ∀ op ∈ cigar, 0 < op.len) (unsplit : HasUnsplitDeletions cigar) :
    (nmMdFromCigar query reference qs rs (compactCigar cigar)).map Prod.snd =
      (nmMdFromCigar query reference qs rs cigar).map Prod.snd := by
  have equal := mdProjection_compaction true (query.drop qs) (reference.drop rs) cigar positive (fun _ => unsplit)
  have tags := congrArg (mdTag 0) equal
  simp only [mdTag_projection] at tags
  simp [nmMdFromCigar, cigarEnd, cigar_compaction_preserves_query_span, cigar_compaction_preserves_ref_span, tags]

private theorem mdEventColumns_append (a b : List TagEvent) :
    mdEventColumns (a ++ b) = mdEventColumns a ++ mdEventColumns b := by
  induction a with
  | nil => rfl
  | cons event rest ih => cases event <;> simp [mdEventColumns, ih, List.append_assoc]

private theorem mdEventColumns_deletion_atoms (letters : List MdLetter) :
    mdEventColumns (letters.map (fun letter => .deletion letter [])) = letters.map MdColumn.deleted := by
  induction letters with
  | nil => rfl
  | cons letter tail ih => simp [mdEventColumns, ih]

private theorem mdEventColumns_projection (preserve : Bool) (events : List TagEvent) :
    mdEventColumns (mdProjection preserve events) = mdEventColumns events := by
  induction events with
  | nil => rfl
  | cons event rest ih =>
    cases event with
    | matched | mismatch | insertion => simp [mdProjection_cons, mdEventView, mdEventColumns, ih]
    | deletion first letters =>
      rw [mdProjection_cons, mdEventColumns_append, ih]
      cases preserve <;> simp [mdEventView, mdEventColumns_deletion_atoms, mdEventColumns]

/-- Compaction preserves MD's applicable alignment columns even when it joins deletion tokens. -/
theorem md_compaction_preserves_replay (query reference : DNA) (cigar : Cigar)
    (positive : ∀ op ∈ cigar, 0 < op.len) :
    (mdTag 0 (tagEvents query reference (compactCigar cigar))).replay =
      (mdTag 0 (tagEvents query reference cigar)).replay := by
  have equal := mdProjection_compaction false query reference cigar positive (by intro h; cases h)
  have columns := congrArg mdEventColumns equal
  simpa only [mdTag_replay, List.replicate_zero, List.nil_append, mdEventColumns_projection] using columns

/-- Joining two positive deletion runs changes their textual separator while retaining both bases. -/
theorem md_adjacent_deletions_change_text :
    let split : Cigar := [⟨.del, 1⟩, ⟨.del, 1⟩]
    nmMdFromCigar [] [65, 67] 0 0 split = some (2, "0^A0^C0") ∧
      nmMdFromCigar [] [65, 67] 0 0 (compactCigar split) = some (2, "0^AC0") := by
  have decimalZero : decimalChars 0 = ['0'] := by
    rw [decimalChars]
    rfl
  have merged : compactCigar [⟨.del, 1⟩, ⟨.del, 1⟩] = [⟨.del, 2⟩] := by decide
  dsimp only
  rw [merged]
  constructor <;> simp [nmMdFromCigar, cigarEnd, queryConsumption, refConsumption, runConsumption,
    CigarKind.queryStep, CigarKind.refStep, tagEvents, tagDeletion, countNm, TagEvent.nmContribution,
    mdTag, MdTag.serialize, mdChars, decimalZero]
  all_goals rfl

end KiraAligner
