import KiraAligner.MdNm

namespace KiraAligner

/-- Counts ordered pairs consisting of a match column followed by an indel base. -/
def normalizationWeight : List CigarKind → Nat
  | [] => 0
  | .matchCol :: rest => unitConsumption indelUnit rest + normalizationWeight rest
  | _ :: rest => normalizationWeight rest

private def splitRun (kind : CigarKind) : List CigarKind → List CigarKind × List CigarKind
  | [] => ([], [])
  | first :: rest =>
    if first = kind then
      let (run, suffix) := splitRun kind rest
      (first :: run, suffix)
    else ([], first :: rest)

private theorem splitRun_append (kind : CigarKind) (units : List CigarKind) :
    (splitRun kind units).1 ++ (splitRun kind units).2 = units := by
  induction units with
  | nil => rfl
  | cons first rest ih =>
    by_cases same : first = kind
    · simpa [splitRun, same] using congrArg (List.cons first) ih
    · simp [splitRun, same]

private theorem splitRun_kind (kind : CigarKind) (units : List CigarKind) (op : CigarKind)
    (h : op ∈ (splitRun kind units).1) : op = kind := by
  induction units with
  | nil => simp [splitRun] at h
  | cons first rest ih =>
    by_cases same : first = kind
    · simp only [splitRun, same, if_true, List.mem_cons] at h
      exact h.elim id ih
    · simp [splitRun, same] at h

private theorem splitRun_replicate (kind : CigarKind) (units : List CigarKind) :
    (splitRun kind units).1 = List.replicate (splitRun kind units).1.length kind := by
  induction units with
  | nil => rfl
  | cons first rest ih =>
    by_cases same : first = kind
    · simpa only [splitRun, same, if_true, List.length_cons, List.replicate_succ] using
        congrArg (List.cons kind) ih
    · simp [splitRun, same]

private def canShift (query reference : DNA) (pos : Cursor) (gap : CigarKind) (len : Nat) : Bool :=
  match reference[pos.ref]?, query[pos.query]? with
  | some previousRef, some previousQuery =>
    isUpperCanonical previousRef && previousRef == previousQuery &&
      (match gap with
       | .ins => query[pos.query + len]? == some previousRef
       | .del => reference[pos.ref + len]? == some previousRef
       | _ => false)
  | _, _ => false

private def shiftHere (query reference : DNA) (pos : Cursor) (kind : CigarKind)
    (tail : List CigarKind) : Option (List CigarKind) :=
  match kind, tail with
  | .matchCol, gap :: _ =>
    let (run, suffix) := splitRun gap tail
    if canShift query reference pos gap run.length then some (run ++ kind :: suffix) else none
  | _, _ => none

private theorem canShift_is_gap (query reference : DNA) (pos : Cursor)
    (kind : CigarKind) (len : Nat) (can : canShift query reference pos kind len = true) :
    indelUnit kind = 1 := by
  cases kind <;> try rfl
  all_goals
    cases hRef : reference[pos.ref]? <;> cases hQuery : query[pos.query]? <;>
      simp [canShift, hRef, hQuery] at can

private theorem canShift_flanks_exact (isMatch : UInt8 → UInt8 → Bool)
    (self : ∀ b, isUpperCanonical b = true → isMatch b b = true)
    (query reference : DNA) (pos : Cursor) (gap : CigarKind) (len : Nat)
    (can : canShift query reference pos gap len = true) :
    errorAt isMatch query reference pos .matchCol = false ∧
    errorAt isMatch query reference (unitsEnd pos (List.replicate len gap)) .matchCol = false := by
  have isGap := canShift_is_gap query reference pos gap len can
  cases hRef : reference[pos.ref]? with
  | none => simp [canShift, hRef] at can
  | some r =>
    cases hQuery : query[pos.query]? with
    | none => simp [canShift, hRef, hQuery] at can
    | some q =>
      simp only [canShift, hRef, hQuery, Bool.and_eq_true, beq_iff_eq] at can
      rcases can with ⟨⟨canonical, equal⟩, after⟩
      subst q
      have equalBase := self r canonical
      refine ⟨by simp [errorAt, hQuery, hRef, equalBase], ?_⟩
      cases gap <;> simp [indelUnit] at isGap
      all_goals
        simp only [beq_iff_eq] at after
        simp [unitsEnd, unitConsumption_replicate, CigarKind.queryStep, CigarKind.refStep,
          errorAt, hQuery, hRef, equalBase, after]

private theorem gapRun_has_no_substitutions (isMatch : UInt8 → UInt8 → Bool)
    (query reference : DNA) (pos : Cursor) (gap : CigarKind) (len : Nat) (isGap : indelUnit gap = 1) :
    substitutionErrors isMatch query reference pos (List.replicate len gap) = 0 := by
  have noError (p : Cursor) : errorAt isMatch query reference p gap = false := by
    cases gap <;> simp_all [indelUnit, errorAt]
  induction len generalizing pos with
  | zero => rfl
  | succ len ih => simp [List.replicate_succ, substitutionErrors_cons, noError, ih]

private theorem shiftingGap_preserves_errors (isMatch : UInt8 → UInt8 → Bool)
    (self : ∀ b, isUpperCanonical b = true → isMatch b b = true)
    (query reference : DNA) (pos : Cursor) (gap : CigarKind) (len : Nat) (suffix : List CigarKind)
    (can : canShift query reference pos gap len = true) :
    substitutionErrors isMatch query reference pos (List.replicate len gap ++ .matchCol :: suffix) =
      substitutionErrors isMatch query reference pos (.matchCol :: List.replicate len gap ++ suffix) := by
  let run := List.replicate len gap
  have noErrors := gapRun_has_no_substitutions isMatch query reference
  have isGap := canShift_is_gap query reference pos gap len can
  have flanks := canShift_flanks_exact isMatch self query reference pos gap len can
  have afterNoError : substitutionErrors isMatch query reference pos (run ++ [.matchCol]) = 0 := by
    rw [substitutionErrors_append, noErrors pos gap len isGap]
    simp [run, flanks.2, substitutionErrors, replayUnits]
  have beforeNoError : substitutionErrors isMatch query reference pos (.matchCol :: run) = 0 := by
    simp [substitutionErrors_cons, flanks.1, run, noErrors _ gap len isGap]
  have sameEnd : unitsEnd pos (run ++ [.matchCol]) = unitsEnd pos (.matchCol :: run) := by
    simp [unitsEnd, unitConsumption_append, unitConsumption, Nat.add_comm]
  change substitutionErrors isMatch query reference pos (run ++ .matchCol :: suffix) =
    substitutionErrors isMatch query reference pos (.matchCol :: run ++ suffix)
  rw [show run ++ .matchCol :: suffix = (run ++ [.matchCol]) ++ suffix by simp [List.append_assoc]]
  change substitutionErrors isMatch query reference pos ((run ++ [.matchCol]) ++ suffix) =
    substitutionErrors isMatch query reference pos ((.matchCol :: run) ++ suffix)
  conv => lhs; rw [substitutionErrors_append]
  conv => rhs; rw [substitutionErrors_append]
  rw [afterNoError, beforeNoError, sameEnd]

private theorem shiftHere_preserves_errors (isMatch : UInt8 → UInt8 → Bool)
    (self : ∀ b, isUpperCanonical b = true → isMatch b b = true)
    (query reference : DNA) (pos : Cursor) (kind : CigarKind) (tail shifted : List CigarKind)
    (h : shiftHere query reference pos kind tail = some shifted) :
    substitutionErrors isMatch query reference pos shifted =
      substitutionErrors isMatch query reference pos (kind :: tail) := by
  cases kind <;> cases tail <;> simp [shiftHere] at h
  rename_i gap tail
  rcases h with ⟨can, rfl⟩
  let run := (splitRun gap (gap :: tail)).1
  let suffix := (splitRun gap (gap :: tail)).2
  have partition : run ++ suffix = gap :: tail := splitRun_append gap (gap :: tail)
  have encoded : run = List.replicate run.length gap := splitRun_replicate gap (gap :: tail)
  have step := shiftingGap_preserves_errors isMatch self query reference pos gap run.length suffix can
  change substitutionErrors isMatch query reference pos (run ++ .matchCol :: suffix) =
    substitutionErrors isMatch query reference pos (.matchCol :: gap :: tail)
  conv => rhs; arg 5; arg 2; rw [← partition]
  rwa [← encoded] at step

private theorem weight_append_nonmatch_prefix (leader suffix : List CigarKind)
    (h : ∀ kind ∈ leader, kind ≠ .matchCol) :
    normalizationWeight (leader ++ suffix) = normalizationWeight suffix := by
  induction leader with
  | nil => rfl
  | cons kind rest ih =>
    have head : kind ≠ .matchCol := h kind (by simp)
    have tail : ∀ op ∈ rest, op ≠ .matchCol := fun op inside => h op (by simp [inside])
    cases kind <;> simp_all [normalizationWeight]

private theorem shiftHere_decreases (query reference : DNA) (pos : Cursor)
    (kind : CigarKind) (tail shifted : List CigarKind)
    (h : shiftHere query reference pos kind tail = some shifted) :
    normalizationWeight shifted < normalizationWeight (kind :: tail) := by
  cases kind <;> cases tail <;> simp [shiftHere] at h
  rename_i gap tail
  rcases h with ⟨can, rfl⟩
  let run := (splitRun gap (gap :: tail)).1
  let suffix := (splitRun gap (gap :: tail)).2
  have partition : run ++ suffix = gap :: tail := splitRun_append gap (gap :: tail)
  have isGap : indelUnit gap = 1 := canShift_is_gap _ _ _ _ _ can
  have gapCount : 0 < unitConsumption indelUnit run := by
    simp [run, splitRun, unitConsumption, isGap]
    omega
  have runHasNoMatch : ∀ op ∈ run, op ≠ .matchCol := by
    intro op member equal
    have equalGap := (splitRun_kind gap (gap :: tail) op member).symm.trans equal
    simp [equalGap, indelUnit] at isGap
  have after : normalizationWeight (run ++ .matchCol :: suffix) =
      unitConsumption indelUnit suffix + normalizationWeight suffix := by
    rw [weight_append_nonmatch_prefix _ _ runHasNoMatch, normalizationWeight]
  have before : normalizationWeight (.matchCol :: gap :: tail) =
      unitConsumption indelUnit run + unitConsumption indelUnit suffix + normalizationWeight suffix := by
    change normalizationWeight (.matchCol :: (gap :: tail)) = _
    conv => lhs; arg 1; arg 2; rw [← partition]
    rw [normalizationWeight, weight_append_nonmatch_prefix _ _ runHasNoMatch, unitConsumption_append]
  change normalizationWeight (run ++ .matchCol :: suffix) < _
  rw [after, before]
  omega

private theorem shiftHere_preserves_consumption (query reference : DNA) (pos : Cursor)
    (kind : CigarKind) (tail shifted : List CigarKind) (step : CigarKind → Nat)
    (h : shiftHere query reference pos kind tail = some shifted) :
    unitConsumption step shifted = unitConsumption step (kind :: tail) := by
  cases kind <;> cases tail <;> simp [shiftHere] at h
  rename_i gap tail
  rcases h with ⟨_, rfl⟩
  have partition := splitRun_append gap (gap :: tail)
  conv => rhs; arg 2; rw [← partition]
  simp only [unitConsumption_append, unitConsumption]
  omega

private def shiftCandidate (query reference : DNA) (pos : Cursor) :
    List CigarKind → Option (List CigarKind)
  | [] => none
  | kind :: rest =>
    match shiftHere query reference pos kind rest with
    | some shifted => some shifted
    | none => (shiftCandidate query reference (pos.advance kind) rest).map (kind :: ·)

private theorem shiftCandidate_preserves_consumption (query reference : DNA) (pos : Cursor)
    (units shifted : List CigarKind) (step : CigarKind → Nat)
    (h : shiftCandidate query reference pos units = some shifted) :
    unitConsumption step shifted = unitConsumption step units := by
  induction units generalizing pos shifted with
  | nil => simp [shiftCandidate] at h
  | cons kind rest ih =>
    cases localStep : shiftHere query reference pos kind rest with
    | none =>
      cases later : shiftCandidate query reference (pos.advance kind) rest with
      | none => simp [shiftCandidate, localStep, later] at h
      | some laterPath =>
        simp [shiftCandidate, localStep, later] at h
        subst shifted
        simp [unitConsumption, ih _ _ later]
    | some here =>
      simp [shiftCandidate, localStep] at h
      subst shifted
      exact shiftHere_preserves_consumption query reference pos kind rest here step localStep

private theorem shiftCandidate_decreases (query reference : DNA) (pos : Cursor)
    (units shifted : List CigarKind)
    (h : shiftCandidate query reference pos units = some shifted) :
    normalizationWeight shifted < normalizationWeight units := by
  induction units generalizing pos shifted with
  | nil => simp [shiftCandidate] at h
  | cons kind rest ih =>
    cases localStep : shiftHere query reference pos kind rest with
    | none =>
      cases later : shiftCandidate query reference (pos.advance kind) rest with
      | none => simp [shiftCandidate, localStep, later] at h
      | some suffix =>
        simp [shiftCandidate, localStep, later] at h
        subst shifted
        have shrinks := ih _ _ later
        have sameCount := shiftCandidate_preserves_consumption query reference (pos.advance kind)
          rest suffix indelUnit later
        cases kind <;> simp [normalizationWeight, shrinks, sameCount]
    | some here =>
      simp [shiftCandidate, localStep] at h
      subst shifted
      exact shiftHere_decreases query reference pos kind rest here localStep

private theorem shiftCandidate_preserves_errors (isMatch : UInt8 → UInt8 → Bool)
    (self : ∀ b, isUpperCanonical b = true → isMatch b b = true)
    (query reference : DNA) (pos : Cursor) (units shifted : List CigarKind)
    (h : shiftCandidate query reference pos units = some shifted) :
    substitutionErrors isMatch query reference pos shifted =
      substitutionErrors isMatch query reference pos units := by
  induction units generalizing pos shifted with
  | nil => simp [shiftCandidate] at h
  | cons kind rest ih =>
    cases localStep : shiftHere query reference pos kind rest with
    | none =>
      cases later : shiftCandidate query reference (pos.advance kind) rest with
      | none => simp [shiftCandidate, localStep, later] at h
      | some suffix =>
        simp [shiftCandidate, localStep, later] at h
        subst shifted
        simp [substitutionErrors_cons, ih _ _ later]
    | some here =>
      simp [shiftCandidate, localStep] at h
      subst shifted
      exact shiftHere_preserves_errors isMatch self query reference pos kind rest here localStep

private def rawErrors := substitutionErrors (fun q r => q == r)
private def nmErrors := substitutionErrors nmMatches

/-- The leftmost permitted shift rotates an indel over an exactly matching canonical flank. -/
def normalizationStep (query reference : DNA) (start : Cursor) (units : List CigarKind) :
    Option (List CigarKind) := shiftCandidate query reference start units

private theorem normalizationStep_spec (query reference : DNA) (start : Cursor)
    (units shifted : List CigarKind) (h : normalizationStep query reference start units = some shifted) :
    normalizationWeight shifted < normalizationWeight units ∧
    rawErrors query reference start shifted = rawErrors query reference start units ∧
    nmErrors query reference start shifted = nmErrors query reference start units ∧
    ∀ step, unitConsumption step shifted = unitConsumption step units := by
  exact ⟨shiftCandidate_decreases query reference start units shifted h,
    shiftCandidate_preserves_errors (· == ·) (by intro b _; simp) query reference start units shifted h,
    shiftCandidate_preserves_errors nmMatches nmMatches_self_of_upperCanonical query reference start units shifted h,
    fun step => shiftCandidate_preserves_consumption query reference start units shifted step h⟩

theorem normalize_terminates (query reference : DNA) (start : Cursor) (units shifted : List CigarKind)
    (h : normalizationStep query reference start units = some shifted) :
    normalizationWeight shifted < normalizationWeight units :=
  (normalizationStep_spec query reference start units shifted h).1

def normalizeUnits (query reference : DNA) (start : Cursor) (units : List CigarKind) : List CigarKind :=
  match _h : normalizationStep query reference start units with
  | none => units
  | some shifted => normalizeUnits query reference start shifted
termination_by normalizationWeight units
decreasing_by exact normalize_terminates query reference start units shifted _h

/-- Leftmost means no permitted rotation of an indel block across its preceding M column. -/
theorem normalize_leftmost (query reference : DNA) (start : Cursor) (units : List CigarKind) :
    normalizationStep query reference start (normalizeUnits query reference start units) = none := by
  rw [normalizeUnits]
  split
  next h => exact h
  next shifted h => exact normalize_leftmost query reference start shifted
termination_by normalizationWeight units
decreasing_by
  apply normalize_terminates query reference start units
  assumption

/-- A match followed by a rotatable indel run at a particular cursor. -/
def rotationAvailable (query reference : DNA) (pos : Cursor) (kind : CigarKind)
    (tail : List CigarKind) : Bool := (shiftHere query reference pos kind tail).isSome

/-- Each successful scan replaces the first rotatable block, ordered by column index. -/
theorem normalizationStep_first_rotation (query reference : DNA) (start : Cursor)
    (units shifted : List CigarKind) (h : normalizationStep query reference start units = some shifted) :
    ∃ leader kind tail rotated,
      units = leader ++ kind :: tail ∧ shifted = leader ++ rotated ∧
        rotationAvailable query reference (unitsEnd start leader) kind tail = true ∧
        ∀ earlier op suffix, units = earlier ++ op :: suffix → earlier.length < leader.length →
          rotationAvailable query reference (unitsEnd start earlier) op suffix = false := by
  induction units generalizing start shifted with
  | nil => simp [normalizationStep, shiftCandidate] at h
  | cons head rest ih =>
    cases first : shiftHere query reference start head rest with
    | some rotated =>
      have result : rotated = shifted := by simpa [normalizationStep, shiftCandidate, first] using h
      exact ⟨[], head, rest, rotated, rfl, result.symm,
        by simp [rotationAvailable, unitsEnd, unitConsumption, first],
        by intro _ _ _ _ earlier; simp at earlier⟩
    | none =>
      cases later : shiftCandidate query reference (start.advance head) rest with
      | none => simp [normalizationStep, shiftCandidate, first, later] at h
      | some replacement =>
        have result : head :: replacement = shifted := by
          simpa [normalizationStep, shiftCandidate, first, later] using h
        obtain ⟨leader, kind, tail, rotated, source, target, available, minimal⟩ :=
          ih (start.advance head) replacement later
        refine ⟨head :: leader, kind, tail, rotated, ?_, ?_, ?_, ?_⟩
        · simp only [List.cons_append, List.cons.injEq, true_and]
          exact source
        · rw [← result, target, List.cons_append]
        · rwa [unitsEnd_cons]
        · intro earlier op suffix position before
          cases earlier with
          | nil =>
            rcases List.cons.inj position with ⟨rfl, rfl⟩
            simp [rotationAvailable, unitsEnd, unitConsumption, first]
          | cons earlierHead earlierTail =>
            simp only [List.cons_append, List.cons.injEq] at position
            rcases position with ⟨rfl, restPosition⟩
            rw [unitsEnd_cons]
            exact minimal earlierTail op suffix restPosition (by simpa using before)

private theorem noRotation_of_noShift (query reference : DNA) (start : Cursor)
    (leader : List CigarKind) (kind : CigarKind) (tail : List CigarKind)
    (h : shiftCandidate query reference start (leader ++ kind :: tail) = none) :
    rotationAvailable query reference (unitsEnd start leader) kind tail = false := by
  induction leader generalizing start with
  | nil =>
    cases localStep : shiftHere query reference start kind tail <;>
      simp [shiftCandidate, localStep] at h <;> simp [rotationAvailable, unitsEnd, unitConsumption, localStep]
  | cons head rest ih =>
    cases first : shiftHere query reference start head (rest ++ kind :: tail) with
    | some changed => simp [shiftCandidate, first] at h
    | none =>
      have later : shiftCandidate query reference (start.advance head) (rest ++ kind :: tail) = none := by
        cases result : shiftCandidate query reference (start.advance head) (rest ++ kind :: tail) <;>
          simp [shiftCandidate, first, result] at h ⊢
      rw [unitsEnd_cons]
      exact ih (start.advance head) later

theorem normalize_no_local_rotation (query reference : DNA) (start : Cursor)
    (units leader : List CigarKind) (kind : CigarKind) (tail : List CigarKind)
    (h : normalizeUnits query reference start units = leader ++ kind :: tail) :
    rotationAvailable query reference (unitsEnd start leader) kind tail = false := by
  have fixed := normalize_leftmost query reference start units
  rw [h] at fixed
  exact noRotation_of_noShift query reference start leader kind tail fixed

theorem normalizeUnits_preserves_consumption (query reference : DNA) (start : Cursor)
    (units : List CigarKind) (step : CigarKind → Nat) :
    unitConsumption step (normalizeUnits query reference start units) = unitConsumption step units := by
  rw [normalizeUnits]
  split
  next => rfl
  next shifted h =>
    rw [normalizeUnits_preserves_consumption query reference start shifted step]
    exact (normalizationStep_spec query reference start units shifted h).2.2.2 step
termination_by normalizationWeight units
decreasing_by
  apply normalize_terminates query reference start units
  assumption

def normalizeIndels (query reference : DNA) (refStart : Nat) (cigar : Cigar) : Cigar :=
  encodeCigar (normalizeUnits query reference ⟨0, refStart⟩ (expandCigar cigar))

theorem normalize_idempotent (query reference : DNA) (refStart : Nat) (cigar : Cigar) :
    normalizeIndels query reference refStart (normalizeIndels query reference refStart cigar) =
      normalizeIndels query reference refStart cigar := by
  simp only [normalizeIndels, expandCigar_encodeCigar]
  conv => lhs; arg 1; rw [normalizeUnits]
  rw [normalize_leftmost]

theorem normalize_preserves_query_span (query reference : DNA) (refStart : Nat) (cigar : Cigar) :
    queryConsumption (normalizeIndels query reference refStart cigar) = queryConsumption cigar := by
  simp [normalizeIndels, queryConsumption, ← runConsumption_expandCigar, normalizeUnits_preserves_consumption]

theorem normalize_preserves_ref_span (query reference : DNA) (refStart : Nat) (cigar : Cigar) :
    refConsumption (normalizeIndels query reference refStart cigar) = refConsumption cigar := by
  simp [normalizeIndels, refConsumption, ← runConsumption_expandCigar, normalizeUnits_preserves_consumption]

theorem normalize_preserves_alignment_end (query reference : DNA) (refStart : Nat) (cigar : Cigar) :
    cigarEnd ⟨0, refStart⟩ (normalizeIndels query reference refStart cigar) = cigarEnd ⟨0, refStart⟩ cigar := by
  simp [cigarEnd, normalize_preserves_query_span, normalize_preserves_ref_span]

theorem normalize_preserves_indel_base_count (query reference : DNA) (refStart : Nat) (cigar : Cigar) :
    unitConsumption indelUnit (expandCigar (normalizeIndels query reference refStart cigar)) =
      unitConsumption indelUnit (expandCigar cigar) := by
  simp [normalizeIndels, normalizeUnits_preserves_consumption]

private theorem normalizeUnits_preserves_errors (query reference : DNA) (start : Cursor)
    (units : List CigarKind) :
    rawErrors query reference start (normalizeUnits query reference start units) =
      rawErrors query reference start units ∧
    nmErrors query reference start (normalizeUnits query reference start units) =
      nmErrors query reference start units := by
  rw [normalizeUnits]
  split
  next => exact ⟨rfl, rfl⟩
  next shifted h =>
    have recursive := normalizeUnits_preserves_errors query reference start shifted
    have localStep := normalizationStep_spec query reference start units shifted h
    exact ⟨recursive.1.trans localStep.2.1, recursive.2.trans localStep.2.2.1⟩
termination_by normalizationWeight units
decreasing_by
  apply normalize_terminates query reference start units
  assumption

theorem normalize_preserves_mismatch_count (query reference : DNA) (refStart : Nat) (cigar : Cigar) :
    substitutionErrors (· == ·) query reference ⟨0, refStart⟩
      (expandCigar (normalizeIndels query reference refStart cigar)) =
    substitutionErrors (· == ·) query reference ⟨0, refStart⟩ (expandCigar cigar) := by
  simpa only [normalizeIndels, expandCigar_encodeCigar, rawErrors] using
    (normalizeUnits_preserves_errors query reference ⟨0, refStart⟩ (expandCigar cigar)).1

theorem normalize_preserves_nm (query reference : DNA) (refStart : Nat) (cigar : Cigar) :
    (nmMdFromCigar query reference 0 refStart (normalizeIndels query reference refStart cigar)).map Prod.fst =
      (nmMdFromCigar query reference 0 refStart cigar).map Prod.fst := by
  have errors : substitutionErrors nmMatches query reference ⟨0, refStart⟩
        (expandCigar (normalizeIndels query reference refStart cigar)) =
      substitutionErrors nmMatches query reference ⟨0, refStart⟩ (expandCigar cigar) := by
    simpa only [normalizeIndels, expandCigar_encodeCigar, nmErrors] using
      (normalizeUnits_preserves_errors query reference ⟨0, refStart⟩ (expandCigar cigar)).2
  simp [nmMdFromCigar_first, normalize_preserves_alignment_end, replayNm, errors,
    normalize_preserves_indel_base_count]

/-- Merging two gap runs of fixed total length raises the replayed affine score by one opening cost. -/
theorem merge_gap_runs_increases_score (score openCost extensions : Int) :
    score - (openCost + extensions) = (score - (openCost + openCost + extensions)) + openCost := by
  omega

end KiraAligner
