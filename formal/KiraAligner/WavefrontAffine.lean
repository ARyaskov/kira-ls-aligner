import KiraAligner.Wavefront
import KiraAligner.Traceback

namespace KiraAligner
namespace Wavefront

def affineCosts (cfg : AffineConfig) : Costs :=
  ⟨(cfg.matchReward + cfg.mismatchPenalty).toNat, cfg.gapOpen.toNat,
    (cfg.matchReward + cfg.gapExtend).toNat, cfg.gapExtend.toNat⟩

theorem scored_is_affineCosts {cfg : AffineConfig} (valid : cfg.admissible) :
    Costs.scored cfg = some (affineCosts cfg) := by
  unfold Costs.scored
  split
  · rfl
  · rename_i invalid
    exact (invalid valid).elim

theorem affineCosts_positive {cfg : AffineConfig} (valid : cfg.admissible) :
    (affineCosts cfg).positive := by
  obtain ⟨a, b, _, e⟩ := valid
  unfold Costs.positive affineCosts
  dsimp
  omega

def stateVertex {q r : Nat} (s : DP.Position q r) : Vertex :=
  ⟨s.query.val, s.reference.val, s.previous⟩

private theorem compare_bases {query reference : Array UInt8} {trace : Trace}
    {cfg : AffineConfig} {ep : ReferenceEndpoints}
    {s : DP.State (DP.referenceProblem query reference cfg ep)}
    (fields : trace.current = stateVertex s) (fits : trace.canMove query reference .diagonal = true) :
    trace.exact query reference = true ↔
      query[s.query.val]? = reference[s.reference.val]? := by
  simp [Trace.exact, fits, fields, stateVertex]

private theorem advance_position {query reference : Array UInt8}
    {cfg : AffineConfig} {ep : ReferenceEndpoints}
    {s t : DP.State (DP.referenceProblem query reference cfg ep)}
    {trace : Trace} {op : AlignStep} {weight : Int}
    (fields : trace.current = stateVertex s)
    (step : DP.transition (DP.referenceProblem query reference cfg ep) s op = some (t, weight)) :
    (trace.move op).current = stateVertex t := by
  obtain ⟨q, r, previous, _⟩ := DP.transition_coordinates _ _ _ _ _ step
  simp [Trace.move, fields, stateVertex, q, r, previous]

private theorem transition_fits {query reference : Array UInt8}
    {cfg : AffineConfig} {ep : ReferenceEndpoints}
    {s t : DP.State (DP.referenceProblem query reference cfg ep)}
    {trace : Trace} {op : AlignStep} {weight : Int}
    (fields : trace.current = stateVertex s)
    (step : DP.transition (DP.referenceProblem query reference cfg ep) s op = some (t, weight)) :
    trace.canMove query reference op = true := by
  obtain ⟨q, r, _, _⟩ := DP.transition_coordinates _ _ _ _ _ step
  have qb := t.query.isLt
  have rb := t.reference.isLt
  change t.query.val < query.size + 1 at qb
  change t.reference.val < reference.size + 1 at rb
  simp only [Trace.canMove, fields, stateVertex, decide_eq_true_eq]
  omega

private theorem loss_for_move {query reference : Array UInt8} {cfg : AffineConfig}
    {ep : ReferenceEndpoints} {s t : DP.State (DP.referenceProblem query reference cfg ep)}
    {trace : Trace} {op : AlignStep} {weight : Int} {oldLoss : Nat}
    (valid : cfg.admissible) (fields : trace.current = stateVertex s)
    (edge : DP.transition (DP.referenceProblem query reference cfg ep) s op = some (t, weight))
    (reached : Reachable query reference (affineCosts cfg) ep oldLoss trace) :
    ∃ added,
      Reachable query reference (affineCosts cfg) ep (oldLoss + added) (trace.move op) ∧
      (added : Int) = cfg.matchReward * op.queryDelta - weight := by
  have fits := transition_fits fields edge
  have weightEq := (DP.transition_coordinates _ _ _ _ _ edge).2.2.2
  have charge (source : Source) (opEq : source.operation = op)
      (permits : paidAllowed query reference source trace = true) :
      Reachable query reference (affineCosts cfg) ep
        (oldLoss + (affineCosts cfg).delay source) (trace.move op) := by
    exact .paid oldLoss source trace _ reached (by simp [paidStep, permits, opEq])
  obtain ⟨a, b, o, e⟩ := valid
  subst weight
  cases op with
  | diagonal =>
    by_cases same : query[s.query.val]? = reference[s.reference.val]?
    · have matched := (compare_bases fields fits).mpr same
      exact ⟨0, .same oldLoss trace reached matched, by simp [AlignStep.queryDelta, DP.stepWeight,
        DP.referenceProblem, same]⟩
    · have differs : trace.exact query reference = false :=
        Bool.eq_false_iff.mpr (fun h => same ((compare_bases fields fits).mp h))
      refine ⟨_, charge .mismatch rfl (by simp [paidAllowed, Source.operation, fits, differs]), ?_⟩
      simp only [Costs.delay, affineCosts, AlignStep.queryDelta, Int.natCast_one, Int.mul_one,
        DP.stepWeight, DP.referenceProblem, same, if_false]
      omega
  | insertion =>
    by_cases continuing : s.previous = .insertion
    · refine ⟨_, charge .insExtend rfl (by
        simp [paidAllowed, Source.operation, fits, fields, stateVertex, continuing]), ?_⟩
      simp only [Costs.delay, affineCosts, AlignStep.queryDelta, Int.natCast_one, Int.mul_one,
        DP.stepWeight, DP.referenceProblem, DP.gapCost, continuing, if_true]
      omega
    · refine ⟨_, charge .insOpen rfl (by
        simp [paidAllowed, Source.operation, fits, fields, stateVertex, continuing]), ?_⟩
      simp only [Costs.delay, affineCosts, AlignStep.queryDelta, Int.natCast_one, Int.mul_one,
        DP.stepWeight, DP.referenceProblem, DP.gapCost, continuing, if_false, Int.natCast_add]
      omega
  | deletion =>
    by_cases continuing : s.previous = .deletion
    · refine ⟨_, charge .delExtend rfl (by
        simp [paidAllowed, Source.operation, fits, fields, stateVertex, continuing]), ?_⟩
      simp only [Costs.delay, affineCosts, AlignStep.queryDelta, Int.natCast_zero, Int.mul_zero,
        DP.stepWeight, DP.referenceProblem, DP.gapCost, continuing, if_true]
      omega
    · refine ⟨_, charge .delOpen rfl (by
        simp [paidAllowed, Source.operation, fits, fields, stateVertex, continuing]), ?_⟩
      simp only [Costs.delay, affineCosts, AlignStep.queryDelta, Int.natCast_zero, Int.mul_zero,
        DP.stepWeight, DP.referenceProblem, DP.gapCost, continuing, if_false, Int.natCast_add]
      omega

theorem admissible_path_reaches_wavefront {query reference : Array UInt8} {cfg : AffineConfig}
    {ep : ReferenceEndpoints} {s : DP.State (DP.referenceProblem query reference cfg ep)}
    {suffix : DP.Suffix} {trace : Trace} {oldLoss : Nat}
    (valid : cfg.admissible)
    (admissible : DP.Admissible (DP.referenceProblem query reference cfg ep) s suffix)
    (fields : trace.current = stateVertex s)
    (reached : Reachable query reference (affineCosts cfg) ep oldLoss trace) :
    ∃ added dest, Reachable query reference (affineCosts cfg) ep (oldLoss + added) dest ∧
      dest.current.query = suffix.queryEnd ∧ dest.current.reference = suffix.refEnd ∧
      dest.referenceStart = trace.referenceStart ∧
      dest.reversePath = suffix.path.reverse ++ trace.reversePath ∧
      (added : Int) = cfg.matchReward * pathQuerySpan suffix.path - suffix.score := by
  induction admissible generalizing trace oldLoss with
  | finish s stop =>
    exact ⟨0, trace, reached, by simp [fields, stateVertex, DP.Suffix.empty],
      by simp [fields, stateVertex, DP.Suffix.empty], rfl, rfl,
      by simp [DP.Suffix.empty, pathQuerySpan]⟩
  | advance s t op weight suffix step _ ih =>
    obtain ⟨first, next, firstLoss⟩ := loss_for_move valid fields step reached
    obtain ⟨rest, dest, reach, q, r, start, path, total⟩ := ih (advance_position fields step) next
    refine ⟨first + rest, dest, by simpa only [Nat.add_assoc] using reach, q, r, start, ?_, ?_⟩
    · simp [DP.Suffix.prepend, path, Trace.move, List.append_assoc]
    · simp only [DP.Suffix.prepend, pathQuerySpan, List.map_cons, List.sum_cons,
        Int.natCast_add, Int.mul_add]
      unfold pathQuerySpan at total
      omega

private theorem transition_of_fit {query reference : Array UInt8}
    {cfg : AffineConfig} {ep : ReferenceEndpoints}
    {s : DP.State (DP.referenceProblem query reference cfg ep)}
    {trace : Trace} {op : AlignStep}
    (fields : trace.current = stateVertex s) (fits : trace.canMove query reference op = true) :
    ∃ t, DP.transition (DP.referenceProblem query reference cfg ep) s op =
      some (t, DP.stepWeight (DP.referenceProblem query reference cfg ep) s op) := by
  simp only [Trace.canMove, fields, stateVertex, decide_eq_true_eq] at fits
  have q : s.query.val + op.queryDelta < query.size + 1 := by omega
  have r : s.reference.val + op.refDelta < reference.size + 1 := by omega
  exact ⟨⟨⟨_, q⟩, ⟨_, r⟩, op⟩, by
    simp [DP.transition, DP.referenceProblem, q, r]⟩

private theorem source_weight {query reference : Array UInt8} {cfg : AffineConfig}
    {ep : ReferenceEndpoints} {s : DP.State (DP.referenceProblem query reference cfg ep)}
    {trace : Trace} {source : Source} (valid : cfg.admissible)
    (fields : trace.current = stateVertex s)
    (permitted : paidAllowed query reference source trace = true) :
    ((affineCosts cfg).delay source : Int) =
      cfg.matchReward * source.operation.queryDelta -
        DP.stepWeight (DP.referenceProblem query reference cfg ep) s source.operation := by
  obtain ⟨a, b, o, e⟩ := valid
  cases source with
  | mismatch =>
    simp only [paidAllowed, Source.operation, Bool.and_eq_true] at permitted
    have mismatch : query[s.query.val]? ≠ reference[s.reference.val]? := by
      intro same
      have matched := (compare_bases fields permitted.1).mpr same
      simp [matched] at permitted
    simp only [Costs.delay, affineCosts, Source.operation, AlignStep.queryDelta, Int.natCast_one,
      Int.mul_one, DP.stepWeight, DP.referenceProblem, mismatch, if_false]
    omega
  | insOpen =>
    have different : s.previous ≠ .insertion := by
      simp only [paidAllowed, Source.operation, fields, stateVertex, Bool.and_eq_true, decide_eq_true_eq]
        at permitted
      exact permitted.2
    simp only [Costs.delay, affineCosts, Source.operation, AlignStep.queryDelta, Int.natCast_one,
      Int.mul_one, DP.stepWeight, DP.referenceProblem, DP.gapCost, different, if_false, Int.natCast_add]
    omega
  | insExtend =>
    have same : s.previous = .insertion := by
      simp only [paidAllowed, Source.operation, fields, stateVertex, Bool.and_eq_true, decide_eq_true_eq]
        at permitted
      exact permitted.2
    simp only [Costs.delay, affineCosts, Source.operation, AlignStep.queryDelta, Int.natCast_one,
      Int.mul_one, DP.stepWeight, DP.referenceProblem, DP.gapCost, same, if_true]
    omega
  | delOpen =>
    have different : s.previous ≠ .deletion := by
      simp only [paidAllowed, Source.operation, fields, stateVertex, Bool.and_eq_true, decide_eq_true_eq]
        at permitted
      exact permitted.2
    simp only [Costs.delay, affineCosts, Source.operation, AlignStep.queryDelta, Int.natCast_zero,
      Int.mul_zero, DP.stepWeight, DP.referenceProblem, DP.gapCost, different, if_false,
      Int.natCast_add]
    omega
  | delExtend =>
    have same : s.previous = .deletion := by
      simp only [paidAllowed, Source.operation, fields, stateVertex, Bool.and_eq_true, decide_eq_true_eq]
        at permitted
      exact permitted.2
    simp only [Costs.delay, affineCosts, Source.operation, AlignStep.queryDelta, Int.natCast_zero,
      Int.mul_zero, DP.stepWeight, DP.referenceProblem, DP.gapCost, same, if_true]
    omega

def WalkWitness (query reference : Array UInt8) (cfg : AffineConfig)
    (ep : ReferenceEndpoints) (loss : Nat) (trace : Trace) : Prop :=
  let p := DP.referenceProblem query reference cfg ep
  ∃ start ∈ DP.referenceStarts query reference cfg ep, ∃ terminal score,
    trace.referenceStart = start.reference.val ∧ trace.current = stateVertex terminal ∧
    DP.walk p start trace.reversePath.reverse = some (terminal, score) ∧
    (loss : Int) = cfg.matchReward * trace.current.query - score

private theorem extend_walk_witness {query reference : Array UInt8} {cfg : AffineConfig}
    {ep : ReferenceEndpoints} {trace : Trace} {op : AlignStep} {loss added : Nat}
    (built : WalkWitness query reference cfg ep loss trace)
    (fits : trace.canMove query reference op = true)
    (charge : ∀ s : DP.State (DP.referenceProblem query reference cfg ep),
      trace.current = stateVertex s →
      (added : Int) = cfg.matchReward * op.queryDelta -
        DP.stepWeight (DP.referenceProblem query reference cfg ep) s op) :
    WalkWitness query reference cfg ep (loss + added) (trace.move op) := by
  obtain ⟨start, member, s, score, refStart, fields, walk, scoreEq⟩ := built
  obtain ⟨t, edge⟩ := transition_of_fit fields fits
  have single := show DP.walk (DP.referenceProblem query reference cfg ep) s [op] =
      some (t, DP.stepWeight (DP.referenceProblem query reference cfg ep) s op) by
    simp [DP.walk, edge]
  have appended := DP.walk_append walk single
  refine ⟨start, member, t, score + DP.stepWeight _ s op,
    refStart, advance_position fields edge, ?_, ?_⟩
  · simpa [Trace.move] using appended
  · have addedEq := charge s fields
    simp only [Int.natCast_add, Trace.move, Int.mul_add]
    omega

theorem wavefront_trace_replays {query reference : Array UInt8} {cfg : AffineConfig}
    {ep : ReferenceEndpoints} {loss : Nat} {trace : Trace}
    (valid : cfg.admissible) (reached : Reachable query reference (affineCosts cfg) ep loss trace) :
    WalkWitness query reference cfg ep loss trace := by
  induction reached with
  | start r lead =>
    have bound : r < reference.size + 1 := by
      have clamped := Nat.min_le_right ep.maxLeading (reference.size - 1)
      unfold ReferenceEndpoints.leading at lead
      omega
    let p := DP.referenceProblem query reference cfg ep
    let start : DP.State p := ⟨0, ⟨r, bound⟩, .diagonal⟩
    have member : start ∈ DP.referenceStarts query reference cfg ep := by
      apply List.mem_filterMap.mpr
      exact ⟨⟨r, bound⟩, List.mem_ofFn.mpr ⟨⟨r, bound⟩, rfl⟩, by simp [lead, start]⟩
    exact ⟨start, member, start, 0, rfl, rfl, rfl, by simp [origin]⟩
  | same loss trace before matched ih =>
    have fit : trace.canMove query reference .diagonal = true := by
      simp only [Trace.exact, Bool.and_eq_true] at matched
      exact matched.1
    have next := extend_walk_witness (added := 0) ih fit
      (fun s fields => by
        have same := (compare_bases fields fit).mp matched
        simp [AlignStep.queryDelta, DP.stepWeight, DP.referenceProblem, same])
    simpa using next
  | paid loss source trace dest before moved ih =>
    unfold paidStep at moved
    split at moved
    · rename_i accepted
      have eq := Option.some.inj moved
      subst dest
      have fit : trace.canMove query reference source.operation = true := by
        simp only [paidAllowed, Bool.and_eq_true] at accepted
        exact accepted.1
      exact extend_walk_witness ih fit
        (fun _ fields => source_weight valid fields accepted)
    · contradiction

theorem wavefront_finished_admissible {query reference : Array UInt8} {cfg : AffineConfig}
    {ep : ReferenceEndpoints} {loss : Nat} {trace : Trace}
    (valid : cfg.admissible) (reached : Reachable query reference (affineCosts cfg) ep loss trace)
    (finish : endpoint query reference ep trace = true) :
    ∃ start ∈ DP.referenceStarts query reference cfg ep, ∃ suffix,
      DP.Admissible (DP.referenceProblem query reference cfg ep) start suffix ∧
      suffix.path = trace.reversePath.reverse ∧
      (loss : Int) = cfg.matchReward * query.size - suffix.score := by
  obtain ⟨start, member, terminal, score, _, fields, walked, lossEq⟩ :=
    wavefront_trace_replays valid reached
  have stopped : DP.stop (DP.referenceProblem query reference cfg ep) terminal = true := by
    simpa [DP.stop, DP.referenceProblem, endpoint, fields, stateVertex] using finish
  have q : trace.current.query = query.size := by
    simp only [endpoint, Bool.and_eq_true, beq_iff_eq] at finish
    exact finish.1
  exact ⟨start, member, _, DP.walk_admissible walked stopped, rfl, by simpa [q] using lossEq⟩

theorem admissible_affine_path_reaches_endpoint {query reference : Array UInt8} {cfg : AffineConfig}
    {ep : ReferenceEndpoints} {s : DP.State (DP.referenceProblem query reference cfg ep)}
    {suffix : DP.Suffix} (valid : cfg.admissible)
    (start : s ∈ DP.referenceStarts query reference cfg ep)
    (path : DP.Admissible (DP.referenceProblem query reference cfg ep) s suffix) :
    ∃ loss trace, Reachable query reference (affineCosts cfg) ep loss trace ∧
      endpoint query reference ep trace = true ∧
      (loss : Int) = cfg.matchReward * query.size - suffix.score := by
  obtain ⟨r, _, selected⟩ := List.mem_filterMap.mp start
  split at selected
  · rename_i allowed
    have eq := Option.some.inj selected
    subst s
    have seed : Reachable query reference (affineCosts cfg) ep 0 (origin r.val) :=
      .start _ allowed
    obtain ⟨loss, trace, reach, q, finish, _, _, charge⟩ :=
      admissible_path_reaches_wavefront valid path rfl seed
    have legal := DP.admissible_finish_allowed path
    change (suffix.queryEnd == query.size && (ep.freeTrailing || suffix.refEnd == reference.size)) =
      true at legal
    have qEnd : suffix.queryEnd = query.size := by
      simp only [Bool.and_eq_true, beq_iff_eq] at legal
      exact legal.1
    have span := (DP.admissible_endpoints path).1
    change suffix.queryEnd = 0 + pathQuerySpan suffix.path at span
    simp only [Nat.zero_add] at span
    exact ⟨loss, trace, by simpa using reach, by simpa [endpoint, q, finish] using legal,
      by simpa [← span, qEnd] using charge⟩
  · contradiction

theorem wavefront_score_le_affine_dp {query reference : Array UInt8} {cfg : AffineConfig}
    {ep : ReferenceEndpoints} {budget : Nat} {adaptiveDrop : Option Nat}
    {dp : AffineResult} {wfa : Result}
    (valid : cfg.admissible) (foundDP : affineAlign query reference cfg ep = some dp)
    (foundWFA : align query reference (affineCosts cfg) ep budget adaptiveDrop = some wfa) :
    cfg.matchReward * query.size - wfa.loss ≤ dp.score := by
  obtain ⟨trace, reached, finished, _⟩ := align_sound foundWFA
  obtain ⟨s, member, path, legal, _, charge⟩ := wavefront_finished_admissible valid reached finished
  have optimal := (affineAlign_optimal foundDP).2 s member path legal
  omega

theorem unpruned_score_eq_affine_dp {query reference : Array UInt8} {cfg : AffineConfig}
    {ep : ReferenceEndpoints} {budget : Nat} {dp : AffineResult} {wfa : Result}
    (valid : cfg.admissible) (foundDP : affineAlign query reference cfg ep = some dp)
    (foundWFA : align query reference (affineCosts cfg) ep budget = some wfa) :
    cfg.matchReward * query.size - wfa.loss = dp.score := by
  have upper := wavefront_score_le_affine_dp valid foundDP foundWFA
  obtain ⟨s, member, path, legal, packed⟩ := (affineAlign_optimal foundDP).1
  obtain ⟨loss, trace, reaches, finish, charge⟩ :=
    admissible_affine_path_reaches_endpoint valid member legal
  have lower := unpruned_minimum_loss (affineCosts_positive valid) foundWFA loss trace reaches finish
  have score : dp.score = path.score := by rw [← packed]; rfl
  omega

theorem unpruned_found_iff_affine_loss_fits {query reference : Array UInt8} {cfg : AffineConfig}
    {ep : ReferenceEndpoints} {budget : Nat} {dp : AffineResult}
    (valid : cfg.admissible) (foundDP : affineAlign query reference cfg ep = some dp) :
    (∃ wfa, align query reference (affineCosts cfg) ep budget = some wfa) ↔
      cfg.matchReward * query.size - dp.score ≤ budget := by
  constructor
  · rintro ⟨wfa, found⟩
    have score := unpruned_score_eq_affine_dp valid foundDP found
    have bounded := align_within_budget found
    omega
  · intro fits
    obtain ⟨s, member, path, legal, packed⟩ := (affineAlign_optimal foundDP).1
    obtain ⟨loss, trace, reaches, finish, charge⟩ :=
      admissible_affine_path_reaches_endpoint valid member legal
    have score : dp.score = path.score := by rw [← packed]; rfl
    obtain ⟨wfa, found, _⟩ :=
      align_covers (budget := budget) (affineCosts_positive valid) reaches finish (by omega)
    exact ⟨wfa, found⟩

end Wavefront
end KiraAligner
