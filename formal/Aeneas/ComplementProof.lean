import KiraSequence
import KiraAligner.DNA
import Mathlib.Tactic.IntervalCases
import Lean.Util.CollectAxioms

open Aeneas Lean

namespace KiraAeneas

def complementSpec (b : Std.U8) : Std.U8 :=
  let base := KiraAligner.Base.ofByte (UInt8.ofNat b.val)
  ⟨base.complement.toByte.toBitVec⟩

private theorem compBaseForByte (n : Nat) (hn : n < 256) :
    kira_sequence.comp_base (Std.U8.ofNatCore n hn) =
      .ok (complementSpec (Std.U8.ofNatCore n hn)) := by
  interval_cases n <;> rfl

/-- The translated production helper returns the mathematical per-byte complement. -/
theorem compBaseRefines (b : Std.U8) :
    kira_sequence.comp_base b = .ok (complementSpec b) := by
  have range : b.val < 256 := b.bv.isLt
  have roundtrip : Std.U8.ofNatCore b.val range = b := by
    cases b
    rfl
  simpa only [roundtrip] using compBaseForByte b.val range

run_cmd do
  let translated ← Lean.collectAxioms `kira_sequence.comp_base
  let refinement ← Lean.collectAxioms `KiraAeneas.compBaseRefines
  let allowed := [`propext, `Quot.sound, `Classical.choice]
  let unexpected := (translated ++ refinement).filter (fun dep => !allowed.contains dep)
  unless unexpected.isEmpty do
    throwError "unexpected complement proof axioms: {unexpected}"
  Lean.logInfo "audited the translated byte complement and its refinement theorem"

end KiraAeneas
