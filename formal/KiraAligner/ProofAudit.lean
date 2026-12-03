import KiraAligner
import Lean.Util.CollectAxioms
import Lean.Elab.Command

open Lean Elab Command

-- Traverse the transitive dependency graph once, including private and generated declarations.
run_cmd do
  let env ← getEnv
  let mut roots := #[]
  let mut theoremCount := 0
  for (name, info) in env.constants.toList do
    let some idx := env.getModuleIdxFor? name | continue
    unless `KiraAligner |>.isPrefixOf env.header.moduleNames[idx.toNat]! do continue
    roots := roots.push name
    if info.isAxiom then throwError "unexpected project axiom {name}"
    if let .thmInfo _ := info then theoremCount := theoremCount + 1
  let (_, deps) := ((roots.forM CollectAxioms.collect).run env).run {}
  for dep in deps.axioms do
    unless [`propext, `Quot.sound, `Classical.choice].contains dep do
      throwError "model dependency graph contains unexpected axiom {dep}"
  if theoremCount == 0 then throwError "empty proof audit"
  logInfo m!"audited {roots.size} declarations ({theoremCount} theorems including generated lemmas); axioms {deps.axioms}"
