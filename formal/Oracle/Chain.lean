import Lean
import KiraAligner.Chaining

namespace Oracle
open Lean KiraAligner

private def chainNat (j : Json) (key : String) (maxValue : Nat) : Except String Nat := do
  let value ← (← j.getObjVal? key).getNat?
  unless value ≤ maxValue do throw s!"{key} exceeds {maxValue}"
  return value

private def chainInt (j : Json) (key : String) : Except String Int := do
  let value ← (← j.getObjVal? key).getInt?
  unless -2147483648 ≤ value ∧ value ≤ 2147483647 do throw s!"{key} must fit i32"
  return value

private def parseAnchor (j : Json) : Except String Chaining.Anchor := do
  let u32Max := 4294967295
  let refId ← chainNat j "ref_id" u32Max
  let reverse ← (← j.getObjVal? "reverse").getBool?
  let readStart ← chainNat j "read_start" u32Max
  let readEnd ← chainNat j "read_end" u32Max
  let refStart ← chainNat j "ref_start" u32Max
  let refEnd ← chainNat j "ref_end" u32Max
  let score ← chainInt j "score"
  unless readStart < readEnd ∧ refStart < refEnd do throw "anchors require nonempty intervals"
  let a : Chaining.Anchor := ⟨refId, reverse, readStart, readEnd, refStart, refEnd, score⟩
  unless Chaining.anchorLength a ≤ 2147483647 do throw "anchor length must fit i32"
  return a

private def anchorJson (a : Chaining.Anchor) : Json :=
  Json.mkObj [
    ("ref_id", toJson a.refId), ("reverse", toJson a.reverse),
    ("read_start", toJson a.readStart), ("read_end", toJson a.readEnd),
    ("ref_start", toJson a.refStart), ("ref_end", toJson a.refEnd), ("score", toJson a.score)]

/-- Compare over all endpoints, with the log penalty set to zero. -/
def chainRequest (j : Json) (limit : Nat) : Except String Json := do
  let anchors ← (← j.getObjVal? "anchors").getArr?
  unless anchors.size ≤ limit do throw "too many anchors"
  let anchors ← anchors.toList.mapM parseAnchor
  let cfg : Chaining.Config := {
    maxDist := ← chainNat j "max_dist" 2147483647
    gapOpen := ← chainInt j "gap_open"
    gapExtend := ← chainInt j "gap_extend"
  }
  let some best := Chaining.bestChain cfg anchors | return Json.null
  return Json.mkObj [("score", toJson best.score), ("path_rev", toJson (best.pathRev.map anchorJson))]

end Oracle
