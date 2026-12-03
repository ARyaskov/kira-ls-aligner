import Lean
import Oracle.Alignment
import Oracle.Chain
import KiraAligner.DNA
import KiraAligner.MdNm
import KiraAligner.Normalization
import KiraAligner.Myers
import KiraAligner.Bitpacked

namespace Oracle
open Lean KiraAligner

private def natField (j : Json) (k : String) : Except String Nat := do
  (← j.getObjVal? k).getNat?

private def startAt (j : Json) (k : String) : Except String Nat :=
  match j.getObjVal? k with
  | .error _ => pure 0
  | .ok v => v.getNat?

private def sequenceField (j : Json) (k : String) (limit : Nat) : Except String (List UInt8) := do
  let s ← (← j.getObjVal? k).getStr?
  unless s.length ≤ limit && s.toList.all (fun c => c.toNat < 128) do
    throw s!"{k} must contain at most {limit} ASCII characters"
  return s.toUTF8.data.toList

private def cigarField (j : Json) (limit : Nat) : Except String Cigar := do
  let s ← (← j.getObjVal? "cigar").getStr?
  unless s.length ≤ 16 * (limit + 1) do throw "too many CIGAR characters"
  let some c := parseCigar s | throw "invalid CIGAR"
  unless c.length ≤ 2 * limit + 1 && queryConsumption c + refConsumption c ≤ limit * 2 do throw "CIGAR exceeds replay limit"
  return c

def dispatch (j : Json) (limit : Nat) : Except String Json := do
  let op ← (← j.getObjVal? "op").getStr?
  match op with
  | "chain_anchors" => chainRequest j limit
  | "affine_align" | "affine_score" | "smith_waterman" | "wfa_align" | "wfa_score" | "wfa_compressed"
  | "certify_window" | "prefilter_certificate" | "banded_align" | "adaptive_band_align" | "wfa_compressed_score" =>
    alignmentRequest op j limit
  | "cigar_replay" | "cigar_validate" =>
    let c ← cigarField j limit
    let start : Cursor := ⟨← startAt j "query_start", ← startAt j "ref_start"⟩
    let lengths : Cursor := ⟨← natField j "query_length", ← natField j "ref_length"⟩
    if op == "cigar_validate" then
      let stop : Cursor := ⟨← natField j "query_end", ← natField j "ref_end"⟩
      let full ← match j.getObjVal? "full_query" with
        | .ok v => v.getBool?
        | .error _ => pure false
      return toJson (decide (CigarValid c start stop lengths full))
    let stop := cigarEnd start c
    unless stop.query ≤ lengths.query && stop.ref ≤ lengths.ref do throw "invalid replay"
    let cols := (cigarReplay start c).map fun (pos, k) =>
      Json.arr #[toJson pos.query, toJson pos.ref, toJson (String.singleton k.toChar)]
    return Json.mkObj [("query_end",toJson stop.query),("ref_end",toJson stop.ref),("columns",toJson cols)]
  | "reverse_complement" =>
    let r := reverseComplement (← sequenceField j "query" limit)
    return toJson (String.mk (r.map fun b => Char.ofNat b.toNat))
  | "cigar_compact" => return toJson (serializeCigar (compactCigar (← cigarField j limit)))
  | "bounded_edit_distance" | "edit_distance" | "packed_scan" | "hamming_distance"
  | "md_nm" | "normalize_indels" =>
    let q ← sequenceField j "query" limit
    let r ← sequenceField j "reference" limit
    match op with
    | "md_nm" =>
      let some (nm, md) := nmMdFromCigar q r (← startAt j "query_start")
        (← startAt j "ref_start") (← cigarField j limit) | throw "invalid replay"
      return Json.mkObj [("nm", toJson nm), ("md", toJson md)]
    | "normalize_indels" =>
      let c ← cigarField j (min limit 64)
      let start ← startAt j "ref_start"
      unless queryConsumption c ≤ q.length && start + refConsumption c ≤ r.length do throw "invalid replay"
      return toJson (serializeCigar (normalizeIndels q r start c))
    | "bounded_edit_distance" => return toJson (Myers.boundedEditDistance q r (← natField j "budget"))
    | "edit_distance" => return toJson (Myers.editDistance q r)
    | "packed_scan" => return toJson (Bitpacked.scanBest q r)
    | _ => return toJson (Bitpacked.hammingDistance q r)
  | _ => throw s!"unknown operation: {op}"

def respond (line : String) (limit : Nat) : Json :=
  match Json.parse line >>= (dispatch · limit) with
  | .ok v => Json.mkObj [("ok", v)]
  | .error e => Json.mkObj [("error", toJson e)]

end Oracle
