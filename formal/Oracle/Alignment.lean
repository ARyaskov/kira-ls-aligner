import Lean
import KiraAligner.Wavefront
import KiraAligner.WavefrontCompressed
import KiraAligner.Banding
import KiraAligner.WindowCertificate
import KiraAligner.Traceback

namespace Oracle
open Lean KiraAligner

private def number (j : Json) (key : String) (fallback : Nat) : Except String Nat :=
  match j.getObjVal? key with
  | .error _ => pure fallback
  | .ok value => value.getNat?

private def integer (j : Json) (key : String) (fallback : Int) : Except String Int :=
  match j.getObjVal? key with
  | .error _ => pure fallback
  | .ok value => value.getInt?

private def flag (j : Json) (key : String) (fallback : Bool) : Except String Bool :=
  match j.getObjVal? key with
  | .error _ => pure fallback
  | .ok value => value.getBool?

private def bases (j : Json) (key : String) (limit : Nat) : Except String (Array UInt8) := do
  let text ← (← j.getObjVal? key).getStr?
  unless text.length ≤ limit && text.toList.all (fun c => c.toNat < 128) do
    throw s!"{key} must contain at most {limit} ASCII characters"
  return text.toUTF8.data

private def scoring (j : Json) : Except String AffineConfig := do
  let reward ← number j "match" 1
  let penalty ← number j "mismatch" 4
  let opening ← number j "open" 6
  let extension ← number j "extend" 1
  unless reward > 0 && penalty > 0 && extension > 0 do
    throw "match, mismatch, and extend must be positive"
  return ⟨reward, penalty, opening, extension⟩

private def endpoints (j : Json) : Except String ReferenceEndpoints := do
  let mode ← match j.getObjVal? "mode" with
    | .ok value => value.getStr?
    | .error _ => pure "query_global"
  let lead ← number j "max_leading" 0
  match mode with
  | "global" =>
    unless lead == 0 do throw "global mode requires max_leading=0"
    return ⟨0, false⟩
  | "query_global" => return ⟨lead, true⟩
  | _ => throw "invalid endpoint mode"

private def alignmentJson (result : AffineResult) (queryLength : Nat) (localMode : Bool) : Json :=
  let cigar := if localMode then clippedCigar queryLength result else pathCigar result.path
  Json.mkObj [
    ("score", toJson result.score),
    ("query_start", toJson result.queryStart), ("query_end", toJson result.queryEnd),
    ("ref_start", toJson result.refStart), ("ref_end", toJson result.refEnd),
    ("cigar", toJson (serializeCigar cigar))]

private def adaptiveBandJson (result : Banding.Adaptive.SearchResult) (queryLength : Nat) : Json :=
  Json.mkObj [
    ("alignment", alignmentJson result.alignment queryLength true),
    ("early_abort", toJson result.earlyAbort),
    ("rows", toJson (result.visitedRows.map fun row => Json.mkObj [
      ("query_end", toJson row.queryEnd), ("center", toJson row.center),
      ("bounds", toJson (row.span.map fun span => #[span.first, span.last])),
      ("score", toJson row.score)]))]

def alignmentRequest (op : String) (j : Json) (limit : Nat) : Except String Json := do
  let cfg ← scoring j
  match op with
  | "affine_score" =>
    let counts : AlignmentCounts := ⟨← number j "matches" 0, ← number j "mismatches" 0,
      ← number j "inserted" 0, ← number j "deleted" 0, ← number j "gap_runs" 0⟩
    return Json.mkObj [("score", toJson (affineScore cfg counts)),
      ("loss", toJson (transformedLoss cfg counts))]
  | "certify_window" =>
    let query ← bases j "query" limit
    let reference ← bases j "reference" limit
    let start ← (← j.getObjVal? "start").getNat?
    return toJson (certifyWindow cfg query.toList reference.toList (← number j "max_leading" 0) start)
  | "prefilter_certificate" =>
    return toJson (ungappedCertificate cfg (← number j "mismatches" 0))
  | "affine_align" | "smith_waterman" | "banded_align" | "adaptive_band_align"
  | "wfa_align" | "wfa_score" | "wfa_compressed" | "wfa_compressed_score" =>
    let query ← bases j "query" (min limit 64)
    let reference ← bases j "reference" (min limit 64)
    match op with
    | "affine_align" =>
      let ep ← endpoints j
      return toJson ((affineAlign query reference cfg ep).map (alignmentJson · query.size false))
    | "smith_waterman" =>
      return toJson ((smithWaterman query reference cfg).map (alignmentJson · query.size true))
    | "banded_align" =>
      let width ← number j "width" 1
      let offset ← integer j "offset" 0
      return toJson ((SW.restrictedLocal query reference cfg (Banding.fixed offset width)).map
        (alignmentJson · query.size true))
    | "adaptive_band_align" =>
      let abort ← match j.getObjVal? "abort_score" with
        | .error _ => pure none
        | .ok value => some <$> value.getInt?
      let policy : Banding.Adaptive.Policy := {
        offset := ← integer j "offset" 0
        width := ← number j "width" 1
        recenterRows := ← flag j "adaptive" true
        maxDrift := ← number j "max_drift" 16
        xdrop := ← integer j "xdrop" 0
        abortScore := abort
        clipPenalty := ← integer j "clip_penalty" 0
      }
      return adaptiveBandJson (Banding.Adaptive.search query reference cfg policy) query.size
    | _ =>
      let ep ← endpoints j
      let budget ← number j "budget" 64
      unless budget ≤ 512 &&
        (budget + 1) * (query.size + 1) * (reference.size + 1) ≤ 200000 do
        throw "wavefront request exceeds the score-layer resource limit"
      let adaptive ← match j.getObjVal? "adaptive_drop" with
        | .error _ => pure none
        | .ok value => some <$> value.getNat?
      let some costs := Wavefront.Costs.scored cfg | throw "invalid wavefront scoring"
      if op == "wfa_compressed_score" then
        return toJson ((WavefrontCompressed.scoreOnly query reference costs ep budget adaptive).map
          fun loss => cfg.matchReward * query.size - (loss : Int))
      let result := if op == "wfa_compressed" then
          WavefrontCompressed.align query reference costs ep budget adaptive
        else Wavefront.align query reference costs ep budget adaptive
      let score := fun (a : Wavefront.Result) => cfg.matchReward * query.size - a.loss
      if op == "wfa_score" then
        return toJson (result.map score)
      else
        return toJson (result.map fun a =>
          Json.mkObj [("loss", toJson a.loss), ("score", toJson (score a)),
            ("query_start", toJson (0 : Nat)), ("query_end", toJson query.size),
            ("ref_start", toJson a.refStart), ("ref_end", toJson a.refEnd),
            ("cigar", toJson (serializeCigar (pathCigar a.path)))])
  | _ => throw s!"unknown alignment operation: {op}"

end Oracle
