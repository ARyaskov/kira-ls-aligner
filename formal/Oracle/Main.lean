import Oracle.Protocol

private def nextRequest (input : IO.FS.Stream) : IO (Option (Except String String)) := do
  let mut bytes := ByteArray.empty
  let mut overflow := false
  repeat
    let part ← input.read 1
    if part.isEmpty then
      if bytes.isEmpty && !overflow then return none
      break
    let b := part[0]!
    if b == 10 then break
    if bytes.size < 65536 then bytes := bytes.push b else overflow := true
  if overflow then return some (.error "request exceeds 64 KiB")
  return some ((String.fromUTF8? bytes).elim (.error "invalid UTF-8") .ok)

/-- Serve independent JSON requests in input order until EOF. -/
def main (args : List String) : IO UInt32 := do
  let limit ← match args with
    | [] => pure 256
    | ["--max-length", n] =>
      match n.toNat? with
      | some k => if k ≤ 4096 then pure k else throw (IO.userError "maximum supported length is 4096")
      | none => throw (IO.userError "expected a natural number")
    | _ => throw (IO.userError "usage: oracle [--max-length N]")
  let input ← IO.getStdin
  let output ← IO.getStdout
  repeat
    let some req ← nextRequest input | break
    let result := match req with
      | .error e => Lean.Json.mkObj [("error", Lean.toJson e)]
      | .ok line => Oracle.respond line limit
    output.putStrLn result.compress
    output.flush
  return 0
