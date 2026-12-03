"""Exercise framing and validation through the native executable."""
import json
import subprocess
import sys
from pathlib import Path
import re

binary = sys.argv[1]
cases = [
    (b'{"op":"certify_window","query":"A","reference":"CA","max_leading":1,"start":1}', {"ok": True}),
    (b'{"op":"certify_window","query":"A","reference":"CA","max_leading":1,"start":0}', {"ok": False}),
    (b"{", "error"),
    (b"\xff", "error"),
    (b" " * 65537, "error"),
    (b'{"op":"cigar_compact","cigar":"4294967295M"}', "error"),
    (json.dumps({"op": "cigar_compact", "cigar": "0M" * 9000}).encode(), "error"),
    (b'{"op":"affine_align","query":"A","reference":"A","mode":"unknown"}', "error"),
    (b'{"op":"reverse_complement","query":"acn"}', {"ok": "NGT"}),
]
p = subprocess.run([binary], input=b"\n".join(line for line, _ in cases),
                   capture_output=True, check=True, timeout=30)
replies = p.stdout.splitlines()
if len(replies) != len(cases):
    raise SystemExit(f"expected {len(cases)} replies, got {len(replies)}")
for reply, (_, expected) in zip(replies, cases):
    obj = json.loads(reply)
    if expected == "error":
        if not isinstance(obj.get("error"), str):
            raise SystemExit(f"expected error, got {obj}")
    elif obj != expected:
        raise SystemExit(f"expected {expected}, got {obj}")
print(f"{len(cases)} protocol cases passed")

# Global endpoints force terminal deletions that free-reference-end Rust WFA can omit.
fixtures = Path(__file__).resolve().parents[2] / "tests/fixtures/formal/traceback-boundaries.json"
rows = json.loads(fixtures.read_text(encoding="utf-8"))
requests = [dict(op=op, mode="global", query=row["query"], reference=row["reference"],
                 match=4, mismatch=12, open=2, extend=1, budget=84)
            for row in rows for op in ("affine_align", "wfa_align", "wfa_compressed")]
process = subprocess.run([binary], input=b"\n".join(json.dumps(r).encode() for r in requests),
                         capture_output=True, check=True, timeout=30)
answers = process.stdout.splitlines()
if len(answers) != len(requests):
    raise SystemExit("missing traceback reply")
for idx, line in enumerate(answers):
    row, request = rows[idx // 3], requests[idx]
    actual = json.loads(line)["ok"]
    q = r = replay = 0
    for count, op in re.findall(r"(\d+)([MID])", actual["cigar"]):
        n = int(count)
        if op == "M":
            for _ in range(n):
                replay += 4 if row["query"][q] == row["reference"][r] else -12
                q, r = q+1, r+1
        else:
            replay -= 2+n
            q += n if op == "I" else 0
            r += n if op == "D" else 0
    if ((q, r) != (len(row["query"]), len(row["reference"]))
            or replay != row["score"] or actual["score"] != replay
            or ("cigar" in row and actual["cigar"] != row["cigar"])):
        raise SystemExit(f"traceback disagreement on {row['case']} in {request['op']}: {actual}")
print(f"{len(answers)} global traceback checks passed")
