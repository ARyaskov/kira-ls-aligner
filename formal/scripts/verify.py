"""Build the pinned model, audit proofs, and execute Rust/Lean differential tests."""
import os
from pathlib import Path
import re
import subprocess
import sys

FORMAL = Path(__file__).resolve().parents[1]
ROOT = FORMAL.parent


def main():
    model = sorted((FORMAL / "KiraAligner").glob("*.lean"))
    oracle = sorted((FORMAL / "Oracle").glob("*.lean"))
    for path in model + oracle:
        text = path.read_text(encoding="utf-8")
        if re.search(r"\b(sorry|admit|native_decide|sorryAx)\b|^\s*axiom\s", text, re.M):
            raise SystemExit(f"unsupported proof declaration or tactic in {path}")
    umbrella = (FORMAL / "KiraAligner.lean").read_text(encoding="utf-8").splitlines()
    for path in model:
        if path.stem != "ProofAudit" and f"import KiraAligner.{path.stem}" not in umbrella:
            raise SystemExit(f"{path.name} is outside the proof audit")
    subprocess.run(["lake", "build", "KiraAligner.ProofAudit", "oracle"], cwd=FORMAL, check=True)
    binary = FORMAL / ".lake/build/bin" / ("oracle.exe" if os.name == "nt" else "oracle")
    subprocess.run([sys.executable, str(FORMAL / "Tests/protocol.py"), str(binary)], check=True)
    env = {**os.environ, "KIRA_FORMAL_ORACLE": str(binary)}
    subprocess.run(["cargo", "test", "--locked", "--test", "formal_equivalence",
                    "--", "--include-ignored", "--nocapture"], cwd=ROOT, env=env, check=True)


if __name__ == "__main__":
    main()
