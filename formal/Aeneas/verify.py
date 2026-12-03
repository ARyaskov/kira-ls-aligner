#!/usr/bin/env python3
"""Check the generated complement and proof with the pinned Lean backend."""

import argparse
import os
from pathlib import Path
import re
import subprocess
import sys

from regenerate import PILOT, ROOT


LEAN_RELEASE = "4.36.0"
DEPENDENCY_IMPORT = re.compile(
    r"^(?:(?:public|meta|all) )*import (?:all )?((?:Mathlib|Batteries)[.\w]*)",
    re.MULTILINE,
)


def prepare(lake: Path, backend: Path, env: dict[str, str]) -> None:
    archive = backend / ".lake" / "lean-build-aeneas-x86_64-unknown-linux-gnu.tar.gz"
    build = backend / ".lake" / "build"
    build.mkdir(parents=True, exist_ok=True)
    if not (build / "lib" / "lean" / "Aeneas.olean").is_file():
        subprocess.run(["tar", "-xzf", archive, "-C", build], check=True)

    roots = {"Mathlib.Tactic.IntervalCases"}
    sources = list(backend.glob("Aeneas*/**/*.lean")) + list(backend.glob("Aeneas*.lean"))
    for source in sources:
        roots.update(DEPENDENCY_IMPORT.findall(source.read_text(encoding="utf-8")))
    subprocess.run(
        [lake, "exe", "cache", "get", *sorted(roots)], cwd=backend, env=env, check=True
    )
    batteries_build = backend / ".lake" / "packages" / "batteries" / ".lake" / "build" / "lib" / "lean"
    missing_batteries = [
        f"+{module}" for module in sorted(roots)
        if module.startswith("Batteries.")
        and not (batteries_build / Path(*module.split(".")).with_suffix(".olean")).is_file()
    ]
    if missing_batteries:
        subprocess.run([lake, "build", *missing_batteries], cwd=backend, env=env, check=True)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("release", type=Path, help="unpacked Aeneas release directory")
    parser.add_argument("lean_bin", type=Path, help="bin directory of the pinned Lean distribution")
    parser.add_argument("work_dir", type=Path, help="directory for verification and caches")
    parser.add_argument("--prepare", action="store_true", help="install the pinned backend cache")
    args = parser.parse_args()
    work_dir = args.work_dir.resolve()
    work_dir.mkdir(parents=True, exist_ok=True)
    lean_bin = args.lean_bin.resolve()
    lake, lean = lean_bin / "lake", lean_bin / "lean"
    lean_version = subprocess.check_output([lean, "--version"], text=True)
    if f"version {LEAN_RELEASE}," not in lean_version:
        parser.error(f"expected Lean {LEAN_RELEASE}")
    backend = args.release.resolve() / "backends" / "lean"
    toolchain = (backend / "lean-toolchain").read_text(encoding="utf-8").strip()
    if toolchain != f"leanprover/lean4:v{LEAN_RELEASE}":
        parser.error(f"release backend requires {toolchain}, expected Lean {LEAN_RELEASE}")

    env = os.environ.copy()
    env["XDG_CACHE_HOME"] = str(work_dir / "cache")
    env["TMPDIR"] = str(work_dir / "tmp")
    (work_dir / "tmp").mkdir(exist_ok=True)
    env["PATH"] = f"{lean_bin}{os.pathsep}{env['PATH']}"
    subprocess.run(
        [sys.executable, PILOT / "regenerate.py", args.release, work_dir, "--check"],
        env=env,
        check=True,
    )
    if args.prepare:
        prepare(lake, backend, env)
    backend_path = subprocess.check_output(
        [lake, "env", "printenv", "LEAN_PATH"], cwd=backend, env=env, text=True
    ).strip()
    proof_dir = work_dir / "proof"
    (proof_dir / "KiraAligner").mkdir(parents=True, exist_ok=True)
    env["LEAN_PATH"] = f"{proof_dir}{os.pathsep}{backend_path}"

    def compile_lean(source: Path, root: Path, output: Path | None = None) -> None:
        command = [lean, "-DwarningAsError=true", "-DautoImplicit=false"]
        if output:
            command.extend(["-o", output])
        subprocess.run([*command, source], cwd=root, env=env, check=True)

    compile_lean(Path("KiraAligner/DNA.lean"), ROOT / "formal", proof_dir / "KiraAligner" / "DNA.olean")
    compile_lean(Path("KiraSequence.lean"), PILOT, proof_dir / "KiraSequence.olean")
    compile_lean(Path("ComplementProof.lean"), PILOT)


if __name__ == "__main__":
    main()
