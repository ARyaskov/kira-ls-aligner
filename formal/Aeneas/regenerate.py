#!/usr/bin/env python3
"""Translate the production byte complement with the pinned Linux release."""

import argparse
from pathlib import Path
import subprocess
import tempfile


PILOT = Path(__file__).resolve().parent
ROOT = PILOT.parents[1]
AENEAS_TAG = "nightly-2026.12.03-bdd300b"
CHARON_REV = "c15e066e00d7e4968a743d5095aa8e14e5a7c530"
RUST_NIGHTLY = "nightly-2026-11-25"


def version(executable: Path, option: str) -> str:
    return subprocess.check_output([executable, option], cwd=ROOT, text=True).strip()


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("release", type=Path, help="directory containing charon and aeneas")
    parser.add_argument("work_dir", type=Path, help="directory for temporary translation outputs")
    parser.add_argument("--check", action="store_true", help="compare to the checked-in translation")
    args = parser.parse_args()
    aeneas = args.release.resolve() / "aeneas"
    charon = args.release.resolve() / "charon"
    if version(aeneas, "-version") != f"aeneas {AENEAS_TAG}":
        parser.error(f"expected Aeneas {AENEAS_TAG}")
    if CHARON_REV not in version(charon, "version"):
        parser.error(f"expected Charon {CHARON_REV}")
    if version(charon, "toolchain-version") != RUST_NIGHTLY:
        parser.error(f"expected Rust {RUST_NIGHTLY}")

    args.work_dir.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=args.work_dir.resolve()) as directory:
        work_dir = Path(directory)
        llbc = work_dir / "kira_sequence.llbc"
        subprocess.run(
            [
                charon, "rustc", "--preset=aeneas", "--sysroot", "default",
                "--start-from", "crate::comp_base", "--dest-file", llbc, "--",
                "--edition=2024", "--crate-type=lib", "--crate-name=kira_sequence",
                "src/seq.rs",
            ],
            cwd=ROOT,
            check=True,
        )
        subprocess.run(
            [aeneas, "-backend", "lean", "-dest", work_dir, llbc],
            cwd=ROOT,
            check=True,
        )
        generated = work_dir / "KiraSequence.lean"
        destination = PILOT / generated.name
        if args.check:
            if generated.read_text(encoding="utf-8") != destination.read_text(encoding="utf-8"):
                raise SystemExit(f"Generated source differs from {destination}")
            print(f"Reproduced {destination.name}")
        else:
            destination.write_bytes(generated.read_bytes())


if __name__ == "__main__":
    main()
