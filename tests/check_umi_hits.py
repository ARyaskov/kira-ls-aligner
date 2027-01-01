"""Check the installed kira-umi CLI against the labeled PBMC alignment fixture."""
import argparse
import csv
from pathlib import Path
import shutil
import subprocess
import tempfile


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("aligner")
    parser.add_argument("umi")
    args = parser.parse_args()
    data = Path(__file__).resolve().parent / "fixtures" / "pbmc_hits"
    expected = {
        ("TTGTTCACACTTGTGA", "ENSG00000160223"): (1, 1, 1),
        ("TAGTGCACAGAGGAAA", "ENSG00000232010"): (1, 1, 1),
    }
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        reference = root / "ref.fa"
        shutil.copyfile(data / "pbmc.fa", reference)
        for fmt in ("sam", "sorted-bam", "sorted-cram"):
            output = root / ("aligned." + fmt.removeprefix("sorted-"))
            subprocess.run([
                args.aligner, "mem", reference, data / "pbmc.fq", "-t", "2",
                "-x", "splice", "-C", "--complete-hits", "--emit", fmt, "-o", output,
            ], check=True)
            command = [
                args.umi, "count", "--stdin", output, "--annotation", data / "pbmc.gtf",
                "--strandedness", "forward", "--per-cell", "--umi-tag", "UR",
                "--resolve-gene-hits", "--ambiguous", "skip",
            ]
            if fmt == "sorted-cram":
                command += ["--reference", reference]
            result = subprocess.run(command, stdout=subprocess.PIPE, text=True, check=True)
            rows = list(csv.DictReader(result.stdout.splitlines(), delimiter="\t"))
            actual = {
                (r["cell"], r["feature"]): tuple(
                    int(r[k]) for k in ("molecules", "observed_reads", "retained_reads")
                ) for r in rows
            }
            if len(rows) != len(expected) or actual != expected:
                raise ValueError(f"{fmt} gene or support mismatch: {rows}")
            print(f"{fmt} matched both PBMC genes and read counts")


if __name__ == "__main__":
    main()
