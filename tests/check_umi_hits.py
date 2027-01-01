"""Check the installed kira-umi CLI against the labeled PBMC alignment fixture."""
import argparse
import csv
import json
from pathlib import Path
import shutil
import subprocess
import tempfile


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("aligner")
    parser.add_argument("umi", nargs="?", default="kira-umi")
    args = parser.parse_args()
    version = subprocess.check_output([args.umi, "--version"], text=True).strip()
    if version != "kira-umi 0.1.0":
        raise ValueError(f"Expected kira-umi 0.1.0, found {version}")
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
            report = root / f"{fmt}.json"
            command = [
                args.umi, "count", "--stdin", output, "--annotation", data / "pbmc.gtf",
                "--strandedness", "forward", "--per-cell", "--umi-tag", "UR",
                "--qc-json", report,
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
            qc = json.loads(report.read_text())
            if (qc["tool"], qc["version"], qc["stage"]) != ("kira-umi", "0.1.0", "count"):
                raise ValueError(f"{fmt} unexpected count provenance: {qc}")
            support = (qc["input_reads"], qc["exclusions"]["alternate"],
                       qc["families"]["unique_umis_after"], qc["families"]["retained_support"])
            if support != (2, 2, 2, 2):
                raise ValueError(f"{fmt} expected two reads, alternates, molecules and support: {support}")
            print(f"{fmt} matched both PBMC genes, alternate hits and read counts")


if __name__ == "__main__":
    main()
