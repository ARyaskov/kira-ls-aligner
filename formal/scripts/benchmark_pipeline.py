"""Compare two release binaries on a deterministic synthetic alignment workload."""
import argparse
import ctypes
import hashlib
import json
import os
from pathlib import Path
import random
import subprocess
import tempfile
import time


def generate(directory, count):
    rng = random.Random(20261203)
    dna = "".join(rng.choices("ACGT", k=150000))
    reference, reads = directory / "sample.fa", directory / "sample.fq"
    reference.write_text(f">chrSynthetic\n{dna}\n", encoding="ascii")
    expected = []
    with reads.open("w", encoding="ascii") as out:
        for i in range(count):
            start = rng.randrange(len(dna) - 152)
            expected.append(start + 1)
            query = list(dna[start:start + 150])
            for pos in rng.sample(range(4, 146), i % 4):
                query[pos] = {"A": "C", "C": "G", "G": "T", "T": "A"}[query[pos]]
            if i % 8 == 0:
                del query[68:70]
            sequence = "".join(query)
            out.write(f"@r{i}\n{sequence}\n+\n{'I' * len(sequence)}\n")
    return reference, reads, expected


def peak_working_set(process):
    if os.name != "nt":
        return None
    from ctypes import wintypes

    class Counters(ctypes.Structure):
        _fields_ = [("size", wintypes.DWORD), ("faults", wintypes.DWORD)] + [
            (name, ctypes.c_size_t) for name in
            ("peak", "working", "peak_paged", "paged", "peak_nonpaged",
             "nonpaged", "pagefile", "peak_pagefile")
        ]

    counters = Counters()
    counters.size = ctypes.sizeof(counters)
    if not ctypes.windll.psapi.GetProcessMemoryInfo(
        wintypes.HANDLE(int(process._handle)), ctypes.byref(counters), counters.size
    ):
        raise ctypes.WinError()
    return counters.peak


def measure(binary, reference, reads, index, sam, expected):
    start = time.perf_counter()
    with subprocess.Popen([binary, "mem", "--index", index, "-t", "1",
                           reference, reads, "-o", sam], stdout=subprocess.DEVNULL,
                          stderr=subprocess.PIPE) as process:
        _, error = process.communicate()
        elapsed = time.perf_counter() - start
        if process.returncode:
            raise RuntimeError(error.decode(errors="replace"))
        memory = peak_working_set(process)
    digest = hashlib.sha256()
    correct = primary = 0
    with sam.open("rb") as records:
        for line in records:
            if line.startswith(b"@"):
                continue
            digest.update(line)
            name, flag, contig, position, _ = line.split(b"\t", 4)
            flags = int(flag)
            if flags & 0x900:
                continue
            primary += 1
            correct += (flags & 0x14 == 0 and contig == b"chrSynthetic"
                        and int(position) == expected[int(name[1:])])
    return dict(seconds=elapsed, reads_per_second=len(expected) / elapsed,
                peak_working_set_bytes=memory, primary=primary, correct=correct,
                sam_body_sha256=digest.hexdigest())


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("before", type=Path)
    parser.add_argument("after", type=Path)
    parser.add_argument("--reads", type=int, default=120000)
    args = parser.parse_args()
    if args.reads < 1:
        parser.error("--reads must be positive")
    before, after = args.before.resolve(strict=True), args.after.resolve(strict=True)
    with tempfile.TemporaryDirectory() as scratch:
        directory = Path(scratch)
        reference, reads, expected = generate(directory, args.reads)
        index = directory / "sample.kiraidx"
        subprocess.run([before, "index", reference, "-o", index], check=True,
                       stdout=subprocess.DEVNULL)
        for path in (before, after, reference, reads, index):
            with path.open("rb") as source:
                while source.read(1024 * 1024):
                    pass
        runs = []
        for label, binary in (("after", after), ("before", before),
                              ("before", before), ("after", after)):
            runs.append((label, measure(binary, reference, reads, index,
                                        directory / f"{label}.sam", expected)))
        print(json.dumps(runs, indent=2))


if __name__ == "__main__":
    main()
