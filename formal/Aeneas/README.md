# Direct Rust translation pilot

Charon compiles [src/seq.rs](../../src/seq.rs) as a standalone Edition 2024 crate and uses the private production function `comp_base` as its only translation root. In production both `reverse_complement` and `reverse_complement_into` call this helper. The extraction uses the module in place, so any change to the function reaches the next regeneration.

The pinned Aeneas release is `nightly-2026.12.03-bdd300b` at commit `bdd300bddcc9704c6c46273d38478ed30af1c5f3`. It includes Charon revision `c15e066e00d7e4968a743d5095aa8e14e5a7c530`, built for Rust `nightly-2026-11-25`. Its library uses Lean 4.36.0 and Mathlib revision `fc4f59e577feb1a4956671bc04ac18aaaf8cd842` from the release's Lake manifest. The main formal project uses a separate Lean version. [Aeneas release](https://github.com/AeneasVerif/aeneas/releases/tag/nightly-2026.12.03-bdd300b)

## Run on Linux

Download and unpack the pinned x86-64 releases using the URLs and archive checksums in the [Aeneas workflow](../../.github/workflows/formal-aeneas.yml). Install the pinned Rust nightly and run the verifier from the repository root:

```sh
rustup toolchain install nightly-2026-11-25 --profile minimal
python3 -B formal/Aeneas/verify.py /path/to/aeneas /path/to/lean-4.36.0-linux/bin \
  /path/to/pilot-work --prepare
```

The first invocation extracts the official Aeneas backend cache and retrieves the Mathlib and Batteries modules required by the backend and proof. Later invocations can omit `--prepare` when the backend cache is already populated. Windows contributors can run these steps in WSL with Linux paths.

To regenerate after an intentional Rust change, run:

```sh
python3 -B formal/Aeneas/regenerate.py /path/to/aeneas /path/to/pilot-work
```

## Checked property

`KiraSequence.lean` is generated. `ComplementProof.lean` imports that definition and the mathematical base model from the main formal project. `compBaseRefines` checks every possible input byte in the Lean kernel. The conversion preserves case folding and the fallback to uppercase `N`. The axiom audit rejects proof placeholders and machine-evaluated proof dependencies.

The proof relies on Charon's MIR extraction, Aeneas's translation, its Rust byte and result semantics, and Lean's kernel and standard foundation axioms. The published backend and Mathlib caches supply compiled Lean dependencies. The translation root stops at the byte helper. Sequence reversal, allocation, iteration, and the surrounding Rust callers have separate verification coverage.
