# Formal verification

The Lean project contains independent alignment and SAM-tag specifications, executable reference algorithms, kernel-checked theorems, and a JSON-lines oracle. The Cargo integration tests compare that oracle with production functions. Cargo does not invoke Lake during a normal build, installation, or test run.

See the [verification matrix](docs/verification-matrix.md) for the scope of each guarantee, the [mathematics](docs/mathematics.md) for endpoint and score conventions, and the [Rust mapping](docs/rust-mapping.md) for implementation entry points.

## Build and test

Install Git, Python 3, the Rust toolchain required by the root Cargo manifest, and [Elan](https://github.com/leanprover/elan). The formal CI checks out the root package and its existing path dependency, `kira_kv_engine`, as siblings. Its workflow pins the tested engine commit. Run these commands in a clone with that layout.

```sh
cd formal
elan toolchain install leanprover/lean4:v4.22.0
lake exe cache get Mathlib.Tactic.Ring Mathlib.Tactic.Linarith
lake build KiraAligner.ProofAudit oracle
cd ..
python formal/scripts/verify.py
```

Lake selects the toolchain from `lean-toolchain` and resolves Mathlib and its dependencies from the committed manifest. Building a model checks its proofs. The audit traverses the compiled environment including private declarations. The verifier checks the umbrella import list, scans for prohibited proof constructs, builds the audited models and the native oracle, and runs the Rust integration target including its normally ignored differential test. Check ordinary Rust behavior with `cargo test --locked`.

To run the integration test against a specific build, set `KIRA_FORMAL_ORACLE` to the absolute path of `formal/.lake/build/bin/oracle` (`oracle.exe` on Windows), then run `cargo test --locked --test formal_equivalence -- --include-ignored --nocapture`. The test fails if the executable is missing. Weekly CI increases enumeration depths with `KIRA_FORMAL_MAX_LENGTH` and `KIRA_FORMAL_OPT_EXHAUSTIVE_LEN`.

## Oracle protocol

Send one JSON object per line to a single executable. Each line receives exactly one response in the same order. The envelope is `{"ok":value}` or `{"error":"description"}`. A successful `null` denotes an empty optional result, such as an alignment exceeding its budget. ASCII query/reference strings are interpreted as bytes. Use oriented sequences for CIGAR replay. Coordinates and endpoints are zero-based and half-open.

```jsonl
{"op":"reverse_complement","query":"AcN"}
{"op":"md_nm","query":"TANG","reference":"ANCCG","cigar":"1S2M2N1M"}
{"op":"affine_align","query":"AC","reference":"TAC","mode":"query_global","max_leading":1}
```

| Operations | Request fields and returned value |
| --- | --- |
| `reverse_complement` | `query` → internal search-oriented sequence |
| `cigar_compact` | `cigar` → canonical run string |
| `cigar_validate`, `cigar_replay` | `cigar,query_length,ref_length`, optional `query_start,ref_start`. Validation also takes `query_end,ref_end,full_query` and returns a Boolean. Replay returns endpoints and `[query,ref,operation]` columns. |
| `md_nm`, `normalize_indels` | `query,reference,cigar`, optional `ref_start`; MD/NM also accepts `query_start`. Returns tags or a CIGAR. |
| `affine_score` | Aggregate `matches,mismatches,inserted,deleted,gap_runs` → affine score and transformed loss |
| `affine_align`, `wfa_align`, `wfa_score`, `wfa_compressed`, `wfa_compressed_score` | `query,reference`; optional `mode` (`global` or `query_global`), `max_leading`. WFA also takes loss `budget` and optional `adaptive_drop`. Alignment results include coordinates and CIGAR. |
| `smith_waterman`, `banded_align` | `query,reference`; banded mode also accepts signed diagonal `offset` and nonnegative `width`. |
| `adaptive_band_align` | `query,reference`; optional `adaptive,width,offset,max_drift,xdrop,abort_score,clip_penalty`. Runs the row-by-row search and returns the selected traceback and termination metadata. |
| `certify_window` | `query,reference,start,max_leading` → gap certificate plus an exhaustive check of every permitted ungapped alternative. |
| `prefilter_certificate` | `mismatches` → whether the candidate strictly beats every alignment with a gap under the modeled full-query costs |
| `edit_distance`, `bounded_edit_distance` | `query,reference` → global byte distance, or with `budget`, semi-global canonical-base distance and endpoint |
| `hamming_distance`, `packed_scan` | `query,reference` → equal-length byte distance, or best packed shift with mismatch and secondary counts |
| `chain_anchors` | `anchors,max_dist,gap_open,gap_extend` → all-endpoint optimum and reverse path. Anchor fields are listed in [the protocol adapter](Oracle/Chain.lean). |

Scoring defaults are match 1, mismatch 4, open 6, extend 1. Override them with `match,mismatch,open,extend`. The default sequence length limit is 256. Pass `--max-length N` to adjust it up to 4096. The transport accepts at most 64 KiB per line. The alignment adapter caps each dimension at 64 and bounds the WFA score budget and layer dimensions. These slow reference algorithms are intended for small, reproducible cases.

## Extending verification

Add a model under `KiraAligner/`, import it in `KiraAligner.lean`, and state the admissible inputs and the observable result in the theorem. For an optimization, start with a case that distinguishes its claimed guarantee from an unrestricted optimum. Prove equivalence under the necessary bounds or retain the witness as a heuristic limitation. Connect its production entry point through an independent oracle operation, compare scores and replayed paths where ties are possible, and record the exact theorem and remaining assumptions in the matrix.

The JSON fixtures in `tests/fixtures/formal/` include the score and pruning conditions needed to reproduce discrepancies. The integration test loads them directly. To shrink a band or adaptive-WFA witness, run `python formal/scripts/minimize.py PATH_TO_ORACLE tests/fixtures/formal/wfa-adaptive-drop.json`. The script keeps a deletion only when rerunning both searches preserves the discrepancy.

The [Aeneas pilot](Aeneas/README.md) uses its own compatible toolchain for direct Rust translation. The [verification boundaries](docs/verification-boundaries.md) describe the relationship between that pilot, the mathematical models and the production binary.

The [local validation record](docs/validation.md) reports proof counts, executed tests, regressions, and measured release performance.
