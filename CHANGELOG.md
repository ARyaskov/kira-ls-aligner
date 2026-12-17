# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

## [0.10.1] - 2026-12-17

### Changed

- Update the Rust dependency stack, including kira-fastq 0.5.0, kira-bam 0.6.2, and noodles-sam 0.96.0.
- Use the same SAM record types as kira-bam 0.6.2 for fused BAM output.

## [0.10.0] - 2026-12-16

### Added

- Evaluate alignments against independent segment and pairing truth in TSV format. Fit optional empirical MAPQ profiles with `eval --write-mapq-calibration` and apply them with `mem --mapq-calibration`.
- Expose the fitted insert-size model and support short-read indexes without a long-read cache.

### Changed

- Score pairing bonuses separately from individual alignment scores. A tied joint score at a distinct placement caps the affected end at MAPQ 0. Remove `KIRA_PAIR_BONUS_ALL`.
- Calibrate the insert-size model before replaying pilot reads. Overlap stream parsing, alignment, and consumption while preserving batch order.
- Freeze registered settings for each process and distinguish aligner and downstream program versions in SAM headers.

### Fixed

- Validate explicit and automatically loaded indexes against the input reference. Reject mismatched contig names, lengths, or sequences.
- Scale mate-rescue thresholds to read length and keep competitive loci for joint pairing.

## Earlier changes

### Changed

- Use `kira_kv_engine` 0.9.0 with its numeric batch lookup and validation improvements.
- Assign minimizer bucket slots in bounded SIMD batches in both in-memory and external builds.
- Stream index saves once through a buffered temporary file and publish atomically, preserving existing Unix permissions.
- Share immutable MPH tables when cloning an index instead of serializing and loading them again.

### Compatibility

- Continue reading KIRAIDX2/3/4 and engine 0.8.1 payloads; loaded legacy MPH payloads retain their bytes on resave.
- Newly built MPH payloads require the upgraded reader. Older aligner binaries linked to engine 0.8.1 cannot read their new hash identifier.
- Atomic saves require write access to the destination directory and space for a temporary second file.

## [0.6.1] - 2026-11-06

MSRV is now Rust 1.98.

### Fixed

- Signed SAM fields (`TLEN`, `AS`, `XS`) no longer overflow on `i32::MIN` while being formatted.

### Changed

- SAM and `MD` integers are formatted with `core::fmt::NumBuffer` (about 20% faster per number than the former digit loop, byte-identical output).
- The tile planner iterates contigs directly, which keeps the crate clippy-clean on Rust 1.100.
- Depends on `kira_kv_engine` 0.8.1 (was 0.7). Index files and SAM output are unchanged.

## [0.6.0] - 2026-11-06

GIAB HG002 chr20 (PE 30x, kira-bt 0.8.0 mpileup, defaults): SNP F1 0.9909 -> 0.9911, INDEL F1 0.8767 -> 0.8790 (+41 TP, -5 FP) versus 0.5.0; the kira-solid production profile shows the same gain.

Breaking: `SeedBatchStats` gained `adaptive_retries`; stage timers changed meaning (stage 1 = AC only, stage 2 = fused sketch + seeding).

### Added

- Bounded adaptive seeding: a short read with discarded repeat occurrences and < 50% query coverage gets one wider seeding pass (occurrence limit and sample size grow by at most 4x, the index build cap is always respected).
- `wfa_align_scored` / `wfa_score_only_scored`: WFA driven by the full affine reward model (match reward, distinct insertion/deletion extension costs); the legacy penalty-only API is kept.
- `stage2_seeding::run_fused` runs sketching and seeding together in pair-aligned blocks of 128 reads.

### Changed

- Uncertain candidate loci are ranked by verified affine alignment score instead of Myers edit cost; the traceback budget adapts to 1–3 candidates (at least 2 for paired decisions). `KIRA_SHORT_DPTOPK` still overrides it.
- Verified non-exact alignments are reused instead of repeating ungapped extension and traceback; exact-candidate evidence allocates no CIGAR/MD.
- Minimizer buffers are reused per worker across blocks and batches (peak working set −2…−8% on the synthetic benchmark).
- CGK rescue verifies with the affine-scored WFA; global LSH/CGK rescue no longer counts as evidence for a specific locus.

### Fixed

- WFA rejects transitions beyond the query/reference matrix before they can win a wavefront cell.
- A compensating gap near the read start triggers a bounded search for a better seed origin (±32 bp, band-limited); the retry is kept only if its affine score improves.

## [0.5.0] - 2026-09-30

Breaking: `-I` takes bwa-mem's `mean[,sd[,max[,min]]]` (the old `MIN,MAX[,MEAN,SD]` form is `--insert-window`), `-w` is the DP band width (the minimizer window is `--window-len`), `SamWriter::new`/`from_writer` borrow the reference, `SamFormatter::append_sa` takes the record index, `FusedAlignerParams` gained `insert_window` and `insert_size` became optional, `AlignerConfig` gained `sketch_explicit`, `TiledRunConfig` gained `keep_comment`, and `ModeFeatures` holds only read-length statistics.

### Fixed

- Mate rescue now searches a window centred on the mate's expected span instead of an offset one.
- The `/1` and `/2` mate suffixes are stripped from read names, as bwa-mem does.
- Indels are left-normalised correctly for insertions with period >= 2 (tandem repeats).
- The `MD` string is no longer split by `N` (skip) CIGAR operations.
- Chaining no longer accumulates diagonal drift across overlapping anchors.
- The splice aligner emits `M` for SNP-sized gaps between anchors rather than a spurious indel.
- The seeder occurrence cap is bounded by the index cap, with deterministic bucket truncation.
- Empty `SEQ`/`QUAL` fields are written as `*` instead of an empty column.
- Supplementary records carry the `SA` tag.
- An unmapped read is placed at its mapped mate's position (RNAME/POS), as bwa-mem does.
- `-I` accepts bwa-style `mean[,std[,max[,min]]]` insert-size specifications.
- `-w` is the DP band width, matching bwa-mem, rather than the minimizer window.
- Unknown `-x` presets are rejected; bwa-mem's `pacbio`/`ont2d`/`intractg` map to `long`.
- `--gpu` starts the CUDA dispatcher instead of being silently ignored.
- FASTA reads are accepted, as the CLI help and README already claimed.
- `XA` is built from the full candidate list before the record cap is applied.
- The binary exits quietly on `SIGPIPE`, like bwa and samtools.
- The tiled (`--split-prefix`) driver runs the same post-alignment policy chain as the in-memory driver (candidate ordering, `-T`/`-5`/ALT policies, insert-size refinement, `-C` comments); each read's best-scoring candidate is primary in both drivers.
- The insert-size estimator samples every same-contig FR pair rather than only pairs already inside the prior window, fits like bwa-mem's `mem_pestat` (IQR trim, mean +/- 4 sigma, sigma floor), and needs 4096 samples before locking.
- With `--index`, the minimizer parameters are taken from the index unless `-k`/`--window-len` are given, in which case a disagreement is an error.
- `--set` / `--config` reject unknown `KIRA_*` knob names with a suggestion; unknown `KIRA_*` variables in the environment are reported at startup.

### Added

- `kira_ls_aligner knobs` lists every `KIRA_*` tuning knob with its default.
- End-to-end tests through the real binary (`tests/e2e_binary.rs`), determinism tests across `-t` and `-K` (`tests/determinism.rs`), and a GitHub Actions workflow.

### Changed

- `-x auto` classifies the library from the read-length distribution only (the other classifier inputs were never computed) and logs its decision.
- The SAM writer keeps only contig names and lengths instead of a clone of the whole reference.
- One `MdBuilder` produces `MD`/`NM` for every alignment path.
- The NEON Smith-Waterman kernel compiles without `unsafe_op_in_unsafe_fn` warnings.

## [0.4.6] - 2026-09-03

Version bump (no changelog kept).

## [0.4.5] - 2026-09-02

Version bump (no changelog kept).

## [0.4.4] - 2026-09-01

Version bump (no changelog kept).

## [0.4.3] - 2026-07-27

Version bump (no changelog kept).

## [0.4.2] - 2026-07-15

Version bump (no changelog kept).

## [0.4.1] - 2026-06-27

Version bump (no changelog kept).

## [0.4.0] - 2026-06-20

Version bump (no changelog kept).

## [0.3.0] - 2026-05-31

Version bump (no changelog kept).

## [0.2.0] - 2026-05-28

Version bump (no changelog kept).
