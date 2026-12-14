use std::path::PathBuf;

use clap::Parser;

/// Evaluate placement accuracy of a SAM file against truth-in-name read ids.
///
/// For simulated reads whose QNAME encodes the source locus
/// (`<name>:<contig>:<start>-<end>` or `<name>_<contig>_<start>_<end>`),
/// reports unmapped / correct / wrong-locus counts, stratified by MAPQ
/// threshold and by INDEL-bearing CIGARs. This is the fast regression gate for
/// accuracy work: it attributes every lost read to a pipeline stage class
/// (seeding → unmapped, placement → wrong_locus, MAPQ → below-threshold)
/// without a variant-calling round-trip.
#[derive(Parser, Debug)]
pub struct EvalArgs {
    /// SAM file to evaluate ('-' for stdin).
    #[arg(value_name = "SAM")]
    pub sam: PathBuf,

    /// Positional tolerance in bp (default 150 for truth-in-name, 0 for TSV).
    #[arg(long, value_parser = clap::value_parser!(i64).range(0..))]
    pub tolerance: Option<i64>,

    /// Independent truth TSV with header qname, segment, contig, start, strand, cigar, tlen, stratum.
    /// Start is zero-based. Segment is 0 for unpaired reads, 1 or 2 for mates.
    /// CIGAR is reference-oriented and may list equivalent CIGARs separated by pipes.
    /// Use SAM's signed TLEN convention and a dot for unassigned strata.
    #[arg(long, value_name = "PATH")]
    pub truth_tsv: Option<PathBuf>,

    /// Comma-separated MAPQ thresholds for stratified counts
    /// (simulates the caller's MAPQ filter).
    #[arg(long = "mapq-thresholds", default_value = "13,30,60")]
    pub mapq_thresholds: String,

    /// Report predicted and observed mapping error rates, with Wilson intervals.
    #[arg(long)]
    pub mapq_reliability: bool,

    /// Fit a MAPQ profile on this truth set. Validate it on held-out data.
    #[arg(long, value_name = "PATH")]
    pub write_mapq_calibration: Option<PathBuf>,

    /// Write per-read attribution rows (TSV) to this path.
    #[arg(long = "dump-attribution", value_name = "PATH")]
    pub dump_attribution: Option<PathBuf>,
}
