//! Placement-accuracy evaluation for simulated reads with a truth-in-name
//! source locus.
//!
//! The regression harness generates reads whose FASTQ id encodes the source
//! interval, so per-read placement correctness is checkable in seconds rather
//! than by a variant-calling round-trip. This module parses those ids, scores
//! a SAM file against them, and attributes every read to exactly one bucket:
//!
//! - `unmapped` — the read got no alignment (recall loss at the source),
//! - `correct` — primary placement on the truth contig within tolerance,
//! - `wrong_locus` — primary placement elsewhere (precision loss / paralog),
//! - `no_truth` — QNAME carried no parseable locus (skipped from accuracy).
//!
//! Counts are additionally stratified by MAPQ threshold, which is what a
//! caller's `MAPQ >= t` filter does: `correct` reads below the threshold are
//! recall the caller cannot use, `wrong_locus` reads above it are false
//! evidence the caller cannot remove. INDEL-bearing reads (any I/D in the
//! CIGAR) are counted separately to track the gapped paths.
//!
//! Accepted truth encodings in QNAME (after stripping a trailing `/1` or `/2`):
//! `<name>:<contig>:<start>-<end>` and `<name>_<contig>_<start>_<end>`,
//! with 0-based half-open coordinates.

use std::collections::HashSet;
use std::io::{BufRead, Write};

mod calibration;
mod truth;

use truth::ObservedRead;

pub use calibration::{MapqCalibration, MapqReliability};
pub use truth::{TruthCounts, TruthDataset};

/// Evaluation configuration.
#[derive(Clone, Debug)]
pub struct EvalConfig {
    /// Positional tolerance (bp) for locus concordance: the primary alignment
    /// start must land within `truth.start - tolerance ..= truth.end + tolerance`.
    pub tolerance: i64,
    /// MAPQ thresholds for stratified counts (caller-filter simulation).
    pub mapq_thresholds: Vec<u8>,
}

/// A parsed truth locus from a read name.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct TruthLocus {
    pub contig: String,
    pub start: i64,
    pub end: i64,
}

/// Parse the truth locus out of a SAM QNAME. See the module docs for the
/// accepted encodings. Returns `None` for names without a parseable locus.
pub fn parse_truth(qname: &str) -> Option<TruthLocus> {
    parse_truth_with_contigs(qname, &HashSet::new())
        .ok()
        .flatten()
}

fn parse_truth_with_contigs(
    qname: &str,
    contigs: &HashSet<String>,
) -> Result<Option<TruthLocus>, &'static str> {
    let core = qname
        .strip_suffix("/1")
        .or_else(|| qname.strip_suffix("/2"))
        .unwrap_or(qname);

    // Colon form: <name>:<contig>:<start>-<end>
    if let Some((head, range)) = core.rsplit_once(':')
        && let Some((_, contig)) = head.rsplit_once(':')
        && let Some((s, e)) = range.rsplit_once('-')
        && let (Ok(start), Ok(end)) = (s.parse::<i64>(), e.parse::<i64>())
    {
        return Ok(Some(TruthLocus {
            contig: contig.to_string(),
            start,
            end,
        }));
    }

    let mut parts = core.rsplitn(3, '_');
    let (Some(end), Some(start), Some(prefix)) = (parts.next(), parts.next(), parts.next()) else {
        return Ok(None);
    };
    let (Ok(start), Ok(end)) = (start.parse::<i64>(), end.parse::<i64>()) else {
        return Ok(None);
    };
    let contig = if contigs.is_empty() {
        prefix.rsplit_once('_').map(|(_, contig)| contig)
    } else {
        let mut matches = prefix
            .match_indices('_')
            .map(|(separator, _)| &prefix[separator + 1..])
            .filter(|candidate| {
                contigs.contains(*candidate)
                    || candidate
                        .strip_prefix("chr")
                        .is_some_and(|name| contigs.contains(name))
                    || contigs.contains(&format!("chr{candidate}"))
            });
        let found = matches.next();
        if matches.next().is_some() {
            return Err("ambiguous truth contig in QNAME");
        }
        found
    };
    Ok(contig.map(|contig| TruthLocus {
        contig: contig.to_owned(),
        start,
        end,
    }))
}

/// Per-MAPQ-threshold stratified counts.
#[derive(Clone, Copy, Debug, Default)]
pub struct ThresholdCounts {
    pub correct_ge: u64,
    pub wrong_ge: u64,
}

/// Evaluation counters. All ratios are derived at report time.
#[derive(Clone, Debug, Default)]
pub struct EvalCounts {
    /// Total SAM records seen (headers excluded).
    pub total: u64,
    /// Primary SAM records, including unmapped reads.
    pub primary: u64,
    /// Records with a parseable truth locus.
    pub truth_parsed: u64,
    /// Truth-carrying records with no alignment (flag 0x4).
    pub unmapped: u64,
    /// Primary placement concordant with the truth locus.
    pub correct: u64,
    /// Primary placement discordant with the truth locus.
    pub wrong_locus: u64,
    /// Mapped primary records with truth and unavailable mapping quality.
    pub unknown_mapq: u64,
    /// Exact-score calibration counts for mapped primary reads with truth.
    pub mapq_reliability: MapqReliability,
    /// Metrics available with an independent truth dataset.
    pub independent_truth: Option<TruthCounts>,
    /// Correct placements whose CIGAR carries an insertion or deletion.
    pub indel_correct: u64,
    /// Wrong-locus placements whose CIGAR carries an insertion or deletion.
    pub indel_wrong: u64,
    /// `(threshold, counts)` in the order given by [`EvalConfig`].
    pub thresholds: Vec<(u8, ThresholdCounts)>,
}

impl EvalCounts {
    /// Truth-carrying reads that got a primary alignment.
    pub fn mapped(&self) -> u64 {
        self.truth_parsed - self.unmapped
    }

    /// Placement accuracy over mapped, truth-carrying reads.
    pub fn placement_accuracy(&self) -> f64 {
        let mapped = self.mapped();
        if mapped == 0 {
            return 0.0;
        }
        self.correct as f64 / mapped as f64
    }
}

/// Per-read attribution category, written to the dump file.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Category {
    NoTruth,
    Unmapped,
    Correct,
    WrongLocus,
}

impl Category {
    fn as_str(self) -> &'static str {
        match self {
            Category::NoTruth => "no_truth",
            Category::Unmapped => "unmapped",
            Category::Correct => "correct",
            Category::WrongLocus => "wrong_locus",
        }
    }
}

/// Contig-name equality tolerant of a `chr` prefix on either side.
fn contig_eq(a: &str, b: &str) -> bool {
    a == b || a.strip_prefix("chr") == Some(b) || b.strip_prefix("chr") == Some(a)
}

/// Score one SAM file. `dump`, when given, receives one TSV row per primary record:
/// `qname  category  mapq  rname  pos  truth_contig  truth_start  truth_end  indel`.
pub fn evaluate<W: Write + ?Sized>(
    reader: impl BufRead,
    cfg: &EvalConfig,
    dump: Option<&mut W>,
) -> std::io::Result<EvalCounts> {
    evaluate_with_truth(reader, cfg, dump, None)
}

/// Score a SAM file with optional independent truth for each primary segment.
pub fn evaluate_with_truth<W: Write + ?Sized>(
    mut reader: impl BufRead,
    cfg: &EvalConfig,
    mut dump: Option<&mut W>,
    mut independent_truth: Option<TruthDataset>,
) -> std::io::Result<EvalCounts> {
    if cfg.tolerance < 0 {
        return Err(std::io::Error::new(
            std::io::ErrorKind::InvalidInput,
            "placement tolerance must be nonnegative",
        ));
    }
    let mut counts = EvalCounts {
        thresholds: cfg
            .mapq_thresholds
            .iter()
            .map(|&t| (t, ThresholdCounts::default()))
            .collect(),
        ..EvalCounts::default()
    };
    if let Some(w) = dump.as_mut() {
        writeln!(
            w,
            "qname\tcategory\tmapq\trname\tpos\ttruth_contig\ttruth_start\ttruth_end\tindel"
        )?;
    }

    let mut line = String::new();
    let mut line_number = 0;
    let mut contigs = HashSet::new();
    loop {
        line.clear();
        if reader.read_line(&mut line)? == 0 {
            break;
        }
        line_number += 1;
        let text = line.trim_end_matches(['\r', '\n']);
        if let Some(sq) = text.strip_prefix("@SQ\t")
            && let Some(name) = sq.split('\t').find_map(|field| field.strip_prefix("SN:"))
        {
            contigs.insert(name.to_owned());
        }
        if text.is_empty() || text.starts_with('@') {
            continue;
        }
        counts.total += 1;

        let mut fields = text.split('\t');
        let qname = sam_field(&mut fields, line_number, "QNAME")?;
        let flag: u16 = sam_number(&mut fields, line_number, "FLAG")?;
        let rname = sam_field(&mut fields, line_number, "RNAME")?;
        let pos: u32 = sam_number(&mut fields, line_number, "POS")?;
        let mapq: u8 = sam_number(&mut fields, line_number, "MAPQ")?;
        let cigar = sam_field(&mut fields, line_number, "CIGAR")?;
        let mapped = flag & 0x4 == 0;
        if pos > i32::MAX as u32 || mapped && (pos == 0 || rname == "*") {
            return Err(invalid_sam_field(line_number, "POS/RNAME"));
        }
        if flag & 0x900 != 0 {
            continue;
        }
        counts.primary += 1;
        let legacy_indel = cigar.bytes().any(|b| matches!(b, b'I' | b'D'));
        let (truth, concordant, has_indel) = if let Some(dataset) = independent_truth.as_mut() {
            let comparison = dataset.observe(
                ObservedRead {
                    qname,
                    flag,
                    rname,
                    pos,
                    mapq,
                    cigar,
                },
                fields,
                line_number,
                cfg.tolerance,
            )?;
            match comparison {
                Some(hit) => (
                    Some(TruthLocus {
                        contig: hit.contig,
                        start: hit.start,
                        end: hit.end,
                    }),
                    hit.concordant,
                    hit.has_indel,
                ),
                None => (None, false, false),
            }
        } else {
            let truth = parse_truth_with_contigs(qname, &contigs).map_err(|message| {
                std::io::Error::new(
                    std::io::ErrorKind::InvalidData,
                    format!("SAM line {line_number}: {message} ({qname})"),
                )
            })?;
            let pos0 = i64::from(pos) - 1;
            let concordant = truth.as_ref().is_some_and(|locus| {
                contig_eq(rname, &locus.contig)
                    && pos0 >= locus.start.saturating_sub(cfg.tolerance)
                    && pos0 <= locus.end.saturating_add(cfg.tolerance)
            });
            (truth, concordant, legacy_indel)
        };
        let category = if truth.is_none() {
            Category::NoTruth
        } else {
            counts.truth_parsed += 1;
            if !mapped {
                counts.unmapped += 1;
                Category::Unmapped
            } else {
                counts.unknown_mapq += u64::from(mapq == 255);
                counts.mapq_reliability.observe(mapq, !concordant);
                if concordant {
                    counts.correct += 1;
                    counts.indel_correct += u64::from(has_indel);
                } else {
                    counts.wrong_locus += 1;
                    counts.indel_wrong += u64::from(has_indel);
                }
                for (threshold, bucket) in &mut counts.thresholds {
                    if mapq != 255 && mapq >= *threshold {
                        if concordant {
                            bucket.correct_ge += 1;
                        } else {
                            bucket.wrong_ge += 1;
                        }
                    }
                }
                if concordant {
                    Category::Correct
                } else {
                    Category::WrongLocus
                }
            }
        };
        if let Some(w) = dump.as_mut() {
            let (tc, ts, te) = match &truth {
                Some(t) => (t.contig.as_str(), t.start, t.end),
                None => ("*", 0, 0),
            };
            writeln!(
                w,
                "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                qname,
                category.as_str(),
                mapq,
                rname,
                pos,
                tc,
                ts,
                te,
                u8::from(has_indel),
            )?;
        }
    }
    counts.independent_truth = independent_truth.map(TruthDataset::finish);
    Ok(counts)
}

fn invalid_sam_field(line: usize, name: &str) -> std::io::Error {
    std::io::Error::new(
        std::io::ErrorKind::InvalidData,
        format!("SAM line {line}: invalid or missing {name}"),
    )
}

fn sam_field<'a>(
    fields: &mut impl Iterator<Item = &'a str>,
    line: usize,
    name: &str,
) -> std::io::Result<&'a str> {
    fields
        .next()
        .filter(|value| !value.is_empty())
        .ok_or_else(|| invalid_sam_field(line, name))
}

fn sam_number<'a, T: std::str::FromStr>(
    fields: &mut impl Iterator<Item = &'a str>,
    line: usize,
    name: &str,
) -> std::io::Result<T> {
    sam_field(fields, line, name)?
        .parse()
        .map_err(|_| invalid_sam_field(line, name))
}

/// Render the human- and grep-readable summary report.
pub fn render_report(counts: &EvalCounts) -> String {
    let mut out = String::new();
    let no_truth = counts.primary - counts.truth_parsed;
    let mapped = counts.mapped();
    let pct = |n: u64, d: u64| {
        if d == 0 {
            0.0
        } else {
            n as f64 * 100.0 / d as f64
        }
    };
    out.push_str(&format!(
        "[EVAL] total_records={} truth_parsed={} no_truth={} primary_records={}\n",
        counts.total, counts.truth_parsed, no_truth, counts.primary
    ));
    out.push_str(&format!(
        "[EVAL] unmapped={} ({:.2}% of truth-parsed)\n",
        counts.unmapped,
        pct(counts.unmapped, counts.truth_parsed)
    ));
    out.push_str(&format!(
        "[EVAL] mapped={} correct={} ({:.2}%) wrong_locus={} ({:.2}%) unknown_mapq={}\n",
        mapped,
        counts.correct,
        pct(counts.correct, mapped),
        counts.wrong_locus,
        pct(counts.wrong_locus, mapped),
        counts.unknown_mapq,
    ));
    out.push_str(&format!(
        "[EVAL] indel_bearing: correct={} wrong_locus={}\n",
        counts.indel_correct, counts.indel_wrong
    ));
    for (t, c) in &counts.thresholds {
        let usable = c.correct_ge + c.wrong_ge;
        out.push_str(&format!(
            "[EVAL] mapq>={}: correct={} wrong={} precision={:.2}% recall_of_correct={:.2}% (n={})\n",
            t,
            c.correct_ge,
            c.wrong_ge,
            pct(c.correct_ge, usable),
            pct(c.correct_ge, counts.correct.max(1)),
            usable,
        ));
    }
    if let Some(truth) = &counts.independent_truth {
        out.push_str(&truth.render_report());
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::BufReader;

    #[test]
    fn underscore_truth_resolves_contig_through_sam_dictionary() {
        let sam = concat!(
            "@SQ\tSN:chrUn_KI270442v1\tLN:10000\n",
            "read_tag_chrUn_KI270442v1_100_200\t0\tchrUn_KI270442v1\t101\t42\t100M\n",
        );
        let counts = evaluate(
            sam.as_bytes(),
            &EvalConfig {
                tolerance: 0,
                mapq_thresholds: vec![],
            },
            None::<&mut Vec<u8>>,
        )
        .unwrap();
        assert_eq!(
            (counts.correct, counts.wrong_locus, counts.truth_parsed),
            (1, 0, 1)
        );
        let ambiguous = format!("@SQ\tSN:KI270442v1\tLN:10000\n{sam}");
        let error = evaluate(
            ambiguous.as_bytes(),
            &EvalConfig {
                tolerance: 0,
                mapq_thresholds: vec![],
            },
            None::<&mut Vec<u8>>,
        )
        .unwrap_err();
        assert!(
            error
                .to_string()
                .contains("SAM line 3: ambiguous truth contig")
        );
    }

    #[test]
    fn nonprimary_records_do_not_change_accuracy() {
        let sam = concat!(
            "r:chr1:100-150\t0\tchr1\t101\t60\t50M\n",
            "r:chr1:100-150\t256\tchr2\t101\t60\t50M\n",
            "r:chr1:100-150\t2048\tchr2\t101\t60\t25M\n",
        );
        let counts = eval_sam(sam);
        assert_eq!(
            (
                counts.total,
                counts.primary,
                counts.correct,
                counts.wrong_locus
            ),
            (3, 1, 1, 0)
        );
    }

    #[test]
    fn parses_colon_form() {
        let t = parse_truth("sim42:chr20:1000-1150").unwrap();
        assert_eq!(t.contig, "chr20");
        assert_eq!((t.start, t.end), (1000, 1150));
    }

    #[test]
    fn parses_colon_form_with_mate_suffix() {
        let t = parse_truth("sim42:chr20:1000-1150/2").unwrap();
        assert_eq!(t.contig, "chr20");
        assert_eq!((t.start, t.end), (1000, 1150));
    }

    #[test]
    fn parses_underscore_form() {
        let t = parse_truth("read1_chr1_500_650").unwrap();
        assert_eq!(t.contig, "chr1");
        assert_eq!((t.start, t.end), (500, 650));
    }

    #[test]
    fn parses_underscore_form_with_mate_suffix() {
        let t = parse_truth("read1_chr1_500_650/1").unwrap();
        assert_eq!(t.contig, "chr1");
    }

    #[test]
    fn rejects_plain_names() {
        assert!(parse_truth("SRR1234567").is_none());
        assert!(parse_truth("read_1").is_none());
        assert!(parse_truth("sim:0001").is_none());
        assert!(parse_truth("").is_none());
    }

    fn cfg() -> EvalConfig {
        EvalConfig {
            tolerance: 150,
            mapq_thresholds: vec![13, 60],
        }
    }

    fn eval_sam(sam: &str) -> EvalCounts {
        evaluate(BufReader::new(sam.as_bytes()), &cfg(), None::<&mut Vec<u8>>).unwrap()
    }

    #[test]
    fn counts_categories_and_thresholds() {
        let sam = "\
@HD\tVN:1.6\tSO:unsorted
@SQ\tSN:chr1\tLN:1000000
sim:chr1:1000-1150\t0\tchr1\t1001\t60\t150M\t*\t0\t0\t*\t*
sim:chr1:2000-2150\t0\tchr1\t5001\t60\t150M\t*\t0\t0\t*\t*
sim:chr1:3000-3150\t4\t*\t0\t0\t*\t*\t0\t0\t*\t*
sim:chr1:4000-4150\t0\tchr1\t4051\t10\t140M1I9M\t*\t0\t0\t*\t*
SRR000001\t0\tchr1\t9999\t60\t150M\t*\t0\t0\t*\t*
";
        let c = eval_sam(sam);
        assert_eq!(c.total, 5);
        assert_eq!(c.truth_parsed, 4);
        assert_eq!(c.unmapped, 1);
        assert_eq!(c.correct, 2);
        assert_eq!(c.wrong_locus, 1);
        assert_eq!(c.indel_correct, 1);
        assert_eq!(c.indel_wrong, 0);
        // MAPQ>=13: the two correct (60, 10→no) → 1 correct; wrong is MQ60 → 1.
        let t13 = c.thresholds[0].1;
        assert_eq!((t13.correct_ge, t13.wrong_ge), (1, 1));
        // MAPQ>=60: one correct (the MQ10 indel read drops), one wrong.
        let t60 = c.thresholds[1].1;
        assert_eq!((t60.correct_ge, t60.wrong_ge), (1, 1));
    }

    #[test]
    fn tolerance_window_uses_truth_interval() {
        // Truth 1000-1150, tolerance 150 → accepted start range [850, 1300].
        let sam = "\
sim:chr1:1000-1150\t0\tchr1\t851\t60\t150M\t*\t0\t0\t*\t*
sim:chr1:1000-1150\t0\tchr1\t1301\t60\t150M\t*\t0\t0\t*\t*
sim:chr1:1000-1150\t0\tchr1\t1302\t60\t150M\t*\t0\t0\t*\t*
";
        let c = eval_sam(sam);
        assert_eq!(c.correct, 2);
        assert_eq!(c.wrong_locus, 1);
    }

    #[test]
    fn chr_prefix_is_tolerated() {
        let sam = "sim:20:1000-1150\t0\tchr20\t1001\t60\t150M\t*\t0\t0\t*\t*\n";
        let c = eval_sam(sam);
        assert_eq!(c.correct, 1);
    }

    #[test]
    fn report_renders_all_sections() {
        let sam = "\
sim:chr1:1000-1150\t0\tchr1\t1001\t60\t150M\t*\t0\t0\t*\t*
sim:chr1:2000-2150\t4\t*\t0\t0\t*\t*\t0\t0\t*\t*
";
        let c = eval_sam(sam);
        let report = render_report(&c);
        assert!(report.contains("total_records=2"));
        assert!(report.contains("unmapped=1"));
        assert!(report.contains("correct=1"));
        assert!(report.contains("mapq>=13"));
        assert!(report.contains("indel_bearing"));
    }

    #[test]
    fn dump_writes_one_row_per_record() {
        let sam = "\
sim:chr1:1000-1150\t0\tchr1\t1001\t60\t150M\t*\t0\t0\t*\t*
plain_name\t4\t*\t0\t0\t*\t*\t0\t0\t*\t*
";
        let mut buf: Vec<u8> = Vec::new();
        evaluate(BufReader::new(sam.as_bytes()), &cfg(), Some(&mut buf)).unwrap();
        let text = String::from_utf8(buf).unwrap();
        let rows: Vec<&str> = text.lines().collect();
        assert_eq!(rows.len(), 3); // header + 2 records
        assert!(rows[1].starts_with("sim:chr1:1000-1150\tcorrect\t60\tchr1\t1001"));
        assert!(rows[2].starts_with("plain_name\tno_truth\t0"));
    }
}
