use std::collections::{BTreeMap, HashMap};
use std::fmt::Write as _;
use std::io::{self, BufRead};

use super::{MapqReliability, invalid_sam_field, sam_field, sam_number};

const HEADER: &str = "qname\tsegment\tcontig\tstart\tstrand\tcigar\ttlen\tstratum";

#[derive(Clone, Copy, PartialEq, Eq)]
struct CigarOp {
    kind: u8,
    len: u32,
}

#[derive(PartialEq, Eq)]
struct Cigar(Vec<CigarOp>);

impl Cigar {
    // Placement scoring compares gap and clipping geometry. M, = and X
    // carry the same geometry and are interchangeable for this comparison.
    fn parse(text: &str) -> Option<Self> {
        let mut ops: Vec<CigarOp> = Vec::new();
        let mut len = 0u32;
        for byte in text.bytes() {
            if byte.is_ascii_digit() {
                len = len.checked_mul(10)?.checked_add(u32::from(byte - b'0'))?;
                continue;
            }
            let kind = match byte {
                b'=' | b'X' => b'M',
                b'M' | b'I' | b'D' | b'N' | b'S' | b'H' | b'P' => byte,
                _ => return None,
            };
            if len == 0 {
                return None;
            }
            if let Some(prev) = ops.last_mut().filter(|op| op.kind == kind) {
                prev.len = prev.len.checked_add(len)?;
            } else {
                ops.push(CigarOp { kind, len });
            }
            len = 0;
        }
        text.as_bytes()
            .last()
            .is_some_and(|byte| !byte.is_ascii_digit())
            .then_some(Self(ops))
    }

    fn spans(&self) -> (u64, u64) {
        let mut reference = 0;
        let mut query = 0;
        for op in &self.0 {
            if matches!(op.kind, b'M' | b'D' | b'N') {
                reference += u64::from(op.len);
            }
            if matches!(op.kind, b'M' | b'I' | b'S' | b'H') {
                query += u64::from(op.len);
            }
        }
        (reference, query)
    }

    fn has_indel(&self) -> bool {
        self.0.iter().any(|op| matches!(op.kind, b'I' | b'D'))
    }

    fn indels(&self, start: u32) -> impl Iterator<Item = (u64, CigarOp)> + '_ {
        self.0
            .iter()
            .scan(u64::from(start), |pos, &op| {
                let start = *pos;
                if matches!(op.kind, b'M' | b'D' | b'N') {
                    *pos += u64::from(op.len);
                }
                Some((start, op))
            })
            .filter(|(_, op)| matches!(op.kind, b'I' | b'D'))
    }
}

struct TruthRead {
    contig: String,
    start: u32,
    reverse: bool,
    cigars: Vec<Cigar>,
    tlen: i64,
    stratum: String,
    outcome: Option<Outcome>,
}

struct Outcome {
    placed: bool,
    mate_correct: bool,
}

/// Independent, per-segment ground truth keyed by QNAME and SAM segment role.
pub struct TruthDataset {
    templates: HashMap<String, [Option<TruthRead>; 3]>,
    counts: TruthCounts,
}

#[derive(Clone, Debug, Default)]
pub struct TruthCounts {
    pub expected: u64,
    pub missing: u64,
    pub wrong_strand: u64,
    pub cigar_correct: u64,
    pub indel_expected: u64,
    pub indel_correct: u64,
    pub unexpected_indel: u64,
    pub pairs_expected: u64,
    pub pairs_placed: u64,
    pub pairs_consistent: u64,
    pub strata: BTreeMap<String, MapqReliability>,
}

impl TruthCounts {
    pub(super) fn render_report(&self) -> String {
        let mut out = format!(
            "[TRUTH] expected={} missing={} wrong_strand={} cigar_correct={}\n[TRUTH] indel_expected={} indel_correct={} unexpected_indel={}\n[TRUTH] pairs_expected={} pairs_placed={} pairs_consistent={}\n",
            self.expected,
            self.missing,
            self.wrong_strand,
            self.cigar_correct,
            self.indel_expected,
            self.indel_correct,
            self.unexpected_indel,
            self.pairs_expected,
            self.pairs_placed,
            self.pairs_consistent,
        );
        for (stratum, reliability) in &self.strata {
            let _ = writeln!(out, "[TRUTH] stratum={stratum}");
            out.push_str(&reliability.render_report());
        }
        out
    }
}

pub(super) struct ObservedRead<'a> {
    pub qname: &'a str,
    pub flag: u16,
    pub rname: &'a str,
    pub pos: u32,
    pub mapq: u8,
    pub cigar: &'a str,
}

pub(super) struct TruthComparison {
    pub contig: String,
    pub start: i64,
    pub end: i64,
    pub concordant: bool,
    pub has_indel: bool,
}

impl TruthDataset {
    /// Read a TSV with a header and one row per primary segment.
    ///
    /// Use segment 0 for unpaired reads and 1 or 2 for paired reads. Start is
    /// 0-based and CIGAR is reference-oriented. Equivalent alignments at the
    /// same start may be listed with a pipe between CIGARs. Both mate rows are
    /// required for a pair. TLEN is signed as in SAM, with zero for unpaired
    /// reads and pairs spanning distinct contigs. Stratum is an optional
    /// label, represented by a dot when unassigned.
    pub fn read(reader: impl BufRead) -> io::Result<Self> {
        let mut lines = reader.lines();
        if lines.next().transpose()?.as_deref() != Some(HEADER) {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!("expected truth TSV header: {HEADER}"),
            ));
        }
        let mut result = Self {
            templates: HashMap::new(),
            counts: TruthCounts::default(),
        };
        for (index, line) in lines.enumerate() {
            let line = line?;
            let invalid = |message| {
                io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!("truth TSV line {}: {message}", index + 2),
                )
            };
            let columns: Vec<_> = line.split('\t').collect();
            let [name, segment, contig, start, strand, cigar, tlen, stratum] = columns.as_slice()
            else {
                return Err(invalid("expected eight columns"));
            };
            let segment = segment
                .parse::<usize>()
                .ok()
                .filter(|s| *s <= 2)
                .ok_or_else(|| invalid("segment must be 0, 1 or 2"))?;
            let start = start
                .parse::<u32>()
                .ok()
                .filter(|pos| *pos < i32::MAX as u32)
                .ok_or_else(|| invalid("invalid start"))?;
            let reverse = match *strand {
                "+" => false,
                "-" => true,
                _ => return Err(invalid("strand must be + or -")),
            };
            let cigars: Vec<_> = cigar
                .split('|')
                .map(Cigar::parse)
                .collect::<Option<_>>()
                .ok_or_else(|| invalid("invalid CIGAR"))?;
            let (ref_span, query_span) = cigars[0].spans();
            let has_indel = cigars[0].has_indel();
            if ref_span == 0
                || query_span == 0
                || u64::from(start) + ref_span > i32::MAX as u64
                || cigars.iter().skip(1).any(|alt| {
                    alt.spans() != (ref_span, query_span) || alt.has_indel() != has_indel
                })
            {
                return Err(invalid(
                    "CIGAR alternatives must share nonzero spans and indel class",
                ));
            }
            let tlen = tlen
                .parse::<i32>()
                .map(i64::from)
                .map_err(|_| invalid("invalid TLEN"))?;
            if name.is_empty()
                || *name == "*"
                || contig.is_empty()
                || *contig == "*"
                || name.bytes().any(|byte| byte.is_ascii_whitespace())
                || contig.bytes().any(|byte| byte.is_ascii_whitespace())
                || stratum.is_empty()
                || stratum.bytes().any(|byte| byte.is_ascii_whitespace())
                || segment == 0 && tlen != 0
            {
                return Err(invalid("invalid QNAME, contig, stratum or unpaired TLEN"));
            }
            let template = result.templates.entry((*name).to_owned()).or_default();
            if template[segment].is_some() {
                return Err(invalid("duplicate QNAME and segment"));
            }
            template[segment] = Some(TruthRead {
                contig: (*contig).to_owned(),
                start,
                reverse,
                cigars,
                tlen,
                stratum: (*stratum).to_owned(),
                outcome: None,
            });
            result.counts.expected += 1;
            result.counts.indel_expected += u64::from(has_indel);
        }
        if result.counts.expected == 0 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "empty truth TSV",
            ));
        }
        for (name, template) in &result.templates {
            match template {
                [Some(_), None, None] => {}
                [None, Some(first), Some(second)]
                    if first.tlen == -second.tlen
                        && (first.contig == second.contig || first.tlen == 0) =>
                {
                    result.counts.pairs_expected += 1;
                }
                _ => {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        format!(
                            "truth TSV: invalid segment combination or inconsistent TLEN for {name}"
                        ),
                    ));
                }
            }
        }
        Ok(result)
    }

    pub(super) fn observe<'a>(
        &mut self,
        observed: ObservedRead<'a>,
        mut mate_fields: impl Iterator<Item = &'a str>,
        line: usize,
        tolerance: i64,
    ) -> io::Result<Option<TruthComparison>> {
        let Some(template) = self.templates.get_mut(observed.qname) else {
            return Ok(None);
        };
        let segment = match observed.flag & 0xc1 {
            0 => 0,
            0x41 => 1,
            0x81 => 2,
            _ => return Err(invalid_sam_field(line, "segment FLAG")),
        };
        let (truth, mate) = match template {
            [Some(truth), None, None] if segment == 0 => (truth, None),
            [None, Some(first), Some(second)] if segment == 1 => (first, Some(second)),
            [None, Some(first), Some(second)] if segment == 2 => (second, Some(first)),
            _ => return Err(invalid_sam_field(line, "segment role for truth QNAME")),
        };
        if truth.outcome.is_some() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!(
                    "SAM line {line}: duplicate primary record for {} segment {segment}",
                    observed.qname
                ),
            ));
        }

        let mapped = observed.flag & 0x4 == 0;
        let pos0 = observed.pos.saturating_sub(1);
        let reverse = observed.flag & 0x10 != 0;
        let locus = mapped
            && observed.rname == truth.contig
            && i64::from(pos0.abs_diff(truth.start)) <= tolerance;
        let concordant = locus && reverse == truth.reverse;
        let has_indel = truth.cigars[0].has_indel();
        let mut mate_correct = false;
        if mapped {
            let cigar =
                Cigar::parse(observed.cigar).ok_or_else(|| invalid_sam_field(line, "CIGAR"))?;
            self.counts.wrong_strand += u64::from(locus && !concordant);
            self.counts.cigar_correct +=
                u64::from(concordant && pos0 == truth.start && truth.cigars.contains(&cigar));
            self.counts.indel_correct += u64::from(
                concordant
                    && has_indel
                    && truth
                        .cigars
                        .iter()
                        .any(|expected| expected.indels(truth.start).eq(cigar.indels(pos0))),
            );
            self.counts.unexpected_indel +=
                u64::from(concordant && !has_indel && cigar.has_indel());
            if truth.stratum != "." {
                self.counts
                    .strata
                    .entry(truth.stratum.clone())
                    .or_default()
                    .observe(observed.mapq, !concordant);
            }
            if let Some(mate) = mate {
                let mate_contig = sam_field(&mut mate_fields, line, "RNEXT")?;
                let mate_pos: u32 = sam_number(&mut mate_fields, line, "PNEXT")?;
                let tlen: i64 = sam_number(&mut mate_fields, line, "TLEN")?;
                let mate_contig = if mate_contig == "=" {
                    observed.rname
                } else {
                    mate_contig
                };
                mate_correct = observed.flag & 0x8 == 0
                    && (observed.flag & 0x20 != 0) == mate.reverse
                    && mate_contig == mate.contig
                    && mate_pos == mate.start + 1
                    && tlen == truth.tlen;
            }
        }
        truth.outcome = Some(Outcome {
            placed: concordant,
            mate_correct,
        });
        Ok(Some(TruthComparison {
            contig: truth.contig.clone(),
            start: i64::from(truth.start),
            end: i64::from(truth.start) + truth.cigars[0].spans().0 as i64,
            concordant,
            has_indel,
        }))
    }

    pub(super) fn finish(mut self) -> TruthCounts {
        for template in self.templates.into_values() {
            let [single, first, second] = template;
            for truth in [single.as_ref(), first.as_ref(), second.as_ref()]
                .into_iter()
                .flatten()
            {
                self.counts.missing += u64::from(truth.outcome.is_none());
            }
            if let (Some(first), Some(second)) = (
                first.and_then(|read| read.outcome),
                second.and_then(|read| read.outcome),
            ) {
                let placed = first.placed && second.placed;
                self.counts.pairs_placed += u64::from(placed);
                self.counts.pairs_consistent +=
                    u64::from(placed && first.mate_correct && second.mate_correct);
            }
        }
        self.counts
    }
}
