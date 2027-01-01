use std::collections::HashSet;
use std::fs::File;
use std::io::{self, BufRead, BufWriter, Read, Write};
use std::path::Path;

use anyhow::{Context, Result};
use kira_fastq::FastqReader as KiraFastqReader;
use memmap2::Mmap;
use needletail::parse_fastx_reader;

use crate::types::{
    Alignment, CigarKind, CigarOp, MateInfo, PairRole, ReadRecord, RefBases, RefSeq, Reference,
};

pub(crate) mod binary;
pub(crate) mod staged_sam;

/// Load reference sequences from FASTA using mmap.
pub fn read_reference<P: AsRef<Path>>(path: P) -> Result<Reference> {
    let mut sequences = Vec::new();
    visit_reference(path, |seq| {
        sequences.push(seq);
        Ok(())
    })?;
    Ok(Reference { sequences })
}

pub(crate) fn visit_reference(
    path: impl AsRef<Path>,
    mut visit: impl FnMut(RefSeq) -> Result<()>,
) -> Result<()> {
    let path = path.as_ref();
    #[cfg(feature = "kref")]
    if path
        .extension()
        .is_some_and(|ext| ext.eq_ignore_ascii_case("kref"))
    {
        return visit_kref(path, visit);
    }
    let mut reader = open_fastx_reader(path)?.reader;
    let mut names = HashSet::new();
    while let Some(record) = reader.next() {
        let record = record.context("read reference record")?;
        let raw = record.id();
        // SAM/BAM `SN:` forbids whitespace; trim defensively.
        let trimmed = raw
            .split(|b: &u8| b.is_ascii_whitespace())
            .next()
            .unwrap_or(raw);
        let name = std::str::from_utf8(trimmed).context("decode FASTA contig name")?;
        check_contig_name(name, &mut names)?;
        let mut seq = record.seq().to_vec();
        for base in &mut seq {
            *base = match base.to_ascii_uppercase() {
                b'A' | b'C' | b'G' | b'T' | b'R' | b'Y' | b'S' | b'W' | b'K' | b'M' | b'B'
                | b'D' | b'H' | b'V' | b'N' => base.to_ascii_uppercase(),
                _ => b'N',
            };
        }
        visit(RefSeq {
            name: name.to_owned(),
            bases: RefBases::Owned(seq),
        })?;
    }
    Ok(())
}

#[cfg(feature = "kref")]
fn visit_kref(path: &Path, mut visit: impl FnMut(RefSeq) -> Result<()>) -> Result<()> {
    use kira_reference::interop::{SequencePolicy, SequenceProvider};
    use kira_reference::{Interval, ReferenceDb};

    let db = ReferenceDb::open_subset(path, 1 << 30, kira_reference::ReferenceScope::Sequence)
        .context("open KREF reference")?;
    let provider = SequenceProvider::new(&db, SequencePolicy::AlignerDna)?;
    let mut names = HashSet::new();
    for item in db
        .checked_sequence_identities()
        .context("read ordered KREF sequence dictionary")?
    {
        let item = item?;
        let name = item.name.as_ref();
        check_contig_name(name, &mut names)?;
        let length = provider.length(name)?;
        anyhow::ensure!(
            item.length == length,
            "invalid KREF sequence length for {name}",
        );
        let mut sequence = Vec::new();
        provider.read_span(name, Interval::new(0, length)?, &mut sequence)?;
        visit(RefSeq {
            name: name.to_owned(),
            bases: RefBases::Owned(sequence),
        })?;
    }
    anyhow::ensure!(!names.is_empty(), "KREF has no reference sequences");
    Ok(())
}

pub(crate) fn check_contig_name(name: &str, seen: &mut HashSet<String>) -> Result<()> {
    anyhow::ensure!(!name.is_empty(), "empty reference contig name");
    anyhow::ensure!(
        seen.insert(name.to_owned()),
        "duplicate reference contig name {name:?}"
    );
    Ok(())
}

pub(crate) fn canonical_contig_name(name: &str) -> &str {
    name.split_once(|c: char| c.is_ascii_whitespace())
        .map_or(name, |(canonical, _)| canonical)
}

/// Pairing strategy for `ReadStream`.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum IngestMode {
    Unpaired,
    TwoFile,
    Interleaved,
}

/// Stream reads in batches of approximate total bases using mmap.
pub struct ReadStream {
    readers: Vec<FastqReaderWithProgress>,
    current: usize,
    batch_bases: usize,
    progress: ReadProgress,
    completed_bytes: u64,
    mode: IngestMode,
    /// Counter for assigning stable `pair_id`s when in a paired mode.
    pair_counter: u64,
    pilot: std::collections::VecDeque<ReadRecord>,
    max_batch_reads: usize,
    /// Keep the FASTQ comment on each read (`-C`).
    keep_comment: bool,
}

/// `-` names standard input, as it does for bwa-mem and samtools.
#[inline]
pub fn is_stdin_path(path: &Path) -> bool {
    path.as_os_str() == "-"
}

impl ReadStream {
    pub fn new<P: AsRef<Path>>(path: P, batch_bases: usize) -> Result<Self> {
        Self::new_multi(&[path.as_ref().to_path_buf()], batch_bases)
    }

    pub fn new_multi(paths: &[std::path::PathBuf], batch_bases: usize) -> Result<Self> {
        Self::new_multi_with_mode(paths, batch_bases, IngestMode::Unpaired)
    }

    /// Construct a `ReadStream` with an explicit pairing mode.
    pub fn new_multi_with_mode(
        paths: &[std::path::PathBuf],
        batch_bases: usize,
        mode: IngestMode,
    ) -> Result<Self> {
        Self::new_multi_with_opts(paths, batch_bases, mode, false)
    }

    /// [`Self::new_multi_with_mode`] that also keeps the FASTQ comment (the
    /// header text after the first whitespace) on every read, for `-C`.
    pub fn new_multi_with_opts(
        paths: &[std::path::PathBuf],
        batch_bases: usize,
        mode: IngestMode,
        keep_comment: bool,
    ) -> Result<Self> {
        if paths.is_empty() {
            return Err(anyhow::anyhow!("no reads input provided"));
        }
        if paths.iter().filter(|p| is_stdin_path(p)).count() > 1 {
            return Err(anyhow::anyhow!("only one reads input may be `-` (stdin)"));
        }
        match mode {
            IngestMode::TwoFile if paths.len() != 2 => {
                return Err(anyhow::anyhow!(
                    "paired (two-file) mode requires exactly 2 FASTQ inputs, got {}",
                    paths.len()
                ));
            }
            IngestMode::Interleaved if paths.len() != 1 => {
                return Err(anyhow::anyhow!(
                    "interleaved paired mode requires exactly 1 FASTQ input, got {}",
                    paths.len()
                ));
            }
            _ => {}
        }
        let mut readers = Vec::with_capacity(paths.len());
        let mut total = 0u64;
        for path in paths {
            let fastq = open_fastq_reader(path)?;
            total = total.saturating_add(fastq.total_bytes);
            readers.push(fastq);
        }
        Ok(Self {
            readers,
            current: 0,
            batch_bases,
            progress: ReadProgress {
                total_bytes: total,
                read_bytes: 0,
            },
            completed_bytes: 0,
            mode,
            pair_counter: 0,
            pilot: Default::default(),
            max_batch_reads: usize::MAX,
            keep_comment,
        })
    }

    pub fn mode(&self) -> IngestMode {
        self.mode
    }

    pub(crate) fn sample_pairs(&mut self) -> Result<&[ReadRecord]> {
        use crate::pipeline::insert_estimate::{MIN_SAMPLES, PILOT_BASES};
        debug_assert!(self.mode != IngestMode::Unpaired);
        let mut previous = std::mem::take(&mut self.pilot);
        let offset = previous.len();
        let original = std::mem::replace(&mut self.batch_bases, PILOT_BASES);
        self.max_batch_reads = 2 * MIN_SAMPLES;
        let sample = self.next_batch();
        self.max_batch_reads = usize::MAX;
        self.batch_bases = original;
        previous.extend(sample?.unwrap_or_default());
        self.pilot = previous;
        Ok(&self.pilot.make_contiguous()[offset..])
    }

    pub fn next_batch(&mut self) -> Result<Option<Vec<ReadRecord>>> {
        if !self.pilot.is_empty() {
            let mut bases = 0;
            let mut count = 0;
            for read in &self.pilot {
                bases += read.seq.len();
                count += 1;
                if count % 2 == 0 && bases >= self.batch_bases {
                    break;
                }
            }
            return Ok(Some(self.pilot.drain(..count).collect()));
        }
        match self.mode {
            IngestMode::Unpaired => self.next_batch_unpaired(),
            IngestMode::TwoFile => self.next_batch_two_file(),
            IngestMode::Interleaved => self.next_batch_interleaved(),
        }
    }

    fn next_batch_unpaired(&mut self) -> Result<Option<Vec<ReadRecord>>> {
        let mut reads = Vec::new();
        let mut bases = 0usize;
        let keep_comment = self.keep_comment;
        while self.current < self.readers.len() {
            let idx = self.current;
            let record = self.readers[idx].next_extracted(keep_comment)?;
            if let Some(read) = record {
                bases += read.seq.len();
                reads.push(read);

                let consumed = self.readers[idx].consumed();
                self.progress.read_bytes = self.completed_bytes.saturating_add(consumed);

                if bases >= self.batch_bases || reads.len() >= self.max_batch_reads {
                    break;
                }
            } else {
                self.completed_bytes = self
                    .completed_bytes
                    .saturating_add(self.readers[idx].total_bytes);
                self.progress.read_bytes = self.completed_bytes;
                self.current += 1;
            }
        }
        if reads.is_empty() {
            Ok(None)
        } else {
            Ok(Some(reads))
        }
    }

    /// Read one record from `readers[which]` and extract.
    #[allow(clippy::type_complexity)]
    fn read_one(&mut self, which: usize) -> Result<Option<ReadRecord>> {
        let keep_comment = self.keep_comment;
        self.readers[which]
            .next_extracted(keep_comment)
            .with_context(|| format!("read input file {which}"))
    }

    /// Two-file paired ingestion.
    fn next_batch_two_file(&mut self) -> Result<Option<Vec<ReadRecord>>> {
        let mut reads = Vec::new();
        let mut bases = 0usize;
        loop {
            let rec1 = self.read_one(0)?;
            let rec2 = self.read_one(1)?;
            match (rec1, rec2) {
                (Some(mut r1), Some(mut r2)) => {
                    assert_paired_ids(&r1.id, &r2.id)?;
                    bases += r1.seq.len() + r2.seq.len();
                    self.pair_counter += 1;
                    r1.pair_role = PairRole::R1;
                    r2.pair_role = PairRole::R2;
                    reads.extend([r1, r2]);

                    let consumed1 = self.readers[0].consumed();
                    let consumed2 = self.readers[1].consumed();
                    self.progress.read_bytes = consumed1.saturating_add(consumed2);

                    if bases >= self.batch_bases || reads.len() >= self.max_batch_reads {
                        break;
                    }
                }
                (None, None) => break,
                (Some(_), None) | (None, Some(_)) => {
                    return Err(anyhow::anyhow!(
                        "paired FASTQ files have unequal record counts (one finished before the other)"
                    ));
                }
            }
        }
        if reads.is_empty() {
            Ok(None)
        } else {
            Ok(Some(reads))
        }
    }

    /// Single-file interleaved ingestion: consecutive records are R1/R2 of the same template.
    fn next_batch_interleaved(&mut self) -> Result<Option<Vec<ReadRecord>>> {
        let mut reads = Vec::new();
        let mut bases = 0usize;
        loop {
            let rec1 = self.read_one(0)?;
            let rec2 = self.read_one(0)?;
            match (rec1, rec2) {
                (Some(mut r1), Some(mut r2)) => {
                    assert_paired_ids(&r1.id, &r2.id)?;
                    bases += r1.seq.len() + r2.seq.len();
                    self.pair_counter += 1;
                    r1.pair_role = PairRole::R1;
                    r2.pair_role = PairRole::R2;
                    reads.extend([r1, r2]);

                    self.progress.read_bytes = self.readers[0].consumed();

                    if bases >= self.batch_bases || reads.len() >= self.max_batch_reads {
                        break;
                    }
                }
                (None, None) => break,
                (Some(_), None) => {
                    return Err(anyhow::anyhow!(
                        "interleaved FASTQ has an odd number of records — R1 without matching R2"
                    ));
                }
                (None, Some(_)) => unreachable!("reader yielded record after None"),
            }
        }
        if reads.is_empty() {
            Ok(None)
        } else {
            Ok(Some(reads))
        }
    }

    pub fn total_bytes(&self) -> u64 {
        self.progress.total_bytes
    }

    pub fn bytes_read(&self) -> u64 {
        self.progress.bytes_read()
    }
}

struct FastxReaderWithProgress {
    reader: Box<dyn needletail::FastxReader>,
}

struct ReadProgress {
    total_bytes: u64,
    read_bytes: u64,
}

impl ReadProgress {
    fn bytes_read(&self) -> u64 {
        self.read_bytes
    }
}

fn open_fastx_reader<P: AsRef<Path>>(path: P) -> Result<FastxReaderWithProgress> {
    let file = File::open(path.as_ref()).context("open FASTA/FASTQ")?;
    let mmap = unsafe { Mmap::map(&file).context("mmap FASTA/FASTQ")? };
    let reader = io::Cursor::new(mmap);
    let fastx_reader = parse_fastx_reader(reader).context("parse FASTA/FASTQ")?;
    Ok(FastxReaderWithProgress {
        reader: fastx_reader,
    })
}

/// One read input. FASTQ goes through kira-fastq (mmap / parallel BGZF);
/// FASTA reads (no qualities) go through needletail, which the reference
/// parser already uses.
#[allow(clippy::large_enum_variant)] // one per input file
enum ReadBackend {
    Fastq(KiraFastqReader),
    Fasta {
        reader: Box<dyn needletail::FastxReader>,
        /// Decoded bytes consumed so far (needletail reports the record's
        /// byte position in the decoded stream).
        consumed: u64,
    },
}

struct FastqReaderWithProgress {
    backend: ReadBackend,
    total_bytes: u64,
    basis: ProgressBasis,
}

impl FastqReaderWithProgress {
    /// Position in the file's own bytes, for the progress bar. `tell()` means
    /// different things per backend, so the conversion lives here rather than
    /// at the three call sites.
    fn consumed(&self) -> u64 {
        let decoded = match &self.backend {
            ReadBackend::Fastq(reader) => {
                let voff = reader.tell();
                match self.basis {
                    ProgressBasis::FileBytes => voff.get(),
                    ProgressBasis::BgzfVirtual => voff.compressed(),
                    ProgressBasis::Decoded => voff.get() / FASTQ_GZIP_RATIO,
                }
            }
            ReadBackend::Fasta { consumed, .. } => match self.basis {
                ProgressBasis::FileBytes => *consumed,
                _ => *consumed / FASTQ_GZIP_RATIO,
            },
        };
        decoded.min(self.total_bytes)
    }

    /// Next record as `(id, seq, qual, comment)`, with the mate suffix
    /// stripped from the id and the bases normalised to ACGTN. FASTA reads
    /// carry `qual: None`.
    fn next_extracted(&mut self, keep_comment: bool) -> Result<Option<ReadRecord>> {
        match &mut self.backend {
            ReadBackend::Fastq(reader) => {
                let rec = reader
                    .next()
                    .map_err(|e| anyhow::anyhow!("read FASTQ record: {e:?}"))?;
                Ok(rec.map(|r| {
                    let id = extract_fastq_id(r.header());
                    let comment = if keep_comment {
                        extract_fastq_comment(r.header())
                    } else {
                        None
                    };
                    ingest_read(id, r.seq().to_vec(), Some(r.qual().to_vec()), comment)
                }))
            }
            ReadBackend::Fasta { reader, consumed } => {
                let Some(rec) = reader.next() else {
                    return Ok(None);
                };
                let rec = rec.map_err(|e| anyhow::anyhow!("read FASTA record: {e}"))?;
                *consumed = rec.position().byte();
                let id = extract_fastq_id(rec.id());
                let comment = if keep_comment {
                    extract_fastq_comment(rec.id())
                } else {
                    None
                };
                let seq = rec.seq().into_owned();
                let qual = rec.qual().map(|q| q.to_vec());
                Ok(Some(ingest_read(id, seq, qual, comment)))
            }
        }
    }
}

/// How a reader's `tell()` maps onto progress through the file.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
enum ProgressBasis {
    /// A byte offset into the file itself (plain FASTQ).
    FileBytes,
    /// A BGZF virtual offset — its block offset is a real file position.
    BgzfVirtual,
    /// Decoded bytes consumed (gzip, and the parallel BGZF reader). Scaled
    /// back into file bytes by [`FASTQ_GZIP_RATIO`].
    Decoded,
}

/// Decompressed-to-compressed size ratio assumed when a reader reports decoded
/// bytes: 2.9x on HG002 (748 MB of BGZF holding 2.2 GB of FASTQ). Only scales
/// the progress bar, which clamps at the file size either way.
const FASTQ_GZIP_RATIO: u64 = 3;

/// Compression of an input file, from its magic bytes rather than its name —
/// `bgzip` writes BGZF into plain `.gz` names.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
enum InputCompression {
    Plain,
    Gzip,
    Bgzf,
}

/// BGZF is gzip with an `FEXTRA` field carrying the `BC` subfield (SAM spec
/// §4.1); anything else with the gzip magic is ordinary gzip.
fn detect_compression(path: &Path) -> Result<InputCompression> {
    let mut head = [0u8; 16];
    let mut f = File::open(path).with_context(|| format!("open {}", path.display()))?;
    let mut filled = 0usize;
    while filled < head.len() {
        match f
            .read(&mut head[filled..])
            .context("read FASTQ header bytes")?
        {
            0 => break,
            n => filled += n,
        }
    }
    if filled < 2 || head[0] != 0x1f || head[1] != 0x8b {
        return Ok(InputCompression::Plain);
    }
    let has_extra = filled >= 4 && (head[3] & 0x04) != 0;
    if has_extra && filled >= 14 && head[12] == b'B' && head[13] == b'C' {
        return Ok(InputCompression::Bgzf);
    }
    Ok(InputCompression::Gzip)
}

/// `KIRA_BGZF_THREADS` — workers used to inflate a BGZF input, samtools' `-@`
/// for FASTQ input. BGZF blocks are independent, so this scales: HG002 R1
/// decodes in 5.0 s on one thread, 2.1 s on two and 1.1 s on four. Decoding
/// overlaps alignment, so the default stops at 2 rather than taking cores the
/// aligner wants — and it is *per input file*, so a two-file paired run spends
/// twice this. `1` keeps the single-threaded backend (and exact, unestimated
/// BGZF progress); `0` selects the default.
fn bgzf_decode_threads() -> usize {
    static V: std::sync::OnceLock<usize> = std::sync::OnceLock::new();
    *V.get_or_init(|| {
        let requested = crate::knobs::value("KIRA_BGZF_THREADS")
            .ok()
            .and_then(|s| s.parse::<usize>().ok())
            .unwrap_or(0);
        let cores = std::thread::available_parallelism()
            .map(|n| n.get())
            .unwrap_or(1);
        if requested > 0 {
            requested.min(cores.max(1))
        } else if cores >= 4 {
            2
        } else {
            1
        }
    })
}

fn open_fastq_reader<P: AsRef<Path>>(path: P) -> Result<FastqReaderWithProgress> {
    let path = path.as_ref();
    if is_stdin_path(path) {
        return open_stdin_reader();
    }
    let total_bytes = File::open(path)
        .and_then(|f| f.metadata())
        .context("stat FASTQ")?
        .len();
    let open_err = |e| anyhow::anyhow!("open FASTQ/FASTQ.GZ/BGZF: {e:?}");
    let threads = bgzf_decode_threads();
    let compression = detect_compression(path)?;
    if first_decoded_byte(path, compression)? == Some(b'>') {
        let reader = needletail::parse_fastx_file(path)
            .map_err(|e| anyhow::anyhow!("open FASTA reads {}: {e}", path.display()))?;
        return Ok(FastqReaderWithProgress {
            backend: ReadBackend::Fasta {
                reader,
                consumed: 0,
            },
            total_bytes,
            basis: if compression == InputCompression::Plain {
                ProgressBasis::FileBytes
            } else {
                ProgressBasis::Decoded
            },
        });
    }
    let (reader, basis) = match compression {
        InputCompression::Bgzf if threads > 1 => (
            KiraFastqReader::from_bgzf_path_parallel(path, threads).map_err(open_err)?,
            ProgressBasis::Decoded,
        ),
        InputCompression::Bgzf => (
            KiraFastqReader::from_path_auto(path).map_err(open_err)?,
            ProgressBasis::BgzfVirtual,
        ),
        InputCompression::Gzip => (
            KiraFastqReader::from_path_auto(path).map_err(open_err)?,
            ProgressBasis::Decoded,
        ),
        InputCompression::Plain => (
            KiraFastqReader::from_path_auto(path).map_err(open_err)?,
            ProgressBasis::FileBytes,
        ),
    };
    Ok(FastqReaderWithProgress {
        backend: ReadBackend::Fastq(reader),
        total_bytes,
        basis,
    })
}

/// First byte of the (decompressed) input, to tell FASTA (`>`) from FASTQ
/// (`@`). `None` for an empty input.
fn first_decoded_byte(path: &Path, compression: InputCompression) -> Result<Option<u8>> {
    let file = File::open(path).with_context(|| format!("open {}", path.display()))?;
    let mut first = [0u8; 1];
    let n = match compression {
        InputCompression::Plain => io::BufReader::new(file).read(&mut first),
        _ => flate2::bufread::MultiGzDecoder::new(io::BufReader::new(file)).read(&mut first),
    }
    .with_context(|| format!("read {}", path.display()))?;
    Ok((n == 1).then_some(first[0]))
}

/// Reads from standard input, plain or gzip/BGZF (sniffed from the first two
/// bytes, as `bwa mem ref -` / `samtools import -` do). No byte total is
/// known, so the progress bar stays indeterminate.
fn open_stdin_reader() -> Result<FastqReaderWithProgress> {
    let mut stdin = io::BufReader::with_capacity(1 << 20, io::stdin());
    let magic = {
        let buf = stdin.fill_buf().context("read stdin")?;
        (buf.first().copied(), buf.get(1).copied())
    };
    // CRLF is normalised *after* decompression: a pipe delivers the file in
    // arbitrary pieces, and the stream parser only tolerates CRLF when both
    // bytes arrive in the same piece.
    let mut decoded: io::BufReader<Box<dyn io::Read + Send>> = if magic == (Some(0x1f), Some(0x8b))
    {
        // Multi-member so BGZF (one member per block) decodes to the end.
        let dec = flate2::bufread::MultiGzDecoder::new(stdin);
        io::BufReader::with_capacity(1 << 20, Box::new(CrlfToLf::new(dec)))
    } else {
        io::BufReader::with_capacity(1 << 20, Box::new(CrlfToLf::new(stdin)))
    };
    let first = decoded.fill_buf().context("read stdin")?.first().copied();
    let backend = if first == Some(b'>') {
        let reader = parse_fastx_reader(decoded).context("parse FASTA reads from stdin")?;
        ReadBackend::Fasta {
            reader,
            consumed: 0,
        }
    } else {
        ReadBackend::Fastq(KiraFastqReader::from_reader(decoded))
    };
    Ok(FastqReaderWithProgress {
        backend,
        total_bytes: 0,
        basis: ProgressBasis::Decoded,
    })
}

/// `Read` adapter turning `\r\n` into `\n` across read boundaries, so FASTQ
/// piped from Windows tools parses the same as it does from a file.
struct CrlfToLf<R: io::Read> {
    inner: R,
    raw: Vec<u8>,
    staged: Vec<u8>,
    pos: usize,
    /// A `\r` was seen at the end of the previous piece; its fate depends on
    /// the next byte.
    pending_cr: bool,
}

impl<R: io::Read> CrlfToLf<R> {
    fn new(inner: R) -> Self {
        Self {
            inner,
            raw: vec![0u8; 256 * 1024],
            staged: Vec::with_capacity(256 * 1024),
            pos: 0,
            pending_cr: false,
        }
    }

    /// Pull the next non-empty piece from `inner` into `staged`, normalised.
    /// Leaves `staged` empty only at EOF.
    fn refill(&mut self) -> io::Result<()> {
        self.staged.clear();
        self.pos = 0;
        loop {
            let n = self.inner.read(&mut self.raw)?;
            if n == 0 {
                if self.pending_cr {
                    self.staged.push(b'\r');
                    self.pending_cr = false;
                }
                return Ok(());
            }
            for &b in &self.raw[..n] {
                match (self.pending_cr, b) {
                    (true, b'\n') => {
                        self.staged.push(b'\n');
                        self.pending_cr = false;
                    }
                    (true, b'\r') => self.staged.push(b'\r'),
                    (true, other) => {
                        self.staged.push(b'\r');
                        self.staged.push(other);
                        self.pending_cr = false;
                    }
                    (false, b'\r') => self.pending_cr = true,
                    (false, other) => self.staged.push(other),
                }
            }
            if !self.staged.is_empty() {
                return Ok(());
            }
        }
    }
}

impl<R: io::Read> io::Read for CrlfToLf<R> {
    fn read(&mut self, out: &mut [u8]) -> io::Result<usize> {
        if out.is_empty() {
            return Ok(0);
        }
        if self.pos == self.staged.len() {
            self.refill()?;
            if self.staged.is_empty() {
                return Ok(0);
            }
        }
        let n = out.len().min(self.staged.len() - self.pos);
        out[..n].copy_from_slice(&self.staged[self.pos..self.pos + n]);
        self.pos += n;
        Ok(n)
    }
}

/// Read name from a FASTQ header: the text after `@` up to the first
/// whitespace, minus a trailing `/<digit>` mate suffix (`read1/1`,
/// `read1/2`). bwa-mem strips that suffix (`trim_readno`) on every read so
/// both mates share one QNAME; QNAME-keyed consumers (`samtools fixmate`,
/// `markdup`, Picard) depend on it.
fn extract_fastq_id(header: &[u8]) -> String {
    let header = if let Some(stripped) = header.strip_prefix(b"@") {
        stripped
    } else {
        header
    };
    let end = header
        .iter()
        .position(|b| b.is_ascii_whitespace())
        .unwrap_or(header.len());
    let name = &header[..end];
    let name = match name {
        [.., b'/', d] if d.is_ascii_digit() && name.len() > 2 => &name[..name.len() - 2],
        _ => name,
    };
    String::from_utf8_lossy(name).to_string()
}

/// The FASTQ comment: header text after the first run of whitespace, with
/// tabs preserved (bwa-mem `-C` appends it verbatim, so `BC:Z:x\tRX:Z:y`
/// lands as two SAM tags). `None` when the header has no comment.
fn extract_fastq_comment(header: &[u8]) -> Option<String> {
    let header = header.strip_prefix(b"@").unwrap_or(header);
    let ws = header.iter().position(|b| b.is_ascii_whitespace())?;
    let rest = &header[ws..];
    let start = rest.iter().position(|b| !b.is_ascii_whitespace())?;
    let text = &rest[start..];
    let end = text
        .iter()
        .rposition(|b| !b.is_ascii_whitespace())
        .map(|i| i + 1)
        .unwrap_or(0);
    if end == 0 {
        return None;
    }
    Some(String::from_utf8_lossy(&text[..end]).into_owned())
}

/// Compare R1/R2 read IDs allowing the `/1` / `/2` suffix used by older Illumina pipelines.
fn assert_paired_ids(r1: &str, r2: &str) -> Result<()> {
    let strip = |s: &str| -> String {
        if let Some(stripped) = s.strip_suffix("/1").or_else(|| s.strip_suffix("/2")) {
            stripped.to_string()
        } else {
            s.to_string()
        }
    };
    let c1 = strip(r1);
    let c2 = strip(r2);
    if c1 != c2 {
        return Err(anyhow::anyhow!(
            "paired read IDs disagree: R1={r1:?} R2={r2:?} (canonical: {c1:?} vs {c2:?})"
        ));
    }
    Ok(())
}

fn ingest_read(
    id: String,
    mut seq: Vec<u8>,
    qual: Option<Vec<u8>>,
    comment: Option<String>,
) -> ReadRecord {
    seq.make_ascii_uppercase();
    let mut has_ambiguity = false;
    for base in &mut seq {
        match *base {
            b'A' | b'C' | b'G' | b'T' | b'N' => {}
            b'R' | b'Y' | b'S' | b'W' | b'K' | b'M' | b'B' | b'D' | b'H' | b'V' => {
                has_ambiguity = true;
            }
            _ => *base = b'N',
        }
    }
    let original_seq = has_ambiguity.then(|| {
        let original = seq.clone();
        normalize_bases(&mut seq);
        original
    });
    let mut read = ReadRecord::new_unpaired(id, seq, qual);
    read.original_seq = original_seq;
    read.comment = comment;
    read
}

fn normalize_bases(seq: &mut [u8]) {
    for b in seq.iter_mut() {
        *b = match *b {
            b'a' | b'A' => b'A',
            b'c' | b'C' => b'C',
            b'g' | b'G' => b'G',
            b't' | b'T' => b'T',
            _ => b'N',
        };
    }
}

/// SAM header configuration.
#[derive(Clone, Debug, Default)]
pub struct HeaderConfig {
    pub read_group: Option<String>,
    pub pg_lines: Vec<String>,
    pub co_lines: Vec<String>,
    /// Verbatim header lines inserted after `@SQ`/`@RG` (bwa-mem `-H`).
    pub extra_lines: Vec<String>,
}

/// Top-level output format selector.
#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
pub enum EmitFormat {
    #[default]
    Sam,
    Paf,
}

/// Output tag configuration.
#[derive(Clone, Copy, Debug)]
pub struct OutputConfig {
    pub format: EmitFormat,
    pub write_nm: bool,
    pub write_md: bool,
    pub write_as: bool,
    pub write_xs: bool,
    pub write_rg: bool,
    pub write_xa: bool,
    pub write_sa: bool,
    /// `MC:Z` / `MQ:i` / `ms:i` on paired records — what `samtools fixmate -m`
    /// would add, so `samtools markdup` runs directly on the aligner output.
    pub write_mate_tags: bool,
    /// bwa-mem `-M`: flag supplementary segments as secondary (0x100) for
    /// Picard-era tools that reject 0x800.
    pub split_as_secondary: bool,
    /// bwa-mem `-Y`: keep supplementary segments soft-clipped. Off (the bwa
    /// default) hard-clips them, dropping the unaligned bases from SEQ/QUAL.
    pub soft_clip_supplementary: bool,
    /// bwa-mem `-h INT[,INT]`: emit `XA` only when the read's candidate
    /// count is within the caps; more than that is reported through MAPQ
    /// alone. Candidates are counted after the bwa-mem 0.80 score-drop
    /// filter (see the internal `xa_candidates` helper). `xa_max` is the non-ALT cap,
    /// `xa_max_alt` the ALT cap.
    pub xa_max: u32,
    /// bwa-mem `-h` second cap, applied when a filtered candidate sits on an
    /// ALT contig (it always applies — see the suppression rule).
    pub xa_max_alt: u32,
    /// bwa-mem `-C`: append the FASTQ comment verbatim to every record.
    pub append_comment: bool,
    /// Report every scored placement with per-read NH/HI in stage 6.
    pub complete_hits: bool,
}

impl OutputConfig {
    pub(crate) fn read_group_id(self, read_group: Option<&str>) -> Option<&str> {
        read_group.filter(|_| self.write_rg).map(extract_rg_id)
    }

    pub fn full() -> Self {
        Self {
            format: EmitFormat::Sam,
            write_nm: true,
            write_md: true,
            write_as: true,
            write_xs: true,
            write_rg: true,
            write_xa: true,
            write_sa: true,
            write_mate_tags: true,
            split_as_secondary: false,
            soft_clip_supplementary: false,
            xa_max: 5,
            xa_max_alt: 200,
            append_comment: false,
            complete_hits: false,
        }
    }

    pub fn fast() -> Self {
        Self {
            format: EmitFormat::Sam,
            write_nm: true,
            write_md: false,
            write_as: true,
            write_xs: false,
            write_rg: true,
            write_xa: false,
            write_sa: false,
            write_mate_tags: true,
            split_as_secondary: false,
            soft_clip_supplementary: false,
            xa_max: 5,
            xa_max_alt: 200,
            append_comment: false,
            complete_hits: false,
        }
    }

    /// Preset for minimap2-style PAF output: 12 mandatory columns plus `tp/NM/AS/dv` tags.
    pub fn paf() -> Self {
        Self {
            format: EmitFormat::Paf,
            write_nm: true,
            write_md: false,
            write_as: true,
            write_xs: false,
            write_rg: false,
            write_xa: false,
            write_sa: false,
            write_mate_tags: false,
            split_as_secondary: false,
            soft_clip_supplementary: true,
            xa_max: 0,
            xa_max_alt: 0,
            append_comment: false,
            complete_hits: false,
        }
    }
}

/// bwa-mem v0.7.17 XA drop filter (`XA_drop_ratio = 0.80` in `mem_opt_init`,
/// applied by `mem_gen_alt`): a non-primary, non-supplementary candidate
/// counts for the XA tag only when its score reaches 80% of the primary's
/// score, compared in floating point as bwa does. The primary is the
/// reported alignment in slot 0 — pair re-ranking, `-5` or the ALT policy
/// can put a lower-score candidate there; the threshold follows the
/// reported primary, not the global best score. Counting, the `has_alt`
/// flag, the `-h` caps and the emitted candidates all use this one
/// filtered set.
pub(crate) fn xa_candidates(alignments: &[Alignment]) -> impl Iterator<Item = &Alignment> {
    let threshold = alignments.first().map_or(0.0, |a| a.score as f64 * 0.80);
    alignments
        .iter()
        .skip(1)
        .filter(move |a| !a.is_supplementary && a.score as f64 >= threshold)
}

/// SAM-formatting state independent of the I/O sink.
#[derive(Clone)]
pub struct SamFormatter {
    contigs: std::sync::Arc<ContigCatalog>,
}

/// Contig names and lengths: everything the SAM/PAF formatter and the header
/// need from a reference. Built once from `&Reference` so the writer never
/// clones the bases (an in-process index owns ~3 GB of them for a human
/// genome).
#[derive(Clone, Debug)]
pub struct ContigCatalog {
    pub names: Vec<String>,
    pub lens: Vec<u64>,
}

impl ContigCatalog {
    pub fn from_reference(reference: &Reference) -> Self {
        // SAM `SN:` forbids whitespace; older sidecar indices may carry the
        // full FASTA description line.
        let names = reference
            .sequences
            .iter()
            .map(|s| match s.name.find(|c: char| c.is_ascii_whitespace()) {
                Some(pos) => s.name[..pos].to_string(),
                None => s.name.clone(),
            })
            .collect();
        let lens = reference
            .sequences
            .iter()
            .map(|s| s.len(None) as u64)
            .collect();
        Self { names, lens }
    }

    #[inline]
    pub fn len(&self) -> usize {
        self.names.len()
    }

    #[inline]
    pub fn is_empty(&self) -> bool {
        self.names.is_empty()
    }
}

impl SamFormatter {
    pub fn new(reference: std::sync::Arc<Reference>) -> Self {
        Self::from_catalog(std::sync::Arc::new(ContigCatalog::from_reference(
            &reference,
        )))
    }

    pub fn from_catalog(contigs: std::sync::Arc<ContigCatalog>) -> Self {
        Self { contigs }
    }

    pub fn contigs(&self) -> &ContigCatalog {
        &self.contigs
    }

    pub fn append_unmapped(&self, buf: &mut Vec<u8>, read: &ReadRecord) {
        self.append_unmapped_with_mate(buf, read, None);
    }

    /// Append an unmapped SAM record.
    pub fn append_unmapped_with_mate(
        &self,
        buf: &mut Vec<u8>,
        read: &ReadRecord,
        mate: Option<&MateInfo>,
    ) {
        self.append_unmapped_full(buf, read, mate, None, false)
            .expect("unmapped output without a comment is infallible");
    }

    /// Append an unmapped SAM record with optional trailing tags (mate tags
    /// for a read whose mate mapped) and the `-C` comment.
    pub fn append_unmapped_full(
        &self,
        buf: &mut Vec<u8>,
        read: &ReadRecord,
        mate: Option<&MateInfo>,
        extra_tags: Option<&[u8]>,
        append_comment: bool,
    ) -> Result<()> {
        let record_start = buf.len();
        let (flag, placement) = unmapped_fields(mate);

        buf.extend_from_slice(read.id.as_bytes());
        buf.push(b'\t');
        push_u32(buf, flag as u32);

        // An unmapped read whose mate is mapped takes the mate's RNAME/POS
        // (SAM spec 2.4 recommended practice, as bwa-mem does) so it sorts
        // next to its mate and is returned by region queries; RNEXT is then
        // `=`. Otherwise RNAME='*' POS=0. MAPQ=0, CIGAR='*', TLEN=0 always.
        match placement {
            Some((ref_id, pos)) => {
                let mate_rname = &self.contigs.names[ref_id as usize];
                buf.push(b'\t');
                buf.extend_from_slice(mate_rname.as_bytes());
                buf.push(b'\t');
                push_u32(buf, pos + 1);
                buf.extend_from_slice(b"\t0\t*\t=\t");
                push_u32(buf, pos + 1);
                buf.extend_from_slice(b"\t0\t");
            }
            _ => {
                buf.extend_from_slice(b"\t*\t0\t0\t*\t*\t0\t0\t");
            }
        }

        append_seq_or_star(buf, read.sequence_for_output());
        buf.push(b'\t');
        append_qual_or_star(buf, read.qual.as_deref());
        if let Some(extra) = extra_tags {
            buf.extend_from_slice(extra);
        }
        if append_comment {
            append_fastq_comment(buf, record_start, read)?;
        }
        buf.push(b'\n');
        Ok(())
    }

    pub fn append_alignment(
        &self,
        buf: &mut Vec<u8>,
        read: &ReadRecord,
        aln: &Alignment,
        read_group: Option<&str>,
        extra_tags: Option<&[u8]>,
        cfg: OutputConfig,
    ) -> Result<()> {
        checked_cigar(read, aln)?;
        let record_start = buf.len();
        let rname = &self.contigs.names[aln.ref_id as usize];
        let pos = aln.ref_start + 1; // SAM is 1-based
        let flag = sam_flag_with(aln, cfg.split_as_secondary);

        // bwa-mem hard-clips supplementary segments unless `-Y`: the clipped
        // bases become `H` and leave SEQ/QUAL, so a chimeric read's sequence is
        // stored once, on its primary record.
        let seq_len = read.seq.len();
        let (hard_clip, keep) = alignment_clip(aln, seq_len, cfg);

        buf.extend_from_slice(read.id.as_bytes());
        buf.push(b'\t');
        push_u32(buf, flag as u32);
        buf.push(b'\t');
        buf.extend_from_slice(rname.as_bytes());
        buf.push(b'\t');
        push_u32(buf, pos);
        buf.push(b'\t');
        push_u32(buf, aln.mapq as u32);
        buf.push(b'\t');
        append_record_cigar(buf, &aln.cigar, hard_clip);

        // RNEXT / PNEXT / TLEN — non-trivial only when paired.
        let (mate_position, tlen) = mapped_mate_fields(aln);
        if let Some((mate_ref_id, mate_pos)) = mate_position {
            buf.push(b'\t');
            if mate_ref_id == aln.ref_id {
                buf.push(b'=');
            } else {
                buf.extend_from_slice(self.contigs.names[mate_ref_id as usize].as_bytes());
            }
            buf.push(b'\t');
            push_u32(buf, mate_pos + 1);
            buf.push(b'\t');
            push_i32(buf, tlen);
            buf.push(b'\t');
        } else {
            buf.extend_from_slice(b"\t*\t0\t0\t");
        }

        // SEQ/QUAL in reference orientation, minus the hard-clipped ends.
        // `clip_lead` counts from the CIGAR's start, which is the start of
        // the *oriented* sequence, so the trim applies after orientation.
        let (keep_start, keep_end) = (keep.start, keep.end);
        if keep_start == keep_end {
            buf.push(b'*');
        } else if aln.is_rev {
            append_reverse_complement_range(buf, read.sequence_for_output(), keep_start, keep_end);
        } else {
            buf.extend_from_slice(&read.sequence_for_output()[keep_start..keep_end]);
        }
        buf.push(b'\t');
        match read.qual.as_deref() {
            Some(q) if q.len() != seq_len || keep_start == keep_end => buf.push(b'*'),
            Some(q) if aln.is_rev => {
                let n = q.len();
                buf.extend(q[n - keep_end..n - keep_start].iter().rev().copied())
            }
            Some(q) => buf.extend_from_slice(&q[keep_start..keep_end]),
            None => buf.push(b'*'),
        }

        alignment_tags(aln, read_group, cfg, |tag, value| {
            buf.push(b'\t');
            buf.extend_from_slice(&tag);
            match value {
                AlignmentTag::Unsigned(n) => {
                    buf.extend_from_slice(b":i:");
                    push_u32(buf, n);
                }
                AlignmentTag::Signed(n) => {
                    buf.extend_from_slice(b":i:");
                    push_i32(buf, n);
                }
                AlignmentTag::Text(text) => {
                    buf.extend_from_slice(b":Z:");
                    buf.extend_from_slice(text);
                }
                AlignmentTag::Char(c) => {
                    buf.extend_from_slice(b":A:");
                    buf.push(c);
                }
            }
        });
        if let Some(extra) = extra_tags {
            buf.extend_from_slice(extra);
        }
        if cfg.append_comment {
            append_fastq_comment(buf, record_start, read)?;
        }
        buf.push(b'\n');
        Ok(())
    }

    pub fn append_xa(&self, buf: &mut Vec<u8>, alignments: &[Alignment]) -> bool {
        self.append_xa_with_prefix(buf, alignments, u32::MAX, u32::MAX, false, b"\tXA:Z:")
    }

    /// `XA` for the secondary hits, or nothing when the candidate count
    /// exceeds the caps (bwa-mem `-h INT[,INT]`): a suppressed list stops
    /// naming a locus and only restates what MAPQ already says.
    pub fn append_xa_capped(
        &self,
        buf: &mut Vec<u8>,
        alignments: &[Alignment],
        xa_max: u32,
        xa_max_alt: u32,
        has_alt: bool,
    ) -> bool {
        self.append_xa_with_prefix(buf, alignments, xa_max, xa_max_alt, has_alt, b"\tXA:Z:")
    }

    pub(crate) fn append_xa_value(
        &self,
        buf: &mut Vec<u8>,
        alignments: &[Alignment],
        xa_max: u32,
        xa_max_alt: u32,
        has_alt: bool,
    ) -> bool {
        self.append_xa_with_prefix(buf, alignments, xa_max, xa_max_alt, has_alt, b"")
    }

    fn append_xa_with_prefix(
        &self,
        buf: &mut Vec<u8>,
        alignments: &[Alignment],
        xa_max: u32,
        xa_max_alt: u32,
        has_alt: bool,
        prefix: &[u8],
    ) -> bool {
        // bwa-mem `-h INT[,INT]` (mem_gen_alt): the 0.80 score-drop filter
        // (`xa_candidates`) is applied BEFORE counting, capping and emitting.
        let candidates: Vec<&Alignment> = xa_candidates(alignments).collect();
        if candidates.is_empty() {
            return false;
        }
        // A qualifying ALT candidate among the filtered candidates selects
        // the second cap, but the second cap applies universally; either cap
        // exceeded suppresses the ENTIRE tag — no truncation.
        let first_cap = xa_max as usize;
        let alt_cap = xa_max_alt as usize;
        let suppress = candidates.len() > alt_cap || (!has_alt && candidates.len() > first_cap);
        if suppress {
            return false;
        }
        buf.extend_from_slice(prefix);
        for aln in candidates {
            let rname = &self.contigs.names[aln.ref_id as usize];
            buf.extend_from_slice(rname.as_bytes());
            buf.push(b',');
            if aln.is_rev {
                buf.push(b'-');
            } else {
                buf.push(b'+');
            }
            push_u32(buf, aln.ref_start + 1);
            buf.push(b',');
            append_cigar(buf, &aln.cigar);
            buf.push(b',');
            push_u32(buf, aln.nm);
            buf.push(b';');
        }
        true
    }

    /// Append a PAF record (minimap2-compatible) for one alignment.
    pub fn append_paf(
        &self,
        buf: &mut Vec<u8>,
        read: &ReadRecord,
        aln: &Alignment,
        cfg: OutputConfig,
    ) {
        let tname = &self.contigs.names[aln.ref_id as usize];
        let tlen = self.contigs.lens[aln.ref_id as usize] as u32;
        let qlen = read.seq.len() as u32;
        let (qstart, qend) = if aln.is_rev {
            (
                qlen.saturating_sub(aln.read_end),
                qlen.saturating_sub(aln.read_start),
            )
        } else {
            (aln.read_start, aln.read_end)
        };

        let mut block_len: u32 = 0;
        for op in &aln.cigar {
            match op.op {
                CigarKind::Match | CigarKind::Ins | CigarKind::Del => block_len += op.len,
                CigarKind::SoftClip | CigarKind::Skipped => {}
            }
        }
        let matches = block_len.saturating_sub(aln.nm);

        buf.extend_from_slice(read.id.as_bytes());
        buf.push(b'\t');
        push_u32(buf, qlen);
        buf.push(b'\t');
        push_u32(buf, qstart);
        buf.push(b'\t');
        push_u32(buf, qend);
        buf.push(b'\t');
        buf.push(if aln.is_rev { b'-' } else { b'+' });
        buf.push(b'\t');
        buf.extend_from_slice(tname.as_bytes());
        buf.push(b'\t');
        push_u32(buf, tlen);
        buf.push(b'\t');
        push_u32(buf, aln.ref_start);
        buf.push(b'\t');
        push_u32(buf, aln.ref_end);
        buf.push(b'\t');
        push_u32(buf, matches);
        buf.push(b'\t');
        push_u32(buf, block_len);
        buf.push(b'\t');
        push_u32(buf, aln.mapq as u32);

        // A split segment can be primary in PAF. Minimap2 reserves I/i for
        // explicitly detected inversions, which Alignment does not classify.
        let tp_char = if aln.is_secondary { b'S' } else { b'P' };
        buf.extend_from_slice(b"\ttp:A:");
        buf.push(tp_char);

        if cfg.write_nm {
            buf.extend_from_slice(b"\tNM:i:");
            push_u32(buf, aln.nm);
        }
        if cfg.write_as {
            buf.extend_from_slice(b"\tAS:i:");
            push_i32(buf, aln.as_score);
        }
        if block_len > 0 {
            let dv = aln.nm as f64 / block_len as f64;
            buf.extend_from_slice(b"\tdv:f:");
            push_f64_4(buf, dv);
        }
        if let Some(strand) = aln.xs_strand {
            buf.extend_from_slice(b"\tts:A:");
            buf.push(match strand {
                crate::types::Strand::Forward => b'+',
                crate::types::Strand::Reverse => b'-',
            });
        }
        buf.push(b'\n');
    }

    /// `SA:Z:` for the record at `self_idx` of a chimeric read: every other
    /// segment of the chimera (the primary first, then the supplementaries),
    /// so the primary is recoverable from any supplementary line (SAM spec
    /// 1.5; SV callers read `SA` on the 0x800 records). Secondaries are not
    /// segments of the chimera and are skipped.
    pub fn append_sa(&self, buf: &mut Vec<u8>, alignments: &[Alignment], self_idx: usize) -> bool {
        let start = buf.len();
        buf.extend_from_slice(b"\tSA:Z:");
        if self.append_sa_value(buf, alignments, self_idx) {
            true
        } else {
            buf.truncate(start);
            false
        }
    }

    pub(crate) fn append_sa_value(
        &self,
        buf: &mut Vec<u8>,
        alignments: &[Alignment],
        self_idx: usize,
    ) -> bool {
        let start = buf.len();
        for (_, aln) in alignments
            .iter()
            .enumerate()
            .filter(|(idx, a)| *idx != self_idx && (*idx == 0 || a.is_supplementary))
        {
            let rname = &self.contigs.names[aln.ref_id as usize];
            buf.extend_from_slice(rname.as_bytes());
            buf.push(b',');
            push_u32(buf, aln.ref_start + 1);
            buf.push(b',');
            buf.push(if aln.is_rev { b'-' } else { b'+' });
            buf.push(b',');
            append_cigar(buf, &aln.cigar);
            buf.push(b',');
            push_u32(buf, aln.mapq as u32);
            buf.push(b',');
            push_u32(buf, aln.nm);
            buf.push(b';');
        }
        buf.len() > start
    }
}

pub fn unmapped_fields(mate: Option<&MateInfo>) -> (u16, Option<(u32, u32)>) {
    let mut flag = 0x4;
    let Some(mate) = mate else {
        return (flag, None);
    };
    if mate.is_paired {
        flag |= 0x1;
    }
    if mate.mate_is_unmapped {
        flag |= 0x8;
    } else if mate.mate_is_rev {
        flag |= 0x20;
    }
    if mate.is_first_in_pair {
        flag |= 0x40;
    }
    if mate.is_second_in_pair {
        flag |= 0x80;
    }
    let placement = mate
        .mate_ref_id
        .filter(|_| !mate.mate_is_unmapped)
        .map(|id| (id, mate.mate_pos));
    (flag, placement)
}

pub fn mapped_mate_fields(aln: &Alignment) -> (Option<(u32, u32)>, i32) {
    if !aln.mate.is_paired {
        return (None, 0);
    }
    match aln.mate.mate_ref_id {
        Some(id) if !aln.mate.mate_is_unmapped => (Some((id, aln.mate.mate_pos)), aln.mate.tlen),
        _ => (Some((aln.ref_id, aln.ref_start)), 0),
    }
}

fn alignment_clip(
    aln: &Alignment,
    seq_len: usize,
    cfg: OutputConfig,
) -> (bool, std::ops::Range<usize>) {
    let hard_clip = aln.is_supplementary && !cfg.soft_clip_supplementary;
    let (lead, trail) = if hard_clip {
        terminal_softclips(&aln.cigar)
    } else {
        (0, 0)
    };
    let end = seq_len.saturating_sub(trail as usize);
    (hard_clip, (lead as usize).min(end)..end)
}

enum AlignmentTag<'a> {
    Unsigned(u32),
    Signed(i32),
    Text(&'a [u8]),
    Char(u8),
}

fn alignment_tags(
    aln: &Alignment,
    read_group: Option<&str>,
    cfg: OutputConfig,
    mut tag: impl FnMut([u8; 2], AlignmentTag<'_>),
) {
    if cfg.write_nm {
        tag(*b"NM", AlignmentTag::Unsigned(aln.nm));
    }
    if cfg.write_md {
        tag(*b"MD", AlignmentTag::Text(aln.md.as_bytes()));
    }
    if cfg.write_as {
        tag(*b"AS", AlignmentTag::Signed(aln.as_score));
    }
    // Both splice annotations share the `XS` tag: the strand (`XS:A`, the
    // splice-mode contract) and the suboptimal score (`XS:i`). Spliced records
    // keep only one `XS` — the strand takes precedence, or the score would
    // appear twice in SAM and the binary tag map would reject the duplicate.
    if let Some(strand) = aln.xs_strand {
        tag(
            *b"XS",
            AlignmentTag::Char(match strand {
                crate::types::Strand::Forward => b'+',
                crate::types::Strand::Reverse => b'-',
            }),
        );
    } else if cfg.write_xs
        && let Some(xs) = aln.xs_score
    {
        tag(*b"XS", AlignmentTag::Signed(xs));
    }
    if let Some(id) = cfg.read_group_id(read_group) {
        tag(*b"RG", AlignmentTag::Text(id.as_bytes()));
    }
}

/// SEQ column: the bases, or `*` for a zero-length read (adapter trimmers
/// emit those; two empty columns are not valid SAM).
#[inline]
fn append_seq_or_star(buf: &mut Vec<u8>, seq: &[u8]) {
    if seq.is_empty() {
        buf.push(b'*');
    } else {
        buf.extend_from_slice(seq);
    }
}

/// QUAL column: the qualities, or `*` when absent or empty.
#[inline]
fn append_qual_or_star(buf: &mut Vec<u8>, qual: Option<&[u8]>) {
    match qual {
        Some(q) if !q.is_empty() => buf.extend_from_slice(q),
        _ => buf.push(b'*'),
    }
}

/// Validate comment tags against the same parser used for binary records.
fn append_fastq_comment(buf: &mut Vec<u8>, record_start: usize, read: &ReadRecord) -> Result<()> {
    let Some(comment) = read.comment.as_deref() else {
        return Ok(());
    };
    let result = (|| -> Result<()> {
        let parsed = binary::parse_comment(comment)?;
        for field in buf[record_start..].split(|&b| b == b'\t').skip(11) {
            let Some(tag) = field.get(..2) else { continue };
            let tag = [tag[0], tag[1]];
            anyhow::ensure!(
                parsed
                    .get(&noodles_sam::alignment::record::data::field::Tag::from(tag))
                    .is_none(),
                "duplicate FASTQ comment tag: {}",
                String::from_utf8_lossy(&tag),
            );
        }
        Ok(())
    })();
    if let Err(error) = result {
        buf.truncate(record_start);
        return Err(error).with_context(|| format!("read {}", read.id));
    }
    buf.push(b'\t');
    buf.extend_from_slice(comment.as_bytes());
    Ok(())
}

/// Lengths of the leading and trailing soft clips of a CIGAR.
pub fn terminal_softclips(ops: &[CigarOp]) -> (u32, u32) {
    let lead = match ops.first() {
        Some(op) if op.op == CigarKind::SoftClip => op.len,
        _ => 0,
    };
    let trail = match ops.last() {
        Some(op) if op.op == CigarKind::SoftClip && ops.len() > 1 => op.len,
        _ => 0,
    };
    (lead, trail)
}

/// Reverse complement of `seq`, keeping only oriented positions
/// `[keep_start, keep_end)` of the reverse-complemented string.
fn append_reverse_complement_range(
    buf: &mut Vec<u8>,
    seq: &[u8],
    keep_start: usize,
    keep_end: usize,
) {
    let n = seq.len();
    // Oriented index i ↔ original index n-1-i.
    append_reverse_complement(buf, &seq[n - keep_end..n - keep_start]);
}

pub fn append_reverse_complement(buf: &mut Vec<u8>, seq: &[u8]) {
    buf.extend(seq.iter().rev().map(|&b| match b {
        b'A' => b'T',
        b'a' => b't',
        b'C' => b'G',
        b'c' => b'g',
        b'G' => b'C',
        b'g' => b'c',
        b'T' | b'U' => b'A',
        b't' | b'u' => b'a',
        b'R' => b'Y',
        b'Y' => b'R',
        b'S' => b'S',
        b'W' => b'W',
        b'K' => b'M',
        b'M' => b'K',
        b'B' => b'V',
        b'D' => b'H',
        b'H' => b'D',
        b'V' => b'B',
        _ => b'N',
    }));
}

/// SAM M5 uses uppercase printable ASCII. Loaded index bases are already
/// normalized, but in-memory callers can supply their own reference slices.
fn reference_m5(bases: &[u8]) -> String {
    use md5::{Digest, Md5};
    use std::fmt::Write as _;

    let mut digest = Md5::new();
    let mut normalized = [0u8; 8192];
    for chunk in bases.chunks(normalized.len()) {
        let mut length = 0;
        for base in chunk.iter().filter(|base| base.is_ascii_graphic()) {
            normalized[length] = base.to_ascii_uppercase();
            length += 1;
        }
        digest.update(&normalized[..length]);
    }
    let mut result = String::with_capacity(32);
    for byte in digest.finalize() {
        write!(result, "{byte:02x}").expect("format M5 into string");
    }
    result
}

/// SAM writer with minimal header support.
pub struct SamWriter {
    writer: BufWriter<Box<dyn Write + Send>>,
    formatter: SamFormatter,
}

impl SamWriter {
    pub fn new<P: AsRef<Path>>(path: Option<P>, reference: &Reference) -> Result<Self> {
        let writer: Box<dyn Write + Send> = match path {
            Some(p) => Box::new(File::create(p).context("create SAM output")?),
            None => Box::new(io::stdout()),
        };
        Ok(Self::from_writer(writer, reference))
    }

    /// Build a writer over an arbitrary sink (e.g. an in-memory [`VecSink`]),
    /// for in-process pipelines that consume SAM without touching disk. Only
    /// the contig names and lengths are kept.
    pub fn from_writer(writer: Box<dyn Write + Send>, reference: &Reference) -> Self {
        Self {
            writer: BufWriter::with_capacity(1 << 20, writer),
            formatter: SamFormatter::from_catalog(std::sync::Arc::new(
                ContigCatalog::from_reference(reference),
            )),
        }
    }

    /// Borrow the formatting half.
    pub fn formatter(&self) -> &SamFormatter {
        &self.formatter
    }

    /// Cloned formatter handle (cheap — `Arc` bump).
    pub fn formatter_handle(&self) -> SamFormatter {
        self.formatter.clone()
    }

    pub fn write_header(&mut self) -> Result<()> {
        self.write_header_with_rg(None)
    }

    pub fn write_header_with_rg(&mut self, read_group: Option<&str>) -> Result<()> {
        self.write_header_with_ctx(&HeaderConfig {
            read_group: read_group.map(|s| s.to_string()),
            ..HeaderConfig::default()
        })
    }

    /// Write the full SAM header from a `HeaderConfig`.
    pub fn write_header_with_ctx(&mut self, cfg: &HeaderConfig) -> Result<()> {
        self.write_header_inner(cfg, |_| None)
    }

    /// Write reference checksums from the bases actually used for alignment.
    pub(crate) fn write_reference_header<'a>(
        &mut self,
        cfg: Option<&HeaderConfig>,
        read_group: Option<&str>,
        bases: impl Fn(usize) -> &'a [u8],
    ) -> Result<()> {
        let fallback;
        let cfg = match cfg {
            Some(cfg) => cfg,
            None => {
                fallback = HeaderConfig {
                    read_group: read_group.map(str::to_owned),
                    ..HeaderConfig::default()
                };
                &fallback
            }
        };
        self.write_header_inner(cfg, |id| Some(reference_m5(bases(id))))
    }

    fn write_header_inner(
        &mut self,
        cfg: &HeaderConfig,
        checksum: impl Fn(usize) -> Option<String>,
    ) -> Result<()> {
        writeln!(self.writer, "@HD\tVN:1.6\tSO:unsorted")?;
        let contigs = self.formatter.contigs();
        for (id, (name, len)) in contigs.names.iter().zip(&contigs.lens).enumerate() {
            write!(self.writer, "@SQ\tSN:{name}\tLN:{len}")?;
            if let Some(m5) = checksum(id) {
                write!(self.writer, "\tM5:{m5}")?;
            }
            writeln!(self.writer)?;
        }
        if let Some(rg) = cfg.read_group.as_deref() {
            if rg.starts_with("@RG") {
                writeln!(self.writer, "{rg}")?;
            } else {
                writeln!(self.writer, "@RG\t{rg}")?;
            }
        }
        for line in &cfg.extra_lines {
            writeln!(self.writer, "{line}")?;
        }
        for pg in &cfg.pg_lines {
            if pg.starts_with("@PG") {
                writeln!(self.writer, "{pg}")?;
            } else {
                writeln!(self.writer, "@PG\t{pg}")?;
            }
        }
        for co in &cfg.co_lines {
            if co.starts_with("@CO") {
                writeln!(self.writer, "{co}")?;
            } else {
                writeln!(self.writer, "@CO\t{co}")?;
            }
        }
        Ok(())
    }

    pub fn write_batch(&mut self, buf: &[u8]) -> Result<()> {
        self.writer.write_all(buf).context("write SAM batch")?;
        Ok(())
    }

    /// Write ordered chunks without assembling a second copy of the batch.
    pub(crate) fn write_chunks(&mut self, chunks: &[Vec<u8>]) -> Result<()> {
        for chunk in chunks {
            self.write_batch(chunk)?;
        }
        Ok(())
    }

    pub fn append_unmapped(&self, buf: &mut Vec<u8>, read: &ReadRecord) {
        self.formatter.append_unmapped(buf, read);
    }
    pub fn append_alignment(
        &self,
        buf: &mut Vec<u8>,
        read: &ReadRecord,
        aln: &Alignment,
        read_group: Option<&str>,
        extra_tags: Option<&[u8]>,
        cfg: OutputConfig,
    ) -> Result<()> {
        self.formatter
            .append_alignment(buf, read, aln, read_group, extra_tags, cfg)
    }
    pub fn append_xa(&self, buf: &mut Vec<u8>, alignments: &[Alignment]) -> bool {
        self.formatter.append_xa(buf, alignments)
    }
    pub fn append_sa(&self, buf: &mut Vec<u8>, alignments: &[Alignment], self_idx: usize) -> bool {
        self.formatter.append_sa(buf, alignments, self_idx)
    }

    pub fn flush(&mut self) -> Result<()> {
        self.writer.flush().context("flush SAM output")?;
        Ok(())
    }
}

/// In-memory `Write` sink backed by a shared `Vec<u8>`. Lets a [`SamWriter`]
/// emit SAM bytes into RAM (for in-process pipelines) instead of a file. The
/// caller keeps a clone of the `Arc` to read the bytes back after the writer
/// is flushed and dropped.
#[derive(Clone)]
pub struct VecSink(pub std::sync::Arc<std::sync::Mutex<Vec<u8>>>);

impl Write for VecSink {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        self.0.lock().expect("VecSink mutex").extend_from_slice(buf);
        Ok(buf.len())
    }
    fn flush(&mut self) -> io::Result<()> {
        Ok(())
    }
}

fn append_cigar(buf: &mut Vec<u8>, ops: &[CigarOp]) {
    if ops.is_empty() {
        buf.push(b'*');
        return;
    }
    append_cigar_ops(buf, ops);
}

pub(crate) fn append_cigar_ops(buf: &mut Vec<u8>, ops: &[CigarOp]) {
    for op in ops {
        push_u32(buf, op.len);
        buf.push(match op.op {
            CigarKind::Match => b'M',
            CigarKind::Ins => b'I',
            CigarKind::Del => b'D',
            CigarKind::SoftClip => b'S',
            CigarKind::Skipped => b'N',
        });
    }
}

/// Bytes of the read consumed by a CIGAR: M, I, S, =, X consume query.
#[inline]
pub fn cigar_query_consumed(ops: &[CigarOp]) -> u64 {
    let mut n = 0u64;
    for op in ops {
        match op.op {
            CigarKind::Match | CigarKind::Ins | CigarKind::SoftClip => {
                n += u64::from(op.len);
            }
            CigarKind::Del | CigarKind::Skipped => {}
        }
    }
    n
}

/// Emit a CIGAR that matches `seq_len` query bytes exactly.
///
/// CIGAR construction belongs to the aligner. The formatter must not hide an
/// upstream accounting bug by appending an invented soft clip. With
/// `hard_clip` the terminal soft clips are written as `H` (bwa-mem's
/// supplementary convention); the consumed-length check still runs against
/// the soft-clipped form, since that is what the aligner produced.
fn append_record_cigar(buf: &mut Vec<u8>, ops: &[CigarOp], hard_clip: bool) {
    if !hard_clip || ops.is_empty() {
        append_cigar(buf, ops);
        return;
    }
    for (i, op) in ops.iter().enumerate() {
        push_u32(buf, op.len);
        buf.push(match op.op {
            CigarKind::SoftClip if terminal_cigar_op(i, ops.len()) => b'H',
            CigarKind::Match => b'M',
            CigarKind::Ins => b'I',
            CigarKind::Del => b'D',
            CigarKind::SoftClip => b'S',
            CigarKind::Skipped => b'N',
        });
    }
}

fn checked_cigar(read: &ReadRecord, aln: &Alignment) -> Result<()> {
    let consumed = cigar_query_consumed(&aln.cigar);
    let expected = read.seq.len();
    if aln.cigar.is_empty() || consumed != expected as u64 {
        let mut cigar = Vec::new();
        append_cigar(&mut cigar, &aln.cigar);
        anyhow::bail!(
            "read {}: invalid mapped CIGAR {} consumes {consumed} query bases, expected {expected}",
            read.id,
            String::from_utf8_lossy(&cigar)
        );
    }
    Ok(())
}

fn terminal_cigar_op(i: usize, len: usize) -> bool {
    i == 0 || i + 1 == len
}

/// Build a SAM bitwise FLAG from an Alignment. With bwa-mem `-M`
/// (`split_as_secondary`) a supplementary segment is flagged 0x100
/// (secondary) instead of 0x800, for tools that predate supplementary records.
pub fn sam_flag_with(aln: &Alignment, split_as_secondary: bool) -> u16 {
    let mut flag = 0u16;
    if aln.mate.is_paired {
        flag |= 0x1;
        if aln.mate.is_proper_pair {
            flag |= 0x2;
        }
        if aln.mate.mate_is_unmapped {
            flag |= 0x8;
        }
        if aln.mate.mate_is_rev {
            flag |= 0x20;
        }
        if aln.mate.is_first_in_pair {
            flag |= 0x40;
        }
        if aln.mate.is_second_in_pair {
            flag |= 0x80;
        }
    }
    if aln.is_rev {
        flag |= 0x10;
    }
    if aln.is_secondary {
        flag |= 0x100;
    }
    if aln.is_supplementary {
        flag |= if split_as_secondary { 0x100 } else { 0x800 };
    }
    flag
}

fn extract_rg_id(rg: &str) -> &str {
    let mut text = rg;
    if let Some(stripped) = text.strip_prefix("@RG\t") {
        text = stripped;
    }
    for field in text.split('\t') {
        if let Some(id) = field.strip_prefix("ID:") {
            return id;
        }
    }
    text
}

fn push_u32(buf: &mut Vec<u8>, v: u32) {
    crate::alignment::push_u32_decimal(buf, v);
}

/// Also correct for `i32::MIN`, which the former `(-v) as u32` overflowed on.
fn push_i32(buf: &mut Vec<u8>, v: i32) {
    buf.extend_from_slice(v.format_into(&mut core::fmt::NumBuffer::new()).as_bytes());
}

/// Append a non-negative f64 with 4 fractional digits — matches `printf("%.4f", x)`.
fn push_f64_4(buf: &mut Vec<u8>, v: f64) {
    let v = if v < 0.0 { 0.0 } else { v };
    // Multiply by 10_000 and round to nearest integer, then split.
    let scaled = (v * 10_000.0 + 0.5) as u64;
    let int_part = (scaled / 10_000) as u32;
    let frac_part = (scaled % 10_000) as u32;
    push_u32(buf, int_part);
    buf.push(b'.');
    // Pad fractional part to 4 digits.
    let mut tmp = [0u8; 4];
    let mut f = frac_part;
    for slot in tmp.iter_mut().rev() {
        *slot = b'0' + (f % 10) as u8;
        f /= 10;
    }
    buf.extend_from_slice(&tmp);
}

#[allow(dead_code)]
fn is_softclip(op: &CigarOp) -> bool {
    matches!(op.op, CigarKind::SoftClip)
}

#[cfg(test)]
mod format_tests {
    use super::*;
    use crate::types::{AlignmentKind, RefBases, RefSeq};

    #[test]
    fn integers_are_written_in_decimal_across_the_full_range() {
        let mut buf = Vec::new();
        for v in [0, 7, -7, 1_000_000, i32::MAX, i32::MIN] {
            buf.clear();
            push_i32(&mut buf, v);
            assert_eq!(buf, v.to_string().into_bytes());
        }
        for v in [0, 9, 10, 4_294_967_295] {
            buf.clear();
            push_u32(&mut buf, v);
            assert_eq!(buf, v.to_string().into_bytes());
        }
    }

    fn reference() -> Reference {
        Reference {
            sequences: vec![RefSeq {
                name: "chr1".into(),
                bases: RefBases::Owned(vec![b'A'; 1000]),
            }],
        }
    }

    fn supp_alignment() -> Alignment {
        Alignment {
            kind: AlignmentKind::DpAligned,
            ref_id: 0,
            ref_start: 100,
            ref_end: 170,
            read_start: 80,
            read_end: 150,
            cigar: vec![
                CigarOp {
                    len: 80,
                    op: CigarKind::SoftClip,
                },
                CigarOp {
                    len: 70,
                    op: CigarKind::Match,
                },
            ],
            score: 70,
            mapq: 44,
            is_rev: false,
            is_secondary: false,
            is_supplementary: true,
            nm: 0,
            md: "70".into(),
            as_score: 70,
            xs_score: None,
            xs_strand: None,
            mate: MateInfo::default(),
        }
    }

    fn fields(line: &[u8]) -> Vec<String> {
        String::from_utf8_lossy(line)
            .trim_end()
            .split('\t')
            .map(str::to_string)
            .collect()
    }

    #[test]
    fn supplementary_is_hard_clipped_by_default_and_soft_clipped_with_y() {
        let fmt = SamFormatter::new(std::sync::Arc::new(reference()));
        let read = ReadRecord::new_unpaired(
            "q".into(),
            (0..150u8).map(|i| b"ACGT"[(i % 4) as usize]).collect(),
            Some(vec![b'I'; 150]),
        );
        let aln = supp_alignment();

        let mut buf = Vec::new();
        fmt.append_alignment(&mut buf, &read, &aln, None, None, OutputConfig::full())
            .unwrap();
        let f = fields(&buf);
        assert_eq!(f[1], "2048");
        assert_eq!(f[5], "80H70M");
        assert_eq!(f[9].len(), 70, "hard-clipped bases leave SEQ");
        assert_eq!(f[10].len(), 70);
        assert_eq!(f[9].as_bytes(), &read.seq[80..150]);

        let mut cfg = OutputConfig::full();
        cfg.soft_clip_supplementary = true;
        buf.clear();
        fmt.append_alignment(&mut buf, &read, &aln, None, None, cfg)
            .unwrap();
        let f = fields(&buf);
        assert_eq!(f[5], "80S70M");
        assert_eq!(f[9].len(), 150);

        let mut cfg = OutputConfig::full();
        cfg.split_as_secondary = true;
        buf.clear();
        fmt.append_alignment(&mut buf, &read, &aln, None, None, cfg)
            .unwrap();
        assert_eq!(
            fields(&buf)[1],
            "256",
            "-M reports the split segment as secondary"
        );
    }

    #[test]
    fn spliced_record_carries_one_xs_tag_strand_wins_over_score() {
        use noodles_sam::alignment::{record::data::field::Tag, record_buf::data::field::Value};

        let fmt = SamFormatter::new(std::sync::Arc::new(reference()));
        let read = ReadRecord::new_unpaired(
            "q".into(),
            (0..150u8).map(|i| b"ACGT"[(i % 4) as usize]).collect(),
            Some(vec![b'I'; 150]),
        );
        // A splice-mode primary can hold both the junction strand and a
        // suboptimal score set later by MAPQ; both want the `XS` tag.
        let mut aln = supp_alignment();
        aln.is_supplementary = false;
        aln.cigar = vec![
            CigarOp {
                len: 70,
                op: CigarKind::Match,
            },
            CigarOp {
                len: 60,
                op: CigarKind::Skipped,
            },
            CigarOp {
                len: 80,
                op: CigarKind::Match,
            },
        ];
        aln.xs_score = Some(35);
        aln.xs_strand = Some(crate::types::Strand::Forward);

        let mut buf = Vec::new();
        fmt.append_alignment(&mut buf, &read, &aln, None, None, OutputConfig::full())
            .unwrap();
        let f = fields(&buf);
        let xs: Vec<&str> = f
            .iter()
            .map(String::as_str)
            .filter(|s| s.starts_with("XS:"))
            .collect();
        assert_eq!(xs, ["XS:A:+"], "SAM must hold exactly one XS: the strand");

        // The tag bridge feeding BAM/CRAM must not see a duplicate `XS`.
        let record = super::binary::mapped(&read, &aln, None, OutputConfig::full())
            .expect("binary record builds without duplicate XS");
        let xs: Vec<&Value> = record
            .data()
            .iter()
            .filter(|(tag, _)| *tag == Tag::from(*b"XS"))
            .map(|(_, value)| value)
            .collect();
        assert_eq!(xs.len(), 1, "one XS tag in the binary record");
        assert!(
            matches!(xs[0], Value::Character(b'+')),
            "splice XS must stay the strand, got {:?}",
            xs[0]
        );

        // Without a strand the ordinary `XS:i` score path is unchanged.
        aln.xs_strand = None;
        buf.clear();
        fmt.append_alignment(&mut buf, &read, &aln, None, None, OutputConfig::full())
            .unwrap();
        let f = fields(&buf);
        let xs: Vec<&str> = f
            .iter()
            .map(String::as_str)
            .filter(|s| s.starts_with("XS:"))
            .collect();
        assert_eq!(xs, ["XS:i:35"], "non-splice XS:i is written as before");
    }

    #[test]
    fn hard_clip_trims_the_oriented_sequence_for_reverse_strand_records() {
        let fmt = SamFormatter::new(std::sync::Arc::new(reference()));
        let seq: Vec<u8> = (0..150u8).map(|i| b"ACGT"[(i % 4) as usize]).collect();
        let read = ReadRecord::new_unpaired("q".into(), seq.clone(), Some(vec![b'I'; 150]));
        let mut aln = supp_alignment();
        aln.is_rev = true;
        let mut buf = Vec::new();
        fmt.append_alignment(&mut buf, &read, &aln, None, None, OutputConfig::full())
            .unwrap();
        let f = fields(&buf);
        // Oriented (reverse-complemented) read, minus its first 80 bases.
        let mut rc = Vec::new();
        append_reverse_complement(&mut rc, &seq);
        assert_eq!(f[9].as_bytes(), &rc[80..150]);
    }

    #[test]
    fn comment_is_appended_verbatim_when_requested() {
        let fmt = SamFormatter::new(std::sync::Arc::new(reference()));
        let mut read = ReadRecord::new_unpaired("q".into(), vec![b'A'; 20], None);
        read.comment = Some("BC:Z:ACGT\tRX:Z:TTGA".into());
        let mut cfg = OutputConfig::full();
        cfg.append_comment = true;
        let mut buf = Vec::new();
        fmt.append_unmapped_full(&mut buf, &read, None, None, true)
            .unwrap();
        let f = fields(&buf);
        assert_eq!(&f[f.len() - 2..], ["BC:Z:ACGT", "RX:Z:TTGA"]);
        buf.clear();
        fmt.append_unmapped_full(&mut buf, &read, None, None, false)
            .unwrap();
        assert!(!String::from_utf8_lossy(&buf).contains("BC:Z"));
        let _ = cfg;
    }

    #[test]
    fn fastq_comment_extraction() {
        assert_eq!(
            extract_fastq_comment(b"@r1 BC:Z:AC\tRX:Z:T\n"),
            Some("BC:Z:AC\tRX:Z:T".into())
        );
        assert_eq!(extract_fastq_comment(b"@r1"), None);
        assert_eq!(extract_fastq_comment(b"@r1   "), None);
        assert_eq!(extract_fastq_id(b"@r1 BC:Z:AC"), "r1");
    }

    #[test]
    fn fastq_id_strips_mate_suffix() {
        assert_eq!(extract_fastq_id(b"@read1/1"), "read1");
        assert_eq!(extract_fastq_id(b"@read1/2 1:N:0:ACGT"), "read1");
        assert_eq!(extract_fastq_id(b"@frag/3\n"), "frag");
        // Not a mate suffix: no digit, or nothing before the slash.
        assert_eq!(extract_fastq_id(b"@a/b"), "a/b");
        assert_eq!(extract_fastq_id(b"@/1"), "/1");
        assert_eq!(extract_fastq_id(b"@x/12"), "x/12");
    }

    #[test]
    fn xa_cap_suppresses_long_lists() {
        let fmt = SamFormatter::new(std::sync::Arc::new(reference()));
        let mut primary = supp_alignment();
        primary.is_supplementary = false;
        let mut alns = vec![primary];
        for _ in 0..3 {
            let mut s = supp_alignment();
            s.is_supplementary = false;
            s.is_secondary = true;
            alns.push(s);
        }
        let mut buf = Vec::new();
        assert!(fmt.append_xa_capped(&mut buf, &alns, 5, 200, false));
        assert!(buf.starts_with(b"\tXA:Z:"));
        buf.clear();
        assert!(!fmt.append_xa_capped(&mut buf, &alns, 2, 200, false));
        assert!(buf.is_empty());
    }

    /// The BGZF magic is what selects the parallel inflate path, and `bgzip`
    /// writes BGZF under a plain `.gz` name, so the test uses bytes not names.
    #[test]
    fn compression_is_detected_from_magic_not_extension() {
        let dir = std::env::temp_dir().join("kira_detect_compression");
        std::fs::create_dir_all(&dir).unwrap();

        let plain = dir.join("a.fastq");
        std::fs::write(&plain, b"@r\nACGT\n+\n!!!!\n").unwrap();
        assert_eq!(detect_compression(&plain).unwrap(), InputCompression::Plain);

        // gzip magic, deflate, no FEXTRA.
        let gz = dir.join("b.fastq.gz");
        std::fs::write(
            &gz,
            [
                0x1f, 0x8b, 0x08, 0x00, 0, 0, 0, 0, 0, 0xff, 1, 2, 3, 4, 5, 6,
            ],
        )
        .unwrap();
        assert_eq!(detect_compression(&gz).unwrap(), InputCompression::Gzip);

        // BGZF: FEXTRA set (flag 0x04) with the `BC` subfield at bytes 12..14.
        let bgzf = dir.join("c.fastq.gz");
        std::fs::write(
            &bgzf,
            [
                0x1f, 0x8b, 0x08, 0x04, 0, 0, 0, 0, 0, 0xff, 0x06, 0x00, b'B', b'C', 0x02, 0x00,
            ],
        )
        .unwrap();
        assert_eq!(detect_compression(&bgzf).unwrap(), InputCompression::Bgzf);

        // A file too short to carry magic is plain, not an error.
        let tiny = dir.join("d.fastq");
        std::fs::write(&tiny, b"@").unwrap();
        assert_eq!(detect_compression(&tiny).unwrap(), InputCompression::Plain);
    }

    #[test]
    fn progress_basis_converts_tell_into_file_bytes() {
        // A BGZF virtual offset packs the block's compressed offset above the
        // low 16 bits; reading it raw saturates the bar instantly.
        let voff = kira_fastq::offset::VirtualOffset::new(4096, 300);
        assert_eq!(voff.compressed(), 4096);
        assert!(
            voff.get() > 1 << 20,
            "raw virtual offset dwarfs the file position"
        );

        // Decoded bytes are scaled back down by the assumed FASTQ ratio.
        assert_eq!(3_000u64 / FASTQ_GZIP_RATIO, 1_000);
    }

    #[test]
    fn crlf_to_lf_handles_pairs_split_across_reads() {
        struct Chunked<'a>(&'a [&'a [u8]], usize);
        impl io::Read for Chunked<'_> {
            fn read(&mut self, out: &mut [u8]) -> io::Result<usize> {
                if self.1 >= self.0.len() {
                    return Ok(0);
                }
                let c = self.0[self.1];
                self.1 += 1;
                out[..c.len()].copy_from_slice(c);
                Ok(c.len())
            }
        }
        let pieces: &[&[u8]] = &[b"@r\r", b"\nACGT\r\n+", b"\r\nIIII\r", b"\n", b"x\r"];
        let mut out = Vec::new();
        CrlfToLf::new(Chunked(pieces, 0))
            .read_to_end(&mut out)
            .unwrap();
        assert_eq!(
            out, b"@r\nACGT\n+\nIIII\nx\r",
            "a trailing lone CR is preserved"
        );
    }
}
