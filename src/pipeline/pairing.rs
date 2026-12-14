//! Paired-end post-processing for stage 4 alignments.

use rayon::prelude::*;

use crate::alignment::{AlignmentConfig, align_in_window};
use crate::index::Index;
use crate::io::IngestMode;
use crate::seq::reverse_complement;
use crate::types::{Alignment, MateInfo, PairRole, ReadRecord, Reference};

/// Paired-end configuration (mode + insert-size policy).
#[derive(Clone, Copy, Debug)]
pub struct PairedConfig {
    pub mode: IngestMode,
    pub insert_min: u32,
    pub insert_max: u32,
    pub insert_mean: u32,
    pub insert_sd: u32,
    pub estimator_locked: bool,
}

impl Default for PairedConfig {
    fn default() -> Self {
        Self {
            mode: IngestMode::Unpaired,
            insert_min: 0,
            insert_max: 1000,
            insert_mean: 200,
            insert_sd: 50,
            estimator_locked: false,
        }
    }
}

impl PairedConfig {
    /// `true` when the configuration enables paired processing.
    #[inline]
    pub fn is_paired(&self) -> bool {
        !matches!(self.mode, IngestMode::Unpaired)
    }

    /// Parse bwa-mem's `-I FLOAT[,FLOAT[,INT[,INT]]]` = `mean[,sd[,max[,min]]]`
    /// insert-size prior. Missing fields derive as bwa does: `sd = 0.1·mean`,
    /// `max = mean + 4·sd`, `min = mean - 4·sd` (floored at 0). Setting the
    /// prior explicitly also stops the run-time estimator from replacing it,
    /// which is what `-I` means in bwa-mem.
    pub fn apply_bwa_insert_spec(&mut self, spec: &str) -> Result<(), String> {
        let parts: Vec<&str> = spec.split(',').map(|s| s.trim()).collect();
        if parts.is_empty() || parts.len() > 4 {
            return Err(format!(
                "-I takes mean[,sd[,max[,min]]] (1 to 4 values), got {}",
                parts.len()
            ));
        }
        let parse = |s: &str| -> Result<f64, String> {
            s.parse::<f64>()
                .ok()
                .filter(|v| v.is_finite() && *v >= 0.0)
                .ok_or_else(|| format!("invalid insert-size component {s:?}"))
        };
        let mean = parse(parts[0])?;
        let sd = match parts.get(1) {
            Some(v) => parse(v)?,
            None => mean * 0.1,
        };
        let max = match parts.get(2) {
            Some(v) => parse(v)?,
            None => mean + 4.0 * sd,
        };
        let min = match parts.get(3) {
            Some(v) => parse(v)?,
            None => (mean - 4.0 * sd).max(0.0),
        };
        if min > max {
            return Err(format!("insert-size MIN ({min}) > MAX ({max})"));
        }
        self.insert_mean = mean.round() as u32;
        self.insert_sd = sd.round().max(1.0) as u32;
        self.insert_max = max.round() as u32;
        self.insert_min = min.round() as u32;
        self.estimator_locked = true;
        Ok(())
    }

    /// Parse the `--insert-window MIN,MAX[,MEAN,SD]` string into the four
    /// numeric fields. With only `MIN,MAX` the mean and sd are derived from
    /// the window (`mean = (min+max)/2`, `sd = (max-min)/8`) so the MAPQ
    /// discordance test and the rescue centre agree with the window instead
    /// of keeping the 200/50 defaults.
    pub fn apply_insert_spec(&mut self, spec: &str) -> Result<(), String> {
        let parts: Vec<&str> = spec.split(',').map(|s| s.trim()).collect();
        let parse = |s: &str| -> Result<u32, String> {
            s.parse::<u32>()
                .map_err(|_| format!("invalid insert-size component {s:?}"))
        };
        match parts.len() {
            2 => {
                self.insert_min = parse(parts[0])?;
                self.insert_max = parse(parts[1])?;
                if self.insert_min <= self.insert_max {
                    self.insert_mean = self.insert_min.midpoint(self.insert_max);
                    self.insert_sd = ((self.insert_max - self.insert_min) / 8).max(1);
                }
            }
            4 => {
                self.insert_min = parse(parts[0])?;
                self.insert_max = parse(parts[1])?;
                self.insert_mean = parse(parts[2])?;
                self.insert_sd = parse(parts[3])?;
            }
            n => {
                return Err(format!(
                    "insert-size spec must have 2 (MIN,MAX) or 4 (MIN,MAX,MEAN,SD) values, got {n}"
                ));
            }
        }
        if self.insert_min > self.insert_max {
            return Err(format!(
                "insert-size MIN ({}) > MAX ({})",
                self.insert_min, self.insert_max
            ));
        }
        Ok(())
    }
}

/// Decorate stage-4 alignments with paired-end metadata in place.
pub fn apply_pairing(
    reads: &[ReadRecord],
    alignments: &mut [Vec<Alignment>],
    unmapped_mate_info: &mut [Option<MateInfo>],
    cfg: &PairedConfig,
) {
    if !cfg.is_paired() {
        return;
    }
    debug_assert_eq!(reads.len(), alignments.len());
    debug_assert_eq!(reads.len(), unmapped_mate_info.len());
    let mut i = 0;
    while i + 1 < reads.len() {
        let r1 = &reads[i];
        let r2 = &reads[i + 1];
        if r1.pair_role == PairRole::Unpaired || r2.pair_role == PairRole::Unpaired {
            i += 1;
            continue;
        }
        debug_assert_eq!(r1.pair_role, PairRole::R1);
        debug_assert_eq!(r2.pair_role, PairRole::R2);

        let r1_primary: Option<MatePrimary> = primary_summary(&alignments[i]);
        let r2_primary: Option<MatePrimary> = primary_summary(&alignments[i + 1]);

        // Decide proper-pair + TLEN once per pair from the primaries.
        let (proper, tlen1, tlen2) = match (r1_primary, r2_primary) {
            (Some(p1), Some(p2)) => classify_pair(&p1, &p2, cfg),
            _ => (false, 0, 0),
        };

        decorate_side(
            &mut alignments[i],
            PairRole::R1,
            r2_primary.as_ref(),
            proper,
            tlen1,
        );
        decorate_side(
            &mut alignments[i + 1],
            PairRole::R2,
            r1_primary.as_ref(),
            proper,
            tlen2,
        );

        if alignments[i].is_empty() {
            unmapped_mate_info[i] = Some(build_unmapped_mate(
                PairRole::R1,
                r2_primary.as_ref(),
                proper,
            ));
        }
        if alignments[i + 1].is_empty() {
            unmapped_mate_info[i + 1] = Some(build_unmapped_mate(
                PairRole::R2,
                r1_primary.as_ref(),
                proper,
            ));
        }

        i += 2;
    }
}

/// Compact summary of a read's primary alignment used during pairing.
#[derive(Clone, Copy, Debug)]
struct MatePrimary {
    ref_id: u32,
    ref_start: u32,
    ref_end: u32,
    is_rev: bool,
}

/// Mate-rescue score thresholds on the scale of a 150-base read with
/// match reward 1. For shorter reads the thresholds scale with the number
/// of bases available, and with the configured reward per match.
#[derive(Clone, Copy, Debug)]
pub struct RescueConfig {
    pub min_anchor_score: i32,
    pub min_rescued_score: i32,
}

impl Default for RescueConfig {
    fn default() -> Self {
        Self {
            min_anchor_score: 100,
            min_rescued_score: 80,
        }
    }
}

fn rescue_score_floor(threshold: i32, read_len: usize, cfg: AlignmentConfig) -> i32 {
    const STANDARD_READ_LEN: i64 = 150;
    if threshold <= 0 {
        return threshold;
    }
    let match_reward = i64::from(cfg.match_score.max(1));
    let available = read_len.min(STANDARD_READ_LEN as usize) as i64;
    let scaled = i64::from(threshold)
        .saturating_mul(match_reward)
        .saturating_mul(available);
    (scaled.saturating_add(STANDARD_READ_LEN - 1) / STANDARD_READ_LEN).min(i64::from(i32::MAX))
        as i32
}

/// Reference window in which the mate of an anchor alignment is expected.
///
/// `insert_mean` / `insert_min` / `insert_max` describe the *outer fragment
/// length* (what `|TLEN|` measures and what `InsertEstimator` samples), so
/// for a forward anchor starting at `anchor_start` the mate occupies
/// `[anchor_start + F - mate_len, anchor_start + F]`, and for a reverse
/// anchor ending at `anchor_end` it occupies `[anchor_end - F, anchor_end -
/// F + mate_len]`. Once the estimator is locked the window is `F = mean ±
/// 3σ` widened by the mate length on the near side; during bootstrap it is
/// the full `[insert_min, insert_max]` prior, again widened so a mate that
/// overlaps the anchor is reachable. The window is clamped to the contig and
/// always at least `mate_len` wide when the contig allows it.
pub(crate) fn mate_search_window(
    anchor_start: i64,
    anchor_end: i64,
    anchor_is_rev: bool,
    mate_len: i64,
    cfg: &PairedConfig,
    ref_len: i64,
) -> Option<(u64, u64)> {
    let (lo, hi) = if cfg.estimator_locked && cfg.insert_sd > 0 {
        let mean = cfg.insert_mean as i64;
        let half = 3 * cfg.insert_sd as i64;
        if !anchor_is_rev {
            (
                anchor_start + mean - half - mate_len,
                anchor_start + mean + half,
            )
        } else {
            (
                anchor_end - mean - half,
                anchor_end - mean + half + mate_len,
            )
        }
    } else {
        let min = cfg.insert_min as i64;
        let max = cfg.insert_max.max(cfg.insert_min) as i64;
        if !anchor_is_rev {
            (anchor_start + min - mate_len, anchor_start + max)
        } else {
            (anchor_end - max, anchor_end - min + mate_len)
        }
    };
    let lo = lo.clamp(0, ref_len);
    let hi = hi.clamp(0, ref_len);
    if hi <= lo {
        return None;
    }
    Some((lo as u64, hi as u64))
}

/// Mate rescue: for paired reads where exactly one mate failed chaining but the other has a.
pub fn rescue_unmapped_mates(
    reads: &[ReadRecord],
    alignments: &mut [Vec<Alignment>],
    index: &Index,
    cfg: &PairedConfig,
    align_cfg: AlignmentConfig,
    rescue_cfg: RescueConfig,
) {
    let mmap_bytes: Option<&[u8]> = index.mmap.as_deref().map(|m| &m[..]);
    rescue_unmapped_mates_with_ref(
        reads,
        alignments,
        &index.reference,
        mmap_bytes,
        cfg,
        align_cfg,
        rescue_cfg,
    );
}

/// Same as [`rescue_unmapped_mates`] but driven by a `&Reference` (plus optional mmap backing).
pub fn rescue_unmapped_mates_with_ref(
    reads: &[ReadRecord],
    alignments: &mut [Vec<Alignment>],
    reference: &Reference,
    mmap: Option<&[u8]>,
    cfg: &PairedConfig,
    align_cfg: AlignmentConfig,
    rescue_cfg: RescueConfig,
) {
    if !cfg.is_paired() {
        return;
    }
    debug_assert_eq!(reads.len(), alignments.len());

    // Pairs are independent — parallelize over R1/R2 chunks (per-pair logic unchanged).
    alignments
        .par_chunks_mut(2)
        .zip(reads.par_chunks(2))
        .for_each(|(aln_pair, read_pair)| {
            if aln_pair.len() < 2 || read_pair.len() < 2 {
                return;
            }
            if read_pair[0].pair_role == PairRole::Unpaired
                || read_pair[1].pair_role == PairRole::Unpaired
            {
                return;
            }

            // anchor = mapped side, target = empty side
            let (anchor_local, target_local) =
                match (aln_pair[0].is_empty(), aln_pair[1].is_empty()) {
                    (true, false) => (1usize, 0usize),
                    (false, true) => (0usize, 1usize),
                    _ => return,
                };

            let anchor = &aln_pair[anchor_local][0];
            if anchor.score
                < rescue_score_floor(
                    rescue_cfg.min_anchor_score,
                    read_pair[anchor_local].seq.len(),
                    align_cfg,
                )
            {
                return;
            }
            let anchor = MatePrimaryScored::from_aln(anchor);
            let anchor_ref_id = anchor.ref_id;
            let anchor_ref_start = anchor.ref_start;
            let anchor_ref_end = anchor.ref_end;
            let anchor_is_rev = anchor.is_rev;

            let ref_seq = reference.sequences[anchor_ref_id as usize].bases(mmap);
            let ref_len = ref_seq.len() as i64;
            let Some((win_start_u64, win_end_u64)) = mate_search_window(
                anchor_ref_start as i64,
                anchor_ref_end as i64,
                anchor_is_rev,
                read_pair[target_local].seq.len() as i64,
                cfg,
                ref_len,
            ) else {
                return;
            };
            let win_start = win_start_u64 as u32;
            let ref_window = &ref_seq[win_start as usize..win_end_u64 as usize];

            // Expected mate strand: opposite to the anchor.
            let target_is_rev = !anchor_is_rev;
            let target_seq_owned;
            let target_seq: &[u8] = if target_is_rev {
                target_seq_owned = reverse_complement(&read_pair[target_local].seq);
                &target_seq_owned
            } else {
                &read_pair[target_local].seq
            };

            if let Some(mut aln) = align_in_window(
                target_seq,
                ref_window,
                win_start,
                anchor_ref_id,
                target_is_rev,
                align_cfg,
                rescue_score_floor(rescue_cfg.min_rescued_score, target_seq.len(), align_cfg),
            ) && pair_is_concordant(&anchor, &MatePrimaryScored::from_aln(&aln), cfg)
            {
                // Mark as rescue-placed so MAPQ assignment ceiling-caps it; the
                // old `aln.mapq = 30` here was a dead store (stage-5 recomputes MAPQ).
                aln.kind = crate::types::AlignmentKind::Rescued;
                aln_pair[target_local].push(aln);
            }
        });
}

fn primary_summary(alns: &[Alignment]) -> Option<MatePrimary> {
    alns.first().map(|a| MatePrimary {
        ref_id: a.ref_id,
        ref_start: a.ref_start,
        ref_end: a.ref_end,
        is_rev: a.is_rev,
    })
}

/// Classify a pair given both primaries.
fn classify_pair(r1: &MatePrimary, r2: &MatePrimary, cfg: &PairedConfig) -> (bool, i32, i32) {
    if r1.ref_id != r2.ref_id {
        return (false, 0, 0);
    }
    // Fragment span = [min(r1.start, r2.start), max(r1.end, r2.end))
    let frag_lo = r1.ref_start.min(r2.ref_start);
    let frag_hi = r1.ref_end.max(r2.ref_end);
    let frag_len = frag_hi.saturating_sub(frag_lo);

    let r1_is_leftmost = r1.ref_start <= r2.ref_start;
    let tlen1 = if r1_is_leftmost {
        frag_len as i32
    } else {
        -(frag_len as i32)
    };
    let tlen2 = -tlen1;

    let opposite_strand = r1.is_rev != r2.is_rev;
    let convergent = if r1_is_leftmost {
        // Leftmost should be forward, rightmost reverse (FR / "innie")
        !r1.is_rev && r2.is_rev
    } else {
        !r2.is_rev && r1.is_rev
    };
    let (win_lo, win_hi) = proper_pair_window(cfg);
    let in_window = frag_len >= win_lo && frag_len <= win_hi;
    let proper = opposite_strand && convergent && in_window;

    (proper, tlen1, tlen2)
}

/// Stamp pair fields onto every alignment for one side of the pair.
fn decorate_side(
    alns: &mut [Alignment],
    role: PairRole,
    mate_primary: Option<&MatePrimary>,
    proper_pair: bool,
    tlen: i32,
) {
    let (is_r1, is_r2) = match role {
        PairRole::R1 => (true, false),
        PairRole::R2 => (false, true),
        PairRole::Unpaired => (false, false),
    };

    let (mate_ref_id, mate_pos, mate_is_rev, mate_is_unmapped) = match mate_primary {
        Some(m) => (Some(m.ref_id), m.ref_start, m.is_rev, false),
        None => (None, 0, false, true),
    };

    for aln in alns.iter_mut() {
        aln.mate = MateInfo {
            is_paired: true,
            is_proper_pair: proper_pair && !mate_is_unmapped,
            mate_is_unmapped,
            mate_is_rev,
            is_first_in_pair: is_r1,
            is_second_in_pair: is_r2,
            mate_ref_id,
            mate_pos,
            tlen,
        };
    }
}

/// Re-rank pair candidates by joint score without changing the alignment scores.
pub fn pair_rerank(
    reads: &[ReadRecord],
    alignments: &mut [Vec<Alignment>],
    cfg: &PairedConfig,
    top_k: usize,
) {
    rerank_with_ties(reads, alignments, cfg, top_k, |_| {});
}

#[derive(Clone, Copy)]
pub(crate) struct PairTie {
    first_read: usize,
    left: MatePrimaryScored,
    right: MatePrimaryScored,
    left_tied: bool,
    right_tied: bool,
}

impl PairTie {
    pub(crate) fn cap_mapq(self, alignments: &mut [Vec<Alignment>]) {
        let [left, right] = &mut alignments[self.first_read..self.first_read + 2] else {
            unreachable!();
        };
        let (Some(a), Some(b)) = (left.first(), right.first()) else {
            return;
        };
        // A later rescue, score filter, or primary selection policy can change
        // the placements. The tie only applies to the selected pair.
        if !self.left.same_locus(&MatePrimaryScored::from_aln(a))
            || !self.right.same_locus(&MatePrimaryScored::from_aln(b))
        {
            return;
        }
        for (side, tied) in [(left, self.left_tied), (right, self.right_tied)] {
            if tied {
                for aln in side {
                    aln.mapq = 0;
                }
            }
        }
    }
}

pub(crate) fn rerank_with_ties(
    reads: &[ReadRecord],
    alignments: &mut [Vec<Alignment>],
    cfg: &PairedConfig,
    top_k: usize,
    mut on_tie: impl FnMut(PairTie),
) {
    let Some(params) = RerankConfig::new(cfg, top_k) else {
        return;
    };
    debug_assert_eq!(reads.len(), alignments.len());
    let mut i = 0;
    while i + 1 < reads.len() {
        if reads[i..i + 2]
            .iter()
            .all(|r| r.pair_role != PairRole::Unpaired)
        {
            if let Some(tie) = rerank_pair(i, &mut alignments[i..i + 2], params) {
                on_tie(tie);
            }
            i += 2;
        } else {
            i += 1;
        }
    }
}

pub(crate) fn rerank_batch(
    reads: &[ReadRecord],
    alignments: &mut [Vec<Alignment>],
    cfg: &PairedConfig,
    top_k: usize,
) -> Vec<PairTie> {
    let Some(params) = RerankConfig::new(cfg, top_k) else {
        return Vec::new();
    };
    debug_assert_eq!(reads.len(), alignments.len());
    if reads.as_chunks::<2>().0.iter().all(|pair| {
        pair[0].pair_role != PairRole::Unpaired && pair[1].pair_role != PairRole::Unpaired
    }) {
        return alignments
            .par_chunks_exact_mut(2)
            .enumerate()
            .with_min_len(128)
            .filter_map(|(i, pair)| rerank_pair(i * 2, pair, params))
            .collect();
    }

    let mut ties = Vec::new();
    rerank_with_ties(reads, alignments, cfg, top_k, |tie| ties.push(tie));
    ties
}

#[derive(Clone, Copy)]
struct RerankConfig {
    top_k: usize,
    insert_window: (u32, u32),
    concordance_bonus: i32,
}

impl RerankConfig {
    fn new(cfg: &PairedConfig, top_k: usize) -> Option<Self> {
        if !cfg.is_paired() || top_k == 0 || !pair_promote_enabled() {
            return None;
        }
        let concordance_bonus = pair_bonus_concordant_cfg();
        (concordance_bonus > 0).then(|| Self {
            top_k: pair_promote_topk().max(top_k),
            insert_window: concordance_window(cfg),
            concordance_bonus,
        })
    }
}

fn rerank_pair(
    first_read: usize,
    pair: &mut [Vec<Alignment>],
    params: RerankConfig,
) -> Option<PairTie> {
    let [left, right] = pair else {
        unreachable!();
    };
    let r1 = &left[..left.len().min(params.top_k)];
    let r2 = &right[..right.len().min(params.top_k)];
    if r1.is_empty() || r2.is_empty() || (r1.len() == 1 && r2.len() == 1) {
        return None;
    }

    let mut best = None::<(usize, usize, i64, bool)>;
    let mut left_tied = false;
    let mut right_tied = false;
    for (ii, a1) in r1.iter().enumerate() {
        let a1 = MatePrimaryScored::from_aln(a1);
        for (jj, a2) in r2.iter().enumerate() {
            let a2 = MatePrimaryScored::from_aln(a2);
            let concordant = pair_is_concordant_in_window(&a1, &a2, params.insert_window);
            let bonus = if concordant {
                params.concordance_bonus
            } else {
                0
            };
            let joint = i64::from(a1.score) + i64::from(a2.score) + i64::from(bonus);
            if let Some((old_i, old_j, old_joint, _)) = best {
                if joint < old_joint {
                    continue;
                }
                if joint == old_joint {
                    left_tied |= !a1.same_locus(&MatePrimaryScored::from_aln(&r1[old_i]));
                    right_tied |= !a2.same_locus(&MatePrimaryScored::from_aln(&r2[old_j]));
                    continue;
                }
            }
            best = Some((ii, jj, joint, concordant));
            left_tied = false;
            right_tied = false;
        }
    }

    let (ii, jj, _, concordant) = best?;
    let tie = (left_tied || right_tied).then(|| PairTie {
        first_read,
        left: MatePrimaryScored::from_aln(&r1[ii]),
        right: MatePrimaryScored::from_aln(&r2[jj]),
        left_tied,
        right_tied,
    });
    if concordant {
        left.swap(0, ii);
        right.swap(0, jj);
    }
    tie
}

/// Extra bonus when the (R1[i], R2[j]) cross-product is fully concordant.
const PAIR_BONUS_CONCORDANT: i32 = 30;

/// Promote the best concordant pair before rescue and mate-field assignment.
/// Set `KIRA_PAIR_PROMOTE=0` to disable for an A/B comparison.
fn pair_promote_enabled() -> bool {
    static V: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *V.get_or_init(|| {
        crate::knobs::value("KIRA_PAIR_PROMOTE")
            .map(|s| s != "0" && !s.eq_ignore_ascii_case("false") && !s.eq_ignore_ascii_case("off"))
            .unwrap_or(true)
    })
}

/// `KIRA_SHORT_DPTOPK` — promotion candidate-window size (chains kept per short read).
fn pair_promote_topk() -> usize {
    static V: std::sync::OnceLock<usize> = std::sync::OnceLock::new();
    *V.get_or_init(|| {
        crate::knobs::value("KIRA_SHORT_DPTOPK")
            .ok()
            .and_then(|s| s.parse().ok())
            .filter(|&k: &usize| k >= 1)
            .unwrap_or(5)
    })
}

/// `KIRA_PAIR_BONUS` — concordant joint-score bonus (default 30).
fn pair_bonus_concordant_cfg() -> i32 {
    static V: std::sync::OnceLock<i32> = std::sync::OnceLock::new();
    *V.get_or_init(|| {
        crate::knobs::value("KIRA_PAIR_BONUS")
            .ok()
            .and_then(|s| s.parse().ok())
            .unwrap_or(PAIR_BONUS_CONCORDANT)
    })
}

/// Lightweight view of an alignment used during pair re-ranking.
#[derive(Clone, Copy, Debug)]
struct MatePrimaryScored {
    ref_id: u32,
    ref_start: u32,
    ref_end: u32,
    is_rev: bool,
    score: i32,
}

impl MatePrimaryScored {
    fn from_aln(a: &Alignment) -> Self {
        Self {
            ref_id: a.ref_id,
            ref_start: a.ref_start,
            ref_end: a.ref_end,
            is_rev: a.is_rev,
            score: a.score,
        }
    }

    fn same_locus(&self, other: &Self) -> bool {
        self.ref_id == other.ref_id
            && self.ref_start == other.ref_start
            && self.is_rev == other.is_rev
    }
}

/// Returns true if `(a1, a2)` is a concordant pair under `cfg`: same reference.
fn pair_is_concordant(a1: &MatePrimaryScored, a2: &MatePrimaryScored, cfg: &PairedConfig) -> bool {
    pair_is_concordant_in_window(a1, a2, concordance_window(cfg))
}

fn pair_is_concordant_in_window(
    a1: &MatePrimaryScored,
    a2: &MatePrimaryScored,
    (lo, hi): (u32, u32),
) -> bool {
    if a1.ref_id != a2.ref_id {
        return false;
    }
    let leftmost_is_a1 = a1.ref_start <= a2.ref_start;
    let convergent = if leftmost_is_a1 {
        !a1.is_rev && a2.is_rev
    } else {
        !a2.is_rev && a1.is_rev
    };
    if !convergent {
        return false;
    }
    let frag_lo = a1.ref_start.min(a2.ref_start);
    let frag_hi = a1.ref_end.max(a2.ref_end);
    let tlen = frag_hi.saturating_sub(frag_lo);
    tlen >= lo && tlen <= hi
}

/// 3 σ-around-mean window for **concordance** classification.
pub(crate) fn concordance_window(cfg: &PairedConfig) -> (u32, u32) {
    if cfg.estimator_locked && cfg.insert_sd > 0 {
        let lo = (cfg.insert_mean as i64 - 3 * cfg.insert_sd as i64).max(0) as u32;
        let hi = (cfg.insert_mean as i64 + 3 * cfg.insert_sd as i64).max(0) as u32;
        (lo, hi)
    } else {
        (cfg.insert_min, cfg.insert_max)
    }
}

/// 5 σ-around-mean window for **proper-pair** classification.
fn proper_pair_window(cfg: &PairedConfig) -> (u32, u32) {
    if cfg.estimator_locked && cfg.insert_sd > 0 {
        let lo = (cfg.insert_mean as i64 - 5 * cfg.insert_sd as i64).max(0) as u32;
        let hi = (cfg.insert_mean as i64 + 5 * cfg.insert_sd as i64).max(0) as u32;
        (lo, hi)
    } else {
        (cfg.insert_min, cfg.insert_max)
    }
}

/// Mate rescue for pairs where *both* mates are mapped but their primaries are not concordant.
pub fn rescue_discordant_pairs(
    reads: &[ReadRecord],
    alignments: &mut [Vec<Alignment>],
    index: &Index,
    cfg: &PairedConfig,
    align_cfg: AlignmentConfig,
    rescue_cfg: RescueConfig,
) {
    let mmap_bytes: Option<&[u8]> = index.mmap.as_deref().map(|m| &m[..]);
    rescue_discordant_pairs_with_ref(
        reads,
        alignments,
        &index.reference,
        mmap_bytes,
        cfg,
        align_cfg,
        rescue_cfg,
    );
}

/// Reference-only entry point for [`rescue_discordant_pairs`].
pub fn rescue_discordant_pairs_with_ref(
    reads: &[ReadRecord],
    alignments: &mut [Vec<Alignment>],
    reference: &Reference,
    mmap: Option<&[u8]>,
    cfg: &PairedConfig,
    align_cfg: AlignmentConfig,
    rescue_cfg: RescueConfig,
) {
    if !cfg.is_paired() {
        return;
    }
    debug_assert_eq!(reads.len(), alignments.len());

    // Pairs are independent — parallelize over R1/R2 chunks (per-pair logic unchanged).
    alignments
        .par_chunks_mut(2)
        .zip(reads.par_chunks(2))
        .for_each(|(aln_pair, read_pair)| {
            if aln_pair.len() < 2 || read_pair.len() < 2 {
                return;
            }
            if read_pair[0].pair_role == PairRole::Unpaired
                || read_pair[1].pair_role == PairRole::Unpaired
            {
                return;
            }
            if aln_pair[0].is_empty() || aln_pair[1].is_empty() {
                // Single-side unmapped — handled by rescue_unmapped_mates.
                return;
            }

            let a1 = MatePrimaryScored::from_aln(&aln_pair[0][0]);
            let a2 = MatePrimaryScored::from_aln(&aln_pair[1][0]);
            if pair_is_concordant(&a1, &a2, cfg) {
                return;
            }

            // MAPQ is assigned after pairing. Choose from alignment evidence
            // instead of path-dependent placeholder MAPQ values.
            let (anchor_local, target_local) = {
                let left = (aln_pair[0][0].score, std::cmp::Reverse(aln_pair[0][0].nm));
                let right = (aln_pair[1][0].score, std::cmp::Reverse(aln_pair[1][0].nm));
                if left >= right {
                    (0usize, 1usize)
                } else {
                    (1usize, 0usize)
                }
            };

            let anchor = &aln_pair[anchor_local][0];
            if anchor.score
                < rescue_score_floor(
                    rescue_cfg.min_anchor_score,
                    read_pair[anchor_local].seq.len(),
                    align_cfg,
                )
            {
                return;
            }
            let anchor = MatePrimaryScored::from_aln(anchor);
            let anchor_ref_id = anchor.ref_id;
            let anchor_ref_start = anchor.ref_start as i64;
            let anchor_ref_end = anchor.ref_end as i64;
            let anchor_is_rev = anchor.is_rev;
            let target_current_score = aln_pair[target_local][0].score;

            let ref_seq = reference.sequences[anchor_ref_id as usize].bases(mmap);
            let ref_len = ref_seq.len() as i64;

            let target_is_rev = !anchor_is_rev;
            let Some((win_start, win_end)) = mate_search_window(
                anchor_ref_start,
                anchor_ref_end,
                anchor_is_rev,
                read_pair[target_local].seq.len() as i64,
                cfg,
                ref_len,
            ) else {
                return;
            };
            let win_start = win_start as u32;
            let ref_window = &ref_seq[win_start as usize..win_end as usize];

            let target_seq_owned;
            let target_seq: &[u8] = if target_is_rev {
                target_seq_owned = reverse_complement(&read_pair[target_local].seq);
                &target_seq_owned
            } else {
                &read_pair[target_local].seq
            };

            let min_score =
                rescue_score_floor(rescue_cfg.min_rescued_score, target_seq.len(), align_cfg)
                    .max(target_current_score);
            if let Some(mut aln) = align_in_window(
                target_seq,
                ref_window,
                win_start,
                anchor_ref_id,
                target_is_rev,
                align_cfg,
                min_score,
            ) && pair_is_concordant(&anchor, &MatePrimaryScored::from_aln(&aln), cfg)
            {
                // Mark as rescue-placed so MAPQ assignment ceiling-caps it; the
                // old `aln.mapq = 30` here was a dead store (stage-5 recomputes MAPQ).
                aln.kind = crate::types::AlignmentKind::Rescued;
                aln_pair[target_local].insert(0, aln);
            }
        });
}

/// Build the MateInfo that the unmapped emitter (stage 6) needs for a paired read with no.
fn build_unmapped_mate(
    role: PairRole,
    mate_primary: Option<&MatePrimary>,
    _proper_pair: bool,
) -> MateInfo {
    let (is_r1, is_r2) = match role {
        PairRole::R1 => (true, false),
        PairRole::R2 => (false, true),
        PairRole::Unpaired => (false, false),
    };
    let (mate_ref_id, mate_pos, mate_is_rev, mate_is_unmapped) = match mate_primary {
        Some(m) => (Some(m.ref_id), m.ref_start, m.is_rev, false),
        None => (None, 0, false, true),
    };
    MateInfo {
        is_paired: true,
        is_proper_pair: false, // unmapped reads are never "properly paired"
        mate_is_unmapped,
        mate_is_rev,
        is_first_in_pair: is_r1,
        is_second_in_pair: is_r2,
        mate_ref_id,
        mate_pos,
        tlen: 0,
    }
}

#[cfg(test)]
#[path = "../../tests/unit/pipeline_pairing.rs"]
mod tests;
