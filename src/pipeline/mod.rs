pub mod chunk_io;
pub mod insert_estimate;
pub mod mode;
pub mod pairing;
pub mod split_read;
pub mod stage0_input;
pub mod stage1_sketch;
pub mod stage2_seeding;
pub mod stage3_chaining;
pub mod stage4_alignment;
pub mod stage5_scoring;
pub mod stage6_output;
pub mod tiled;

use std::time::{Duration, Instant};

use anyhow::Result;

use std::sync::{Arc, RwLock};

use crate::alignment::AlignmentConfig;
use crate::alignment::ac_batch;
use crate::alignment::junc_bed::JunctionIndex;
use crate::alignment::splice::SpliceConfig;
use crate::chaining::ChainingConfig;
use crate::exec::DualPool;
use crate::index::Index;
use crate::io::{OutputConfig, SamFormatter};
use crate::mapq::MapqConfig;
use crate::pipeline::insert_estimate::InsertEstimator;
use crate::pipeline::pairing::{
    PairTie, PairedConfig, RescueConfig, apply_pairing, rerank_batch,
    rescue_discordant_pairs_with_ref, rescue_unmapped_mates_with_ref,
};
use crate::pipeline::stage1_sketch::{SketchBatchStats, SketchConfig};
use crate::pipeline::stage2_seeding::{RepeatCountBlock, SeedBatchStats, run_fused_with_counts};
use crate::pipeline::stage3_chaining::{ChainingBatchStats, run as chain_run};
use crate::pipeline::stage4_alignment::{
    AlignBatch, AlignmentBatchStats, AlignmentStageConfig, run as align_run,
};
use crate::pipeline::stage6_output::{serialize_chunks, serialize_into as output_serialize_into};
use crate::seeding::SeedingConfig;
use crate::types::{Alignment, MateInfo, ReadRecord, Reference};

/// Pipeline configuration aggregated across stages.
#[derive(Clone, Debug)]
pub struct PipelineConfig {
    pub sketch: SketchConfig,
    pub seeding: SeedingConfig,
    pub chaining: ChainingConfig,
    pub alignment: AlignmentConfig,
    pub accept_enable: bool,
    pub accept_only_top1: bool,
    pub accept_span_slack: usize,
    pub accept_min_identity: f32,
    pub accept_max_mismatches: usize,
    pub accept_require_score_margin: i32,
    pub dp_topk: usize,
    pub dp_abort_margin: i32,
    pub debug_prefilter: bool,
    pub debug_prefilter_n: usize,
    pub debug_force_accept: bool,
    pub debug_force_accept_n: usize,
    pub long_read_threshold: usize,
    pub max_alignments: usize,
    pub min_chain_ratio: f32,
    pub short_preset: bool,
    pub mapq: MapqConfig,
    pub output: OutputConfig,
    /// Paired-end ingestion + proper-pair policy.
    pub paired: PairedConfig,
    /// Splice-aware alignment policy.
    pub splice: SpliceConfig,
    /// bwa-mem `-T`: alignments scoring below this are dropped before pairing
    /// and output; a read whose best alignment falls under it is unmapped.
    pub min_output_score: i32,
    /// bwa-mem `-S`: skip mate rescue.
    pub skip_mate_rescue: bool,
    /// bwa-mem `-P`: skip pairing — no joint re-rank, no discordant rescue.
    /// Pair flags/TLEN are still stamped from each mate's own best hit.
    pub skip_pairing: bool,
    /// bwa-mem `-5`: for a split read, the segment with the smallest read
    /// coordinate is the primary record.
    pub primary_5p: bool,
    /// Per-contig ALT flag from `REF.alt` (also carried in `mapq`). With it,
    /// a read whose best hit is on an ALT contig but which has an equivalent
    /// primary-assembly hit is reported on the primary assembly, as
    /// `bwa-postalt` does.
    pub alt_mask: Option<Arc<[bool]>>,
}

impl PipelineConfig {
    /// Install the ALT-contig mask (both the placement policy and the MAPQ
    /// model read it). Re-applied whenever a read-mode profile replaces the
    /// config, since profiles are built before the index is known.
    pub fn set_alt_mask(&mut self, mask: Option<Arc<[bool]>>) {
        self.alt_mask = mask.clone();
        self.mapq.alt_mask = mask;
    }
}

/// Per-batch stage timing results (stages 1-6).
#[derive(Clone, Debug)]
pub struct PipelineStageTimes {
    pub stages: [Duration; 6],
}

impl PipelineStageTimes {
    pub fn total(&self) -> Duration {
        self.stages.iter().copied().sum()
    }
}

/// Per-batch pipeline stats.
#[derive(Clone, Debug)]
pub struct PipelineBatchStats {
    pub times: PipelineStageTimes,
    pub align: AlignmentBatchStats,
    pub sketch: SketchBatchStats,
    pub seed: SeedBatchStats,
    pub chaining: ChainingBatchStats,
}

/// Result of `Pipeline::process_batch_serialized` — stats plus a ready-to-write SAM byte buffer.
pub struct PipelineBatchOutput {
    pub stats: PipelineBatchStats,
    pub sam_buf: Vec<u8>,
}

pub struct Pipeline {
    pub calibration: Option<Arc<crate::eval::MapqCalibration>>,
    pub config: PipelineConfig,
    /// Optional in-memory junction annotation (`--junc-bed`).
    pub junctions: Option<Arc<JunctionIndex>>,
    /// Position tolerance for junction lookup (matches the CLI flag).
    pub junc_bed_tolerance: u32,
    /// Insert-size estimator.
    pub insert_estimator: Arc<RwLock<InsertEstimator>>,
    /// Hybrid-aware executor. The compute/light methods remain useful routing
    /// labels, while both use the full selected worker set because stages are
    /// executed serially.
    pub pool: Arc<DualPool>,
}

impl Pipeline {
    pub fn new(config: PipelineConfig) -> Self {
        Self::with_pool(
            config,
            Arc::new(
                DualPool::homogeneous(
                    std::thread::available_parallelism()
                        .map(|n| n.get())
                        .unwrap_or(1),
                )
                .expect("homogeneous fallback pool always builds"),
            ),
        )
    }

    /// Build a pipeline that routes stages through a caller-supplied
    /// hybrid-aware executor. The standalone callers (`Aligner`,
    /// `run_tiled`) build a single `DualPool` once at startup and share
    /// it across every batch.
    pub fn with_pool(config: PipelineConfig, pool: Arc<DualPool>) -> Self {
        let estimator = Arc::new(RwLock::new(InsertEstimator::new(config.paired)));
        Self {
            config,
            junctions: None,
            junc_bed_tolerance: 2,
            insert_estimator: estimator,
            calibration: None,
            pool,
        }
    }

    /// Attach a parsed junction annotation.
    pub fn with_junctions(mut self, junctions: Option<Arc<JunctionIndex>>, tolerance: u32) -> Self {
        self.junctions = junctions;
        self.junc_bed_tolerance = tolerance;
        self
    }

    /// Run only stages 1-4 (sketch → seed → chain → align).
    ///
    /// Stage routing labels distinguish compute-heavy and bookkeeping work;
    /// both consume the complete configured pool.
    pub fn process_to_align_batch(
        &self,
        input: stage0_input::InputBatch,
        index: &Index,
    ) -> crate::pipeline::stage4_alignment::AlignBatch {
        self.align_candidates(input, index, self.config.paired, None)
            .0
    }

    pub(crate) fn process_tile_candidates(
        &self,
        input: stage0_input::InputBatch,
        index: &Index,
        index_cfg: crate::index::IndexConfig,
    ) -> (AlignBatch, Vec<RepeatCountBlock>) {
        let (aligned, _, _, _, _, counts) = self.align_candidates(
            input,
            index,
            self.config.paired,
            Some((index_cfg, self.config.seeding.long_read_threshold)),
        );
        (aligned, counts)
    }

    #[allow(clippy::type_complexity)]
    fn align_candidates(
        &self,
        input: stage0_input::InputBatch,
        index: &Index,
        paired_cfg: PairedConfig,
        repeat_cfg: Option<(crate::index::IndexConfig, usize)>,
    ) -> (
        AlignBatch,
        [Duration; 6],
        SketchBatchStats,
        SeedBatchStats,
        ChainingBatchStats,
        Vec<RepeatCountBlock>,
    ) {
        let mut stages = [Duration::ZERO; 6];

        // Stage 2 combines sketching with memory-bound seed lookups.
        let t1 = Instant::now();
        let ((seeds, sketch_stats), repeat_counts) = self.pool.install_compute(|| {
            run_fused_with_counts(
                input,
                index,
                self.config.sketch,
                self.config.seeding,
                &[],
                repeat_cfg,
            )
        });
        let seed_stats = seeds.stats.clone();
        stages[1] = t1.elapsed();
        if crate::knobs::value_os("KIRA_STATS").is_some() {
            crate::kira_info!(
                "[KIRA_SEED] adaptive_retries={} repeat_rescues={}",
                seed_stats.adaptive_retries,
                seed_stats.repeat_rescues
            );
        }

        // Stage 3 chaining — scalar predecessor DP.
        let t2 = Instant::now();
        let chains = self
            .pool
            .install_light(|| chain_run(seeds, self.config.chaining));
        let chaining_stats = chains.stats.clone();
        stages[2] = t2.elapsed();

        let ts4 = Instant::now();
        // Stage 4 alignment — banded SW / spectral / WFA, the hottest
        // SIMD path in the whole pipeline → P-pool.
        let mut align = self.pool.install_compute(|| {
            if self.config.splice.enabled {
                crate::alignment::splice::splice_align_batch(
                    chains,
                    index,
                    self.config.alignment,
                    self.config.splice,
                    self.junctions.as_deref(),
                    self.junc_bed_tolerance,
                )
            } else {
                align_run(
                    chains,
                    index,
                    AlignmentStageConfig {
                        cfg: self.config.alignment,
                        min_chain_ratio: self.config.min_chain_ratio,
                        accept_enable: self.config.accept_enable,
                        accept_only_top1: self.config.accept_only_top1,
                        accept_span_slack: self.config.accept_span_slack,
                        accept_min_identity: self.config.accept_min_identity,
                        accept_max_mismatches: self.config.accept_max_mismatches,
                        accept_require_score_margin: self.config.accept_require_score_margin,
                        dp_topk: self.config.dp_topk,
                        dp_abort_margin: self.config.dp_abort_margin,
                        debug_prefilter: self.config.debug_prefilter,
                        debug_prefilter_n: self.config.debug_prefilter_n,
                        debug_force_accept: self.config.debug_force_accept,
                        debug_force_accept_n: self.config.debug_force_accept_n,
                        long_read_threshold: self.config.long_read_threshold,
                        max_alignments: self.config.max_alignments,
                        short_preset: self.config.short_preset,
                        paired: paired_cfg,
                    },
                )
            }
        });
        stages[3] = ts4.elapsed();

        // AC has a separate timing slot. Its exact-match rescue only runs
        // after indexed alignment, with the unresolved reads as patterns.
        let t_ac = Instant::now();
        let ac_stats = self.pool.install_compute(|| {
            ac_batch::rescue_missing(
                &align.reads,
                &mut align.alignments,
                index,
                self.config.alignment,
                self.config.max_alignments,
            )
        });
        stages[0] = t_ac.elapsed();
        let ac_rescued = ac_stats.reads_resolved;
        if ac_rescued > 0 {
            align.stats.unmapped = align
                .alignments
                .iter()
                .filter(|hits| hits.is_empty())
                .count();
            align.stats.exact_matches += ac_rescued;
        }

        if crate::knobs::value_os("KIRA_STATS").is_some() {
            crate::kira_info!(
                "[KIRA_AC] reads={} eligible={} resolved={} ambiguous={} fwd_hits={} rev_hits={} build={:.2}ms scan={:.2}ms rescued={}",
                ac_stats.n_reads,
                ac_stats.reads_eligible,
                ac_stats.reads_resolved,
                ac_stats.reads_ambiguous,
                ac_stats.fwd_hits,
                ac_stats.rev_hits,
                ac_stats.build_ms,
                ac_stats.scan_ms,
                ac_rescued,
            );
        }

        (
            align,
            stages,
            sketch_stats,
            seed_stats,
            chaining_stats,
            repeat_counts,
        )
    }

    /// Run stages 1-6 producing a ready-to-write SAM byte buffer.
    pub fn process_batch_serialized(
        &self,
        input: stage0_input::InputBatch,
        index: &Index,
        formatter: &SamFormatter,
        read_group: Option<&str>,
    ) -> Result<PipelineBatchOutput> {
        let mut sam_buf = Vec::new();
        let stats = self.process_batch_into(input, index, formatter, read_group, &mut sam_buf)?;
        Ok(PipelineBatchOutput { stats, sam_buf })
    }

    /// Run stages 1-5 and hand back the scored batch unserialised, for in-process
    /// consumers that want alignment records rather than SAM text.
    pub fn process_batch_scored(
        &self,
        input: stage0_input::InputBatch,
        index: &Index,
    ) -> Result<(stage5_scoring::ScoredBatch, PipelineBatchStats)> {
        // Read the current insert-size estimate before stage 4: the mate-guided
        // candidate search needs the concordance window to judge (R1 chain, R2
        // chain) combinations. The estimator is only *updated* after pairing, so
        // reading it here observes the same value stage 4 would have seen.
        let paired_cfg = self
            .insert_estimator
            .read()
            .map(|e| e.current())
            .unwrap_or(self.config.paired);

        let (mut align, mut stages, sketch_stats, seed_stats, chaining_stats, _) =
            self.align_candidates(input, index, paired_cfg, None);
        let t_stage4 = stages[3];
        let post_start = Instant::now();

        let policy = PostAlignPolicy {
            reference: &index.reference,
            mmap: index.mmap.as_deref().map(|m| &m[..]),
            config: &self.config,
            pool: &self.pool,
        };
        let post = policy.apply(
            &align.reads,
            &mut align.alignments,
            &mut align.unmapped_mate_info,
            &paired_cfg,
            Some(&self.insert_estimator),
        );
        let t_rescue_unmapped = post.rescue_unmapped;
        let t_pair_rerank = post.pair_rerank;
        let t_rescue_discordant = post.rescue_discordant;
        let t_apply_pairing = post.apply_pairing;
        let paired_cfg_final = post.paired_cfg;

        stages[3] = t_stage4 + post_start.elapsed();
        if crate::knobs::value_os("KIRA_STATS").is_some() {
            crate::kira_info!(
                "[KIRA_STAGE3_BREAKDOWN] stage4_align={:.3}ms rescue_unmapped={:.3}ms pair_rerank={:.3}ms rescue_discordant={:.3}ms apply_pairing={:.3}ms total_s3={:.3}ms",
                t_stage4.as_secs_f64() * 1000.0,
                t_rescue_unmapped.as_secs_f64() * 1000.0,
                t_pair_rerank.as_secs_f64() * 1000.0,
                t_rescue_discordant.as_secs_f64() * 1000.0,
                t_apply_pairing.as_secs_f64() * 1000.0,
                stages[3].as_secs_f64() * 1000.0,
            );
        }

        let t4 = Instant::now();
        let pair_ctx = if paired_cfg_final.is_paired() {
            Some(crate::mapq::PairMapqContext {
                insert_mean: paired_cfg_final.insert_mean,
                insert_sd: paired_cfg_final.insert_sd,
                discordant_cap: 10,
            })
        } else {
            None
        };
        // Stage 5 MAPQ — light scalar math. The primary is kept as chosen
        // when an earlier policy picked it on grounds other than score.
        let preserve_primary = self.config.primary_5p || self.config.alt_mask.is_some();
        let scored = self.pool.install_light(|| {
            let mut scored = stage5_scoring::run_calibrated(
                align,
                self.config.mapq.clone(),
                pair_ctx,
                preserve_primary,
                self.calibration.as_deref(),
            );
            post.cap_pair_ties(&mut scored.alignments);
            scored
        });
        let align_stats = scored.stats.clone();
        stages[4] = t4.elapsed();

        Ok((
            scored,
            PipelineBatchStats {
                times: PipelineStageTimes { stages },
                align: align_stats,
                sketch: sketch_stats,
                seed: seed_stats,
                chaining: chaining_stats,
            },
        ))
    }

    /// Run stages 1-6 with ordered SAM/PAF chunks for a streaming writer.
    pub(crate) fn process_batch_chunks(
        &self,
        input: stage0_input::InputBatch,
        index: &Index,
        formatter: &SamFormatter,
        read_group: Option<&str>,
    ) -> Result<(PipelineBatchStats, Vec<Vec<u8>>)> {
        let (scored, mut stats) = self.process_batch_scored(input, index)?;
        let t5 = Instant::now();
        let chunks = serialize_chunks(
            scored,
            formatter,
            read_group,
            self.config.output,
            self.config.max_alignments,
        )?;
        stats.times.stages[5] = t5.elapsed();
        Ok((stats, chunks))
    }

    /// [`Self::process_batch_serialized`] writing into a caller-owned SAM buffer,
    /// so the driver can recycle one buffer across batches.
    pub fn process_batch_into(
        &self,
        input: stage0_input::InputBatch,
        index: &Index,
        formatter: &SamFormatter,
        read_group: Option<&str>,
        sam_buf: &mut Vec<u8>,
    ) -> Result<PipelineBatchStats> {
        let (scored, mut stats) = self.process_batch_scored(input, index)?;

        // Stage 6 SAM emit — pure string formatting.
        let t5 = Instant::now();
        output_serialize_into(
            scored,
            formatter,
            read_group,
            self.config.output,
            self.config.max_alignments,
            sam_buf,
        )?;
        stats.times.stages[5] = t5.elapsed();
        Ok(stats)
    }
}

/// Everything that runs between stage 4 and stage 5, shared by the in-memory
/// driver and the tiled (`--split-prefix`) driver so both apply the same
/// record-level policies in the same order:
///
/// 1. order each read's candidates by score (stage 4 emits them in DP-job
///    order, and the tiled merge concatenates per-tile lists);
/// 2. mate rescue of unmapped mates, pair re-ranking, discordant rescue;
/// 3. the `-T` score floor, the `-5` primary rule and the ALT policy;
/// 4. indel left-normalization;
/// 5. pair stamping (flags, RNEXT/PNEXT/TLEN) and the insert-size update.
pub struct PostAlignPolicy<'a> {
    pub reference: &'a Reference,
    pub mmap: Option<&'a [u8]>,
    pub config: &'a PipelineConfig,
    pub pool: &'a DualPool,
}

/// Timings and the paired-end configuration in force after the policies ran.
pub struct PostAlignOutcome {
    pub rescue_unmapped: Duration,
    pub pair_rerank: Duration,
    pub rescue_discordant: Duration,
    pub apply_pairing: Duration,
    /// `paired_cfg` refined by this batch's proper pairs, if the estimator
    /// locked on them.
    pub paired_cfg: PairedConfig,
    pair_ties: Vec<PairTie>,
}

impl PostAlignOutcome {
    pub fn cap_pair_ties(&self, alignments: &mut [Vec<Alignment>]) {
        for tie in &self.pair_ties {
            tie.cap_mapq(alignments);
        }
    }
}

impl PostAlignPolicy<'_> {
    pub fn apply(
        &self,
        reads: &[ReadRecord],
        alignments: &mut [Vec<Alignment>],
        unmapped_mate_info: &mut [Option<MateInfo>],
        paired_cfg: &PairedConfig,
        estimator: Option<&RwLock<InsertEstimator>>,
    ) -> PostAlignOutcome {
        let cfg = self.config;
        let reference = self.reference;
        let mmap = self.mmap;
        let acfg = cfg.alignment;

        order_candidates_by_score(alignments);

        let tru = Instant::now();
        if !cfg.skip_mate_rescue {
            self.pool.install_compute(|| {
                rescue_unmapped_mates_with_ref(
                    reads,
                    alignments,
                    reference,
                    mmap,
                    paired_cfg,
                    acfg,
                    RescueConfig::default(),
                )
            });
        }
        let rescue_unmapped = tru.elapsed();

        // A concordance bonus cannot make an ineligible placement reportable.
        if paired_cfg.is_paired() && !cfg.skip_pairing && cfg.min_output_score > i32::MIN {
            apply_min_output_score(alignments, cfg.min_output_score);
        }

        let tpr = Instant::now();
        let pair_ties = if cfg.skip_pairing || !paired_cfg.is_paired() {
            Vec::new()
        } else {
            self.pool
                .install_compute(|| rerank_batch(reads, alignments, paired_cfg, cfg.dp_topk.max(2)))
        };
        let pair_rerank_t = tpr.elapsed();

        let trd = Instant::now();
        if !cfg.skip_mate_rescue && !cfg.skip_pairing {
            self.pool.install_compute(|| {
                rescue_discordant_pairs_with_ref(
                    reads,
                    alignments,
                    reference,
                    mmap,
                    paired_cfg,
                    acfg,
                    RescueConfig::default(),
                )
            });
        }
        let rescue_discordant = trd.elapsed();

        // bwa-mem `-T`: the score floor applies to everything the stages above
        // produced, rescued placements included, and runs before pairing so
        // the mate's RNEXT/PNEXT never point at a record that is not emitted.
        if cfg.min_output_score > i32::MIN {
            apply_min_output_score(alignments, cfg.min_output_score);
        }
        // bwa-mem `-5`: choose the primary segment of a split read by read
        // coordinate, also before pairing for the same reason.
        if cfg.primary_5p {
            apply_primary_5p(reads, alignments);
        }
        // ALT contigs: prefer an equivalent primary-assembly placement over an
        // ALT one (bwa-postalt), before pairing sees the coordinates.
        if let Some(mask) = cfg.alt_mask.as_deref() {
            apply_alt_primary_policy(reads, alignments, mask, acfg.mismatch);
        }

        // Indel left-normalization: canonicalise gap placement so equivalent
        // alignments of the same variant emit identical CIGARs (GATK
        // LeftAlignIndels / bcftools norm convention). Runs before pairing so
        // TLEN/proper-pair geometry sees final coordinates — which in fact
        // never move: normalization only slides indels within the aligned
        // span. NM/MD are recomputed for the records that moved.
        self.pool.install_compute(|| {
            crate::alignment::normalize::normalize_alignments(reads, alignments, |ref_id| {
                reference.sequences[ref_id as usize].bases(mmap)
            })
        });

        let tap = Instant::now();
        apply_pairing(reads, alignments, unmapped_mate_info, paired_cfg);
        let apply_pairing_t = tap.elapsed();

        let refined = match estimator {
            Some(e) if paired_cfg.is_paired() => {
                e.write().ok().and_then(|mut e| e.observe_batch(alignments))
            }
            _ => None,
        };

        PostAlignOutcome {
            rescue_unmapped,
            pair_rerank: pair_rerank_t,
            rescue_discordant,
            apply_pairing: apply_pairing_t,
            paired_cfg: refined.unwrap_or(*paired_cfg),
            pair_ties,
        }
    }
}

/// Put each read's best-scoring candidate in slot 0. Stage 4 pushes DP results
/// in chain order and the tiled merge concatenates per-tile lists, so without
/// this a weaker hit could stay primary whenever pair re-ranking found no
/// concordant pair (mate unmapped, discordant, other chromosome) and the
/// primary-preserving MAPQ path then reported MAPQ 0 for it. Supplementary
/// segments keep their relative order after the primaries/secondaries; the
/// sort is stable so equal scores keep the stage-4 order.
fn order_candidates_by_score(alignments: &mut [Vec<Alignment>]) {
    for alns in alignments.iter_mut() {
        if alns.len() < 2 {
            continue;
        }
        alns.sort_by(|a, b| {
            a.is_supplementary
                .cmp(&b.is_supplementary)
                .then_with(|| b.score.cmp(&a.score))
                .then_with(|| a.nm.cmp(&b.nm))
        });
    }
}

/// bwa-mem `-T`: drop alignments below `min_score`. If the primary (slot 0)
/// falls under the floor the read becomes unmapped — a secondary or
/// supplementary segment never gets promoted past a rejected primary.
fn apply_min_output_score(alignments: &mut [Vec<crate::types::Alignment>], min_score: i32) {
    for alns in alignments.iter_mut() {
        if alns.first().is_some_and(|a| a.score < min_score) {
            alns.clear();
        } else {
            alns.retain(|a| a.score >= min_score);
        }
    }
}

/// bwa-mem `-5`: among the primary and its supplementary segments, the one
/// covering the smallest read coordinate (in original read orientation)
/// becomes the primary. Secondaries are untouched.
fn apply_primary_5p(
    reads: &[crate::types::ReadRecord],
    alignments: &mut [Vec<crate::types::Alignment>],
) {
    for (alns, read) in alignments.iter_mut().zip(reads) {
        if alns.len() < 2 || !alns.iter().any(|a| a.is_supplementary) {
            continue;
        }
        let read_len = read.seq.len() as u32;
        let oriented_start = |a: &crate::types::Alignment| -> u32 {
            if a.is_rev {
                read_len.saturating_sub(a.read_end)
            } else {
                a.read_start
            }
        };
        let best = alns
            .iter()
            .enumerate()
            .filter(|(_, a)| !a.is_secondary)
            .min_by_key(|(i, a)| (oriented_start(a), *i))
            .map(|(i, _)| i);
        if let Some(i) = best
            && i != 0
        {
            alns.swap(0, i);
            alns[0].is_supplementary = false;
            alns[i].is_supplementary = true;
        }
    }
}

/// bwa-postalt lite: when the best hit is on an ALT contig and a
/// primary-assembly hit covering the same read region scores within one
/// mismatch of it, the primary-assembly hit becomes the primary record. The
/// ALT hit stays as a competitor (it still counts against an ALT primary in
/// the MAPQ model, and never against a primary-assembly one).
fn apply_alt_primary_policy(
    reads: &[crate::types::ReadRecord],
    alignments: &mut [Vec<crate::types::Alignment>],
    mask: &[bool],
    mismatch: i32,
) {
    let is_alt = |ref_id: u32| mask.get(ref_id as usize).copied().unwrap_or(false);
    for (alns, read) in alignments.iter_mut().zip(reads) {
        if alns.len() < 2 || !is_alt(alns[0].ref_id) {
            continue;
        }
        let read_len = read.seq.len() as u32;
        let interval = |a: &crate::types::Alignment| -> (u32, u32) {
            if a.is_rev {
                (
                    read_len.saturating_sub(a.read_end),
                    read_len.saturating_sub(a.read_start),
                )
            } else {
                (a.read_start, a.read_end)
            }
        };
        let (ps, pe) = interval(&alns[0]);
        let floor = alns[0].score - mismatch.max(1);
        let pick = alns
            .iter()
            .enumerate()
            .skip(1)
            .filter(|(_, a)| !is_alt(a.ref_id) && !a.is_supplementary && a.score >= floor)
            .filter(|(_, a)| {
                let (s, e) = interval(a);
                let overlap = e.min(pe).saturating_sub(s.max(ps));
                overlap.saturating_mul(100) / (pe - ps).max(1) >= 50
            })
            .max_by_key(|(i, a)| (a.score, std::cmp::Reverse(*i)))
            .map(|(i, _)| i);
        if let Some(i) = pick {
            alns.swap(0, i);
            alns[0].is_secondary = false;
            alns[0].is_supplementary = false;
        }
    }
}

#[cfg(test)]
mod policy_tests {
    use super::{apply_alt_primary_policy, apply_min_output_score, apply_primary_5p};
    use crate::types::{Alignment, AlignmentKind, CigarKind, CigarOp, MateInfo, ReadRecord};

    fn aln(ref_id: u32, score: i32, read_start: u32, read_end: u32, is_rev: bool) -> Alignment {
        Alignment {
            kind: AlignmentKind::DpAligned,
            ref_id,
            ref_start: 1000,
            ref_end: 1000 + (read_end - read_start),
            read_start,
            read_end,
            cigar: vec![CigarOp {
                len: read_end - read_start,
                op: CigarKind::Match,
            }],
            score,
            mapq: 0,
            is_rev,
            is_secondary: false,
            is_supplementary: false,
            nm: 0,
            md: String::new(),
            as_score: score,
            xs_score: None,
            xs_strand: None,
            mate: MateInfo::default(),
        }
    }

    fn read(len: usize) -> ReadRecord {
        ReadRecord::new_unpaired("r".into(), vec![b'A'; len], None)
    }

    #[test]
    fn subfloor_concordant_candidate_cannot_displace_a_reportable_primary() {
        use crate::cli::commands::mem::{FusedAlignerParams, build_short_pe_aligner};
        use crate::types::{PairRole, Reference};
        let (aligner, _) = build_short_pe_aligner(&FusedAlignerParams {
            reference: "fixture.fa".into(),
            index: None,
            threads: 1,
            num_p_threads: None,
            num_e_threads: None,
            batch_bases: 1000,
            read_group: None,
            paired: true,
            interleaved: false,
            insert_size: None,
            insert_window: "0,1000".into(),
            n_read_files: 2,
        })
        .unwrap();
        let mut config = aligner.config().pipeline.clone();
        config.skip_mate_rescue = true;
        let pool = super::DualPool::homogeneous(1).unwrap();
        let reference = Reference {
            sequences: (0..2)
                .map(|i| crate::types::RefSeq {
                    name: format!("c{i}"),
                    bases: crate::types::RefBases::Owned(vec![b'A'; 2000]),
                })
                .collect(),
        };
        let policy = super::PostAlignPolicy {
            config: &config,
            reference: &reference,
            mmap: None,
            pool: &pool,
        };
        let mut reads = [read(150), read(150)];
        reads[0].pair_role = PairRole::R1;
        reads[1].pair_role = PairRole::R2;
        for (candidate, expected) in [(25, 1), (31, 0)] {
            let mut right = aln(0, 150, 0, 150, true);
            right.ref_start += 200;
            right.ref_end += 200;
            let mut alns = [
                vec![aln(1, 50, 0, 150, false), aln(0, candidate, 0, 150, false)],
                vec![right],
            ];
            policy.apply(&reads, &mut alns, &mut [None, None], &config.paired, None);
            assert_eq!(alns[0][0].ref_id, expected);
        }
    }

    #[test]
    fn min_output_score_unmaps_read_when_primary_is_below_floor() {
        let mut alns = vec![vec![aln(0, 25, 0, 150, false), aln(1, 40, 0, 150, false)]];
        apply_min_output_score(&mut alns, 30);
        assert!(
            alns[0].is_empty(),
            "a rejected primary never promotes a runner-up"
        );
    }

    #[test]
    fn min_output_score_prunes_only_low_secondaries_otherwise() {
        let mut alns = vec![vec![aln(0, 140, 0, 150, false), aln(1, 20, 0, 150, false)]];
        apply_min_output_score(&mut alns, 30);
        assert_eq!(alns[0].len(), 1);
        assert_eq!(alns[0][0].score, 140);
    }

    #[test]
    fn primary_5p_picks_smallest_read_coordinate_in_original_orientation() {
        // Primary covers read 80..150 on the reverse strand (original 0..70);
        // supplementary covers 0..70 forward (original 0..70 too? no: 0..70).
        // Make the supplementary the 5'-most in *original* coordinates.
        let mut primary = aln(0, 70, 80, 150, false); // original 80..150
        let mut supp = aln(1, 60, 0, 70, false); // original 0..70
        primary.is_supplementary = false;
        supp.is_supplementary = true;
        let mut alns = vec![vec![primary, supp]];
        apply_primary_5p(&[read(150)], &mut alns);
        assert_eq!(alns[0][0].ref_id, 1, "the 5'-most segment becomes primary");
        assert!(!alns[0][0].is_supplementary);
        assert!(alns[0][1].is_supplementary);
    }

    #[test]
    fn primary_5p_accounts_for_reverse_strand_segments() {
        // Reverse-strand segment at read 0..70 sits at original 80..150.
        let mut primary = aln(0, 70, 0, 70, true); // original 80..150
        let mut supp = aln(1, 60, 70, 150, false); // original 70..150 — 5'-most is 70
        primary.is_supplementary = false;
        supp.is_supplementary = true;
        let mut alns = vec![vec![primary, supp]];
        apply_primary_5p(&[read(150)], &mut alns);
        assert_eq!(alns[0][0].ref_id, 1);
    }

    #[test]
    fn alt_policy_moves_equivalent_primary_assembly_hit_to_primary() {
        let mask = &[false, true][..];
        // Best hit on the ALT contig (ref 1), primary-assembly hit one mismatch worse.
        let mut alns = vec![vec![aln(1, 150, 0, 150, false), aln(0, 146, 0, 150, false)]];
        apply_alt_primary_policy(&[read(150)], &mut alns, mask, 4);
        assert_eq!(alns[0][0].ref_id, 0);
        assert!(!alns[0][0].is_secondary);
        assert_eq!(alns[0][1].ref_id, 1);
    }

    #[test]
    fn alt_policy_keeps_alt_primary_when_primary_assembly_hit_is_clearly_worse() {
        let mask = &[false, true][..];
        let mut alns = vec![vec![aln(1, 150, 0, 150, false), aln(0, 130, 0, 150, false)]];
        apply_alt_primary_policy(&[read(150)], &mut alns, mask, 4);
        assert_eq!(
            alns[0][0].ref_id, 1,
            "a 5-mismatch gap is real divergence, not an ALT tie"
        );
    }

    #[test]
    fn alt_policy_ignores_non_alt_primaries_and_disjoint_segments() {
        let mask = &[false, true][..];
        let mut alns = vec![vec![aln(0, 150, 0, 150, false), aln(1, 150, 0, 150, false)]];
        apply_alt_primary_policy(&[read(150)], &mut alns, mask, 4);
        assert_eq!(
            alns[0][0].ref_id, 0,
            "a primary-assembly primary is left alone"
        );

        // ALT primary whose only primary-assembly hit covers a different read region.
        let mut alns = vec![vec![aln(1, 70, 0, 70, false), aln(0, 70, 80, 150, false)]];
        apply_alt_primary_policy(&[read(150)], &mut alns, mask, 4);
        assert_eq!(
            alns[0][0].ref_id, 1,
            "disjoint segments are not alternatives"
        );
    }
}
