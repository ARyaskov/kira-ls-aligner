use super::{Oracle, json};
use kira_ls_aligner::alignment::bitpacked::{PackedDna, scan_best_with_second};
use kira_ls_aligner::alignment::myers::bounded_edit_distance;
use kira_ls_aligner::chaining::{ChainingConfig, ChainingStats, chain_anchors};
use kira_ls_aligner::simd::{count_mismatches, count_mismatches_bounded};
use kira_ls_aligner::types::{Anchor, Strand};
use serde_json::Value;

fn string(bases: &[u8]) -> &str {
    std::str::from_utf8(bases).unwrap()
}

fn myers_case(cases: &mut Vec<(Value, Value)>, query: &[u8], reference: &[u8], budget: usize) {
    let result = bounded_edit_distance(query, reference, budget);
    cases.push((
        json!({"op": "bounded_edit_distance", "query": string(query),
            "reference": string(reference), "budget": budget}),
        json!(result),
    ));
}

fn packed_case(cases: &mut Vec<(Value, Value)>, query: &[u8], reference: &[u8]) {
    let q = PackedDna::pack(query);
    let r = PackedDna::pack(reference);
    // Production callers check reference validity before using these pre-shifts.
    let best = r
        .valid
        .then(|| scan_best_with_second(&q, &r.pre_shifted_window(), r.len))
        .flatten();
    let result = best.map(|(hit, second)| {
        assert_eq!(hit.matches + hit.mismatches, query.len());
        (hit.shift, (hit.mismatches, second))
    });
    cases.push((
        json!({"op": "packed_scan", "query": string(query), "reference": string(reference)}),
        json!(result),
    ));
}

fn hamming_case(cases: &mut Vec<(Value, Value)>, query: &[u8], reference: &[u8]) {
    let count = count_mismatches(query, reference);
    assert_eq!(count, kira_simd::scalar::count_mismatches(query, reference));
    #[cfg(target_arch = "x86_64")]
    if std::arch::is_x86_feature_detected!("avx2") {
        assert_eq!(
            count,
            kira_simd::x86::avx2::count_mismatches(query, reference)
        );
    }
    #[cfg(target_arch = "aarch64")]
    if std::arch::is_aarch64_feature_detected!("neon") {
        assert_eq!(
            count,
            kira_simd::arm::neon::count_mismatches(query, reference)
        );
    }
    for budget in [0, 1, 8] {
        let bounded = count_mismatches_bounded(query, reference, budget);
        if count <= budget as usize {
            assert_eq!(bounded as usize, count);
        } else {
            assert!(bounded > budget);
        }
    }
    cases.push((
        json!({"op": "hamming_distance", "query": string(query), "reference": string(reference)}),
        json!(count),
    ));
}

fn exhaustive_cases(max_len: usize) -> Vec<(Value, Value)> {
    let mut cases = Vec::new();
    let sequences: Vec<_> = (0..=max_len)
        .flat_map(|len| {
            (0..(1usize << len)).map(move |value| {
                (0..len)
                    .map(|bit| b"AC"[(value >> bit) & 1])
                    .collect::<Vec<_>>()
            })
        })
        .collect();
    for query in &sequences {
        for reference in &sequences {
            for budget in 0..=query.len() {
                myers_case(&mut cases, query, reference, budget);
            }
            packed_case(&mut cases, query, reference);
        }
    }
    cases
}

fn xorshift(seed: &mut u64) -> usize {
    *seed ^= *seed << 13;
    *seed ^= *seed >> 7;
    *seed ^= *seed << 17;
    *seed as usize
}

fn boundary_cases() -> Vec<(Value, Value)> {
    let mut cases = Vec::new();
    let mut seed = 0x46a9_b1fc_2de3_7825u64;
    for len in [0, 1, 2, 31, 32, 63, 64, 65, 127, 128, 129, 255, 256, 257] {
        let query: Vec<_> = (0..len).map(|_| b"ACGT"[xorshift(&mut seed) % 4]).collect();
        let mut lower_mixed: Vec<_> = query.iter().map(u8::to_ascii_lowercase).collect();
        if len > 0 {
            lower_mixed[len - 1] = b'N';
        }
        hamming_case(&mut cases, &query, &lower_mixed);
        let anchored = [&b"TN"[..], &lower_mixed, b"NN"].concat();
        let ambiguous = vec![b'N'; len];
        for variant in [anchored.as_slice(), ambiguous.as_slice(), b""] {
            for budget in [0, 1, len] {
                myers_case(&mut cases, &query, variant, budget);
            }
        }
        for phase in 0..4 {
            let reference = [&b"TTT"[..phase], &query, b"T"].concat();
            packed_case(&mut cases, &query, &reference);
        }
    }
    for (query, reference) in [
        (b"N" as &[u8], b"N" as &[u8]),
        (b"aC", b"ACAC"),
        (b"A", b"N"),
    ] {
        myers_case(&mut cases, query, reference, 1);
        packed_case(&mut cases, query, reference);
    }
    for len in [254, 255, 256, 257, 258, 511, 512, 513, 514, 520] {
        for phase in 0..4 {
            let query: Vec<_> = (0..len).map(|_| b"ACGT"[xorshift(&mut seed) % 4]).collect();
            let mut reference = [&b"TTT"[..phase], &query, b"Ta"].concat();
            reference[phase + len / 2] = b"ACGT"[xorshift(&mut seed) % 4];
            packed_case(&mut cases, &query, &reference);
        }
    }
    cases
}

fn chaining_config() -> ChainingConfig {
    ChainingConfig {
        max_dist: 1000,
        max_anchors: 100,
        max_chains: 4,
        gap_open: 2,
        gap_extend: 1,
        log_gap: 0.0,
        rmq_window: 100,
        keep_anchors: true,
    }
}

fn anchor(q: u32, r: u32, len: u32, ref_id: u32, strand: Strand) -> Anchor {
    Anchor {
        read_start: q,
        read_end: q + len,
        ref_start: r,
        ref_end: r + len,
        ref_id,
        strand,
        score: len as i32,
    }
}

fn chain_request(anchors: &[Anchor], cfg: ChainingConfig) -> Value {
    let anchors: Vec<_> = anchors
        .iter()
        .map(|a| {
            json!({
                "ref_id": a.ref_id, "reverse": a.strand == Strand::Reverse,
                "read_start": a.read_start, "read_end": a.read_end,
                "ref_start": a.ref_start, "ref_end": a.ref_end, "score": a.score,
            })
        })
        .collect();
    json!({
        "op": "chain_anchors", "anchors": anchors, "max_dist": cfg.max_dist,
        "gap_open": cfg.gap_open, "gap_extend": cfg.gap_extend,
    })
}

fn check_chaining(oracle: &mut Oracle) {
    let mut seed = 0xbfd8_5a42_c963_801eu64;
    let cfg = chaining_config();
    for len in 0..=32 {
        let mut anchors = Vec::with_capacity(len);
        // Every transition within a group has nonnegative contribution and zero drift.
        // This makes the best traceback sink score equal to the best score over all endpoints.
        for _ in 0..len {
            let group = xorshift(&mut seed) % 4;
            let q = (xorshift(&mut seed) % 1000) as u32;
            let span = (1 + xorshift(&mut seed) % 30) as u32;
            let strand = if group.is_multiple_of(2) {
                Strand::Forward
            } else {
                Strand::Reverse
            };
            anchors.push(anchor(q, q + 100, span, (group / 2) as u32, strand));
        }
        let chains = chain_anchors(&anchors, cfg, &mut ChainingStats::default());
        let expected = chains.first().map(|chain| chain.score);
        let result = oracle.call(chain_request(&anchors, cfg));
        assert_eq!(
            result.get("score").and_then(Value::as_i64),
            expected.map(i64::from)
        );
    }

    let anchors = [
        anchor(0, 100, 10, 0, Strand::Forward),
        anchor(11, 112, 1, 0, Strand::Forward),
    ];
    let fixture: Value = serde_json::from_str(include_str!(
        "../fixtures/formal/chaining_terminal_sink.json"
    ))
    .unwrap();
    let request = chain_request(&anchors, cfg);
    assert_eq!(fixture["request"], request);
    let chains = chain_anchors(&anchors, cfg, &mut ChainingStats::default());
    assert_eq!(chains.len(), 1);
    assert_eq!(chains[0].anchors.len(), 2);
    assert_eq!(json!(chains[0].score), fixture["rust_score"]);
    let result = oracle.call(request);
    assert_eq!(result["score"], fixture["all_endpoints_score"]);
}

pub(super) fn check(oracle: &mut Oracle) {
    let max_len = std::env::var("KIRA_FORMAL_OPT_EXHAUSTIVE_LEN").map_or(3, |value| {
        value
            .parse::<usize>()
            .expect("invalid KIRA_FORMAL_OPT_EXHAUSTIVE_LEN")
    });
    assert!(
        max_len <= 6,
        "optimization enumeration is limited to length 6"
    );
    let exhaustive = exhaustive_cases(max_len);
    let boundary = boundary_cases();
    eprintln!(
        "Optimization oracle cases: {} exhaustive, {} boundary, 34 chaining",
        exhaustive.len(),
        boundary.len()
    );
    for (request, expected) in exhaustive.into_iter().chain(boundary) {
        oracle.check(request, expected);
    }
    check_chaining(oracle);
}
