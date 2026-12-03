use kira_ls_aligner::alignment::md::nm_md_from_cigar;
use kira_ls_aligner::alignment::normalize::{left_normalize_indels, normalize_alignments};
use kira_ls_aligner::alignment::wfa::WfaAlignment;
use kira_ls_aligner::alignment::{AlignmentConfig, wfa_result_to_alignment};
use kira_ls_aligner::seq::{reverse_complement, reverse_complement_into};
use kira_ls_aligner::types::{Alignment, CigarKind, CigarOp, ReadRecord};

use super::{Oracle, Value, json};

fn ops(spec: &[(u32, CigarKind)]) -> Vec<CigarOp> {
    spec.iter().map(|&(len, op)| CigarOp { len, op }).collect()
}

fn serialize(cigar: &[CigarOp]) -> String {
    cigar.iter().map(ToString::to_string).collect()
}

fn text(bytes: &[u8]) -> &str {
    std::str::from_utf8(bytes).unwrap()
}

fn check_orientation(oracle: &mut Oracle) {
    let ascii: Vec<u8> = (0..128).collect();
    let mut scratch = Vec::new();
    for sequence in [ascii.as_slice(), b"aCrGTnN", b""] {
        let owned = reverse_complement(sequence);
        assert_eq!(reverse_complement_into(sequence, &mut scratch), owned);
        oracle.check(
            json!({"op": "reverse_complement", "query": text(sequence)}),
            json!(text(&owned)),
        );
    }
}

fn config() -> AlignmentConfig {
    AlignmentConfig {
        match_score: 2,
        mismatch: 4,
        gap_open: 6,
        gap_extend: 1,
        bandwidth: 32,
        xdrop: 20,
        clip_penalty: 5,
    }
}

fn check_endpoints(oracle: &mut Oracle) {
    use CigarKind::Match as M;

    let cigar = ops(&[(4, M)]);
    let reference = b"TTTTTTTTTTACGTA";
    for (stop, accepted) in [(14, true), (15, false)] {
        let converted = wfa_result_to_alignment(
            b"ACGT",
            reference,
            0,
            0,
            WfaAlignment {
                score: 0,
                cigar: cigar.clone(),
                text_start: 10,
                text_end: stop,
            },
            config(),
            false,
        );
        assert_eq!(converted.is_some(), accepted);
        oracle.check(
            json!({"op": "cigar_validate", "cigar": serialize(&cigar),
                "query_end": 4, "ref_start": 10, "ref_end": stop,
                "query_length": 4, "ref_length": reference.len(), "full_query": true}),
            json!(converted.is_some()),
        );
    }
    oracle.check(
        json!({"op": "cigar_replay", "cigar": "1S2M1N1D1I", "query_length": 4,
            "ref_length": 7, "ref_start": 3}),
        json!({"query_end": 4, "ref_end": 7, "columns": [
            [0, 3, "S"], [1, 3, "M"], [2, 4, "M"], [3, 5, "N"], [3, 6, "D"], [3, 7, "I"]]}),
    );
    oracle.check(
        json!({"op": "cigar_compact", "cigar": "0S1M2M0I1D2D"}),
        json!(serialize(&ops(&[(3, M), (3, CigarKind::Del)]))),
    );
}

fn check_tags(oracle: &mut Oracle) {
    use CigarKind::{Del as D, Ins as I, Match as M, Skipped as N, SoftClip as S};

    let oriented = reverse_complement(b"TCGT");
    let cases: &[(_, _, _, _, &[(u32, CigarKind)], _)] = &[
        ("", "", 0, 0, &[], (0, "0")),
        ("CCTACGT", "GGGACGT", 1, 3, &[(2, S), (4, M)], (0, "4")),
        (
            "ACGA",
            "GGACTTTGA",
            0,
            2,
            &[(2, M), (3, N), (2, M)],
            (0, "4"),
        ),
        ("na=T", "nAcT", 0, 0, &[(4, M)], (1, "4")),
        ("TTGA", "ACGT", 0, 0, &[(4, M)], (3, "0A0C1T0")),
        (
            "GAAG",
            "ATCAG",
            0,
            0,
            &[(1, I), (1, M), (2, D), (2, M)],
            (3, "1^TC2"),
        ),
        (text(&oriented), "GGACGA", 0, 2, &[(4, M)], (0, "4")),
    ];
    for &(query, reference, query_start, ref_start, runs, expected) in cases {
        let cigar = ops(runs);
        let (nm, md) = nm_md_from_cigar(
            query.as_bytes(),
            reference.as_bytes(),
            query_start,
            ref_start,
            &cigar,
        );
        assert_eq!((nm, md.as_str()), expected);
        oracle.check(
            json!({"op": "md_nm", "query": query, "reference": reference,
                "query_start": query_start, "ref_start": ref_start, "cigar": serialize(&cigar)}),
            json!({"nm": nm, "md": md}),
        );
    }
}

fn check_normalization(oracle: &mut Oracle) {
    use CigarKind::{Ins as I, Match as M, Skipped as N, SoftClip as S};

    for (query, reference, ref_start, cigar, expected) in [
        (
            "GAACATT",
            "GAATT",
            0,
            ops(&[(3, M), (2, I), (2, M)]),
            "2M2I3M",
        ),
        (
            "CCAAAAATT",
            "GGAAAATT",
            2,
            ops(&[(2, S), (4, M), (1, I), (2, M)]),
            "2S1I6M",
        ),
        ("CAAC", "GCA", 0, ops(&[(2, M), (1, I), (1, M)]), "2M1I1M"),
        (
            "TAAA",
            "TGAA",
            0,
            ops(&[(1, M), (1, N), (2, M), (1, I)]),
            "1M1N1I2M",
        ),
    ] {
        let normalized =
            left_normalize_indels(&cigar, reference.as_bytes(), ref_start, query.as_bytes());
        let actual = serialize(normalized.as_deref().unwrap_or(&cigar));
        assert_eq!(actual, expected);
        oracle.check(
            json!({"op": "normalize_indels", "query": query, "reference": reference,
                "ref_start": ref_start, "cigar": serialize(&cigar)}),
            json!(actual),
        );
    }

    let fixture = normalization_fixture();
    let alignment = replay_merged_deletions(&fixture);
    oracle.check(
        json!({"op": "normalize_indels", "query": fixture["query"], "reference": fixture["reference"],
            "ref_start": fixture["ref_start"], "cigar": fixture["original_cigar"]}),
        json!(serialize(&alignment.cigar)),
    );
    oracle.check(
        json!({"op": "md_nm", "query": fixture["original_query"], "reference": fixture["reference"],
            "ref_start": fixture["ref_start"], "cigar": serialize(&alignment.cigar)}),
        json!({"nm": alignment.nm, "md": alignment.md}),
    );
}

fn normalization_fixture() -> Value {
    serde_json::from_str(include_str!(
        "../fixtures/formal/normalization-merged-deletions.json"
    ))
    .unwrap()
}

fn replay_merged_deletions(fixture: &Value) -> Alignment {
    use CigarKind::{Del as D, Match as M};

    let query = fixture["query"].as_str().unwrap();
    let original_query = fixture["original_query"].as_str().unwrap();
    let reference = fixture["reference"].as_str().unwrap();
    let cigar = ops(&[(3, M), (2, D), (4, M), (1, D), (5, M)]);
    assert_eq!(json!(serialize(&cigar)), fixture["original_cigar"]);
    let mut read =
        ReadRecord::new_unpaired("normalization".to_owned(), query.as_bytes().to_vec(), None);
    read.original_seq = Some(original_query.as_bytes().to_vec());
    let convert = |cigar, score| {
        wfa_result_to_alignment(
            query.as_bytes(),
            reference.as_bytes(),
            0,
            0,
            WfaAlignment {
                score: 2 * query.len() as i32 - score,
                cigar,
                text_start: 0,
                text_end: reference.len(),
            },
            config(),
            false,
        )
        .unwrap()
    };
    let original_score = fixture["original_score"].as_i64().unwrap() as i32;
    let mut alignments = [vec![convert(cigar, original_score)]];
    assert_eq!(alignments[0][0].score, original_score);
    normalize_alignments(&[read], &mut alignments, |_| reference.as_bytes());
    let alignment = alignments[0].pop().unwrap();
    let normalized = serialize(&alignment.cigar);
    assert_eq!(json!(normalized), fixture["normalized_cigar"]);
    assert_eq!(
        (alignment.score, alignment.as_score),
        (original_score, original_score)
    );
    let replayed_score = fixture["replayed_score"].as_i64().unwrap() as i32;
    assert_eq!(
        convert(alignment.cigar.clone(), replayed_score).score,
        replayed_score
    );
    assert_eq!(replayed_score - original_score, config().gap_open);
    assert_eq!(json!(alignment.nm), fixture["nm"]);
    assert_eq!(json!(alignment.md), fixture["md"]);
    alignment
}

#[test]
fn merged_deletions_keep_placement_score_and_replay_retained_iupac() {
    replay_merged_deletions(&normalization_fixture());
}

pub(super) fn check(oracle: &mut Oracle) {
    check_orientation(oracle);
    check_endpoints(oracle);
    check_tags(oracle);
    check_normalization(oracle);
}
