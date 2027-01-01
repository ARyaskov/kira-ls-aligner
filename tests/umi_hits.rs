//! Public CLI regression on two STARsolo-labeled PBMC hit groups.
mod common;
use common::{BIN, mem_args, run_bin};
use kira_bam::io::BamReader;
use noodles_sam::alignment::{RecordBuf, record::data::field::Tag};
use std::{path::Path, process::Command};

#[test]
fn pbmc_complete_hits_preserve_barcodes_and_all_loci() -> anyhow::Result<()> {
    let dir = tempfile::tempdir()?;
    let input = Path::new("tests/fixtures/pbmc_hits");
    let reference = dir.path().join("ref.fa");
    std::fs::copy(input.join("pbmc.fa"), &reference)?;
    let reads = input.join("pbmc.fq");
    let expected = [
        ("TTGTTCACACTTGTGA", "ATATCACTTTCA", "FFFFFF:FFF:F", [1, 2]),
        ("TAGTGCACAGAGGAAA", "GGTAATTCATCT", "FFFFFFFFFFFF", [0, 3]),
    ];
    for format in ["sam", "bam", "sorted-bam", "cram", "sorted-cram"] {
        let out = dir
            .path()
            .join(format!("hits.{}", format.trim_start_matches("sorted-")));
        run_bin(&mem_args(
            &reference,
            &[&reads],
            &out,
            &[
                "-t",
                "2",
                "-x",
                "splice",
                "--complete-hits",
                "-C",
                "--emit",
                format,
            ],
        ));
        let mut reader = BamReader::open_with_reference(&out, Some(&reference))?;
        let mut record = RecordBuf::default();
        let mut hits = [Vec::new(), Vec::new()];
        while reader.read_record_buf(&mut record)? {
            let i = match record.name().unwrap().as_ref() as &[u8] {
                b"pbmc1" => 0,
                b"pbmc2" => 1,
                _ => panic!("unknown read"),
            };
            let (cb, umi, uy, _) = expected[i];
            for (tag, value) in [
                (*b"CB", cb),
                (*b"CR", cb),
                (*b"UR", umi),
                (*b"RX", umi),
                (*b"UY", uy),
            ] {
                assert_eq!(
                    record.data().get(&Tag::from(tag)),
                    Some(
                        &noodles_sam::alignment::record_buf::data::field::Value::String(
                            value.into()
                        )
                    ),
                    "{format}"
                );
            }
            let int = |tag| record.data().get(&tag).and_then(|v| v.as_int()).unwrap();
            assert_eq!(int(Tag::ALIGNMENT_HIT_COUNT), 2);
            assert_eq!(
                int(Tag::HIT_INDEX),
                1 + i64::from(record.flags().is_secondary())
            );
            assert!(!record.flags().is_supplementary());
            assert_eq!(record.alignment_start().unwrap().get(), 81);
            let rid = record.reference_sequence_id().unwrap();
            assert_eq!(
                record.flags().is_reverse_complemented(),
                matches!(rid, 0 | 2)
            );
            hits[i].push((rid, int(Tag::HIT_INDEX)));
        }
        for (i, group) in hits.iter_mut().enumerate() {
            group.sort_unstable();
            assert_eq!(
                group.iter().map(|x| x.0).collect::<Vec<_>>(),
                expected[i].3,
                "{format}"
            );
            assert_ne!(group[0].1, group[1].1);
        }
    }
    Ok(())
}

#[test]
fn incomplete_or_relabelled_groups_are_rejected() {
    let dir = tempfile::tempdir().unwrap();
    let input = Path::new("tests/fixtures/pbmc_hits");
    for conflict in [&["--max-alignments", "1"][..], &["-M"], &["--emit", "paf"]] {
        let out = dir.path().join("invalid.sam");
        let args = mem_args(
            &input.join("pbmc.fa"),
            &[&input.join("pbmc.fq")],
            &out,
            &["--complete-hits"],
        );
        let result = Command::new(BIN)
            .args(args)
            .args(conflict)
            .output()
            .unwrap();
        assert!(!result.status.success());
        assert!(String::from_utf8_lossy(&result.stderr).contains("--complete-hits"));
        assert!(!out.exists());
    }
}
