#![cfg(feature = "kref")]

use kira_reference::{BuildOptions, ReferenceBuilder};
use std::fs;

#[test]
fn kref_reads_fasta_in_original_contig_order_and_with_aligner_normalization() {
    let root = tempfile::tempdir().unwrap();
    let fasta = root.path().join("reference.fa");
    let path = root.path().join("reference.kref");
    let data = b">z note\naCR-\n>a\nYtCG\n";
    fs::write(&fasta, data).unwrap();
    let mut builder = ReferenceBuilder::new(BuildOptions::default()).unwrap();
    builder.add_fasta(&data[..]).unwrap();
    builder.finish(&path).unwrap();
    let references = [fasta, path].map(|path| kira_ls_aligner::io::read_reference(&path).unwrap());
    for reference in references {
        let mut rows = reference.sequences.iter();
        let first = rows.next().unwrap();
        assert_eq!((&first.name[..], first.bases(None)), ("z", &b"ACRN"[..]));
        let second = rows.next().unwrap();
        assert_eq!((&second.name[..], second.bases(None)), ("a", &b"YTCG"[..]));
        assert!(rows.next().is_none());
    }
}
