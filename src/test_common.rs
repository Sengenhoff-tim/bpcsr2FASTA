//! Shared by the unit tests:
//! - the test fixture shared with the integration tests (`tests/common/fixture.rs`):
//!   random and hand-built graphs, their `.bpcsr` bytes and a naive reference traversal;
//! - packing letters and reading a plain output directory back.

use std::{collections::BTreeMap, fs, path::Path};

pub(crate) use crate::model::Interval;
use crate::{
    model::{ACC_BYTES, decode_accs, encode_residue, pack_codes_into},
    output::{METADATA_FILE, PEPTIDES_FILE},
};

#[path = "../tests/common/fixture.rs"]
pub(crate) mod fixture;

/// Packed residue codes of `letters`.
pub(crate) fn packed(letters: &str) -> Vec<u8> {
    let mut buf = Vec::new();
    pack_codes_into(
        &mut buf,
        letters
            .bytes()
            .map(|c| encode_residue(c).expect("a residue")),
    );
    buf
}

/// The peptides of a plain (not zipped) output directory: sequence → accession ids, as
/// `peptides.fasta` and `metadata.bin` pair them. Fails on a repeated sequence.
pub(crate) fn read_plain_output(outdir: &Path) -> BTreeMap<String, Vec<u32>> {
    let fasta = fs::read_to_string(outdir.join(PEPTIDES_FILE)).unwrap();
    let metadata = fs::read(outdir.join(METADATA_FILE)).unwrap();
    assert_eq!(metadata[0] as usize, ACC_BYTES, "id width byte");
    let ids: Vec<u32> = decode_accs(&metadata[1..]).collect();

    let mut out = BTreeMap::new();
    let mut records = fasta.split('>').filter(|r| !r.is_empty());
    for record in records.by_ref() {
        let (header, seq) = record.split_once('\n').unwrap();
        let (s, c) = header.strip_prefix("pg|").unwrap().split_once(':').unwrap();
        let (s, c): (usize, usize) = (s.parse().unwrap(), c.parse().unwrap());
        let accs = ids[s..=s + c].to_vec();
        let seq = seq.replace('\n', "");
        assert!(out.insert(seq.clone(), accs).is_none(), "{seq} twice");
    }
    out
}
