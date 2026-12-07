//! Record formats: accession ids, worker batches, shard records, output batches.

use std::fs;

use tempfile::tempdir;

use crate::deduplicate_output::{FormattedBatch, OutputSink, push_decimal};
use crate::process_graphs::utilities::{encode_residue, pack_codes_into};
use crate::shared::{
    ACC_BYTES, DiskBuffer, DiskRecord, MemBuffer, MemRecord, OutputBatch, decode_accs, dedup_accs,
    encode_acc,
};

#[test]
fn accession_ids_roundtrip() {
    let ids = [0, 1, 1 << 24, u32::MAX];
    let bytes: Vec<u8> = ids.iter().flat_map(|&id| encode_acc(id)).collect();
    assert_eq!(bytes.len(), ids.len() * ACC_BYTES);
    assert_eq!(decode_accs(&bytes).collect::<Vec<_>>(), ids);
}

#[test]
fn accession_lists_are_deduplicated() {
    let ids = [200u32, 2, 200, 1 << 20, 2, 0];
    let mut bytes: Vec<u8> = ids.iter().flat_map(|&id| encode_acc(id)).collect();
    dedup_accs(&mut bytes);
    assert_eq!(
        decode_accs(&bytes).collect::<Vec<_>>(),
        [0, 2, 200, 1 << 20]
    );
}

#[test]
fn mem_buffer_roundtrip() {
    let mut buf = MemBuffer::with_capacity(1024);
    buf.push(1, 10, b"abc");
    buf.push(2, 20, b"");
    buf.push(3, 30, b"defgh");
    let recs: Vec<_> = buf.iter().collect();
    assert_eq!(
        recs,
        [
            MemRecord {
                hash: 1,
                acc: 10,
                seq: b"abc"
            },
            MemRecord {
                hash: 2,
                acc: 20,
                seq: b""
            },
            MemRecord {
                hash: 3,
                acc: 30,
                seq: b"defgh"
            },
        ]
    );
    assert_eq!(buf.len(), 3);
    assert!(buf.byte_len() >= 8);
    buf.clear();
    assert!(buf.is_empty());
}

#[test]
fn disk_buffer_roundtrip() {
    let mut buf = DiskBuffer::default();
    buf.push(b"seq1", &[1, 0, 0, 0, 2, 0, 0, 0]).unwrap();
    buf.push(&[7; 300], &[9, 9, 9, 9]).unwrap();
    assert!(
        buf.push(b"x", &[1, 2, 3]).is_err(),
        "partial id must be rejected"
    );

    let recs: Vec<_> = buf.iter().collect::<anyhow::Result<_>>().unwrap();
    assert_eq!(
        recs[0],
        DiskRecord {
            seq: b"seq1",
            accs: &[1, 0, 0, 0, 2, 0, 0, 0]
        }
    );
    assert_eq!(recs[1].seq, &[7; 300][..]);
    assert_eq!(recs.len(), 2);

    // a truncated buffer reports an error instead of silently stopping
    let bytes = buf.as_bytes()[..buf.len() - 1].to_vec();
    let mut truncated = DiskBuffer::default();
    truncated.read_from(&mut &bytes[..]).unwrap();
    let results: Vec<_> = truncated.iter().collect();
    assert_eq!(results.len(), 2);
    assert!(results[0].is_ok() && results[1].is_err());
}

fn packed(seq: &[u8]) -> Vec<u8> {
    let mut buf = Vec::new();
    pack_codes_into(&mut buf, seq.iter().map(|&c| encode_residue(c).unwrap()));
    buf
}

fn ids(list: &[u32]) -> Vec<u8> {
    list.iter().flat_map(|&id| encode_acc(id)).collect()
}

#[test]
fn output_batch_roundtrip() {
    let mut out = OutputBatch::default();
    out.push(b"ab", &ids(&[1]));
    out.push(b"cde", &ids(&[2, 3]));
    let items: Vec<_> = out.iter().collect();
    assert_eq!(
        items,
        [
            (&b"ab"[..], &ids(&[1])[..]),
            (&b"cde"[..], &ids(&[2, 3])[..])
        ]
    );
    assert_eq!(out.len(), 2);
    assert_eq!(out.into_accs(), ids(&[1, 2, 3]));
}

/// Sends batches to a real output sink, in an order other than their id reservation,
/// and returns (peptides.fasta, metadata.bin).
fn write_out_of_order(batches: Vec<OutputBatch>, send_order: &[usize]) -> (String, Vec<u8>) {
    let dir = tempdir().unwrap();
    let sink = OutputSink::spawn(dir.path(), false).unwrap();
    let sender = sink.sender();
    // ids are reserved in batch order...
    let mut formatted: Vec<Option<FormattedBatch>> = batches
        .into_iter()
        .map(|b| Some(sender.format(b).unwrap()))
        .collect();
    // ...but sent in another
    for &i in send_order {
        sender.send_formatted(formatted[i].take().unwrap()).unwrap();
    }
    drop(sender);
    sink.finish().unwrap();
    (
        fs::read_to_string(dir.path().join("peptides.fasta")).unwrap(),
        fs::read(dir.path().join("metadata.bin")).unwrap(),
    )
}

#[test]
fn formatted_batches_keep_headers_and_metadata_in_step() {
    let long: Vec<u8> = b"ACDEFGHIKLMNPQRSTVWY".repeat(7); // 140 residues
    let mut first = OutputBatch::default();
    first.push(&packed(b"PEPTIDE"), &ids(&[10]));
    first.push(&packed(&long), &ids(&[11, 12]));
    let mut second = OutputBatch::default();
    second.push(&packed(&long[..60]), &ids(&[13]));
    let mut third = OutputBatch::default();
    third.push(&packed(b"KR"), &ids(&[14, 15, 16]));

    let (fasta, meta) = write_out_of_order(vec![first, second, third], &[2, 0, 1]);

    // metadata in id order whatever the arrival order
    assert_eq!(meta[0] as usize, ACC_BYTES);
    assert_eq!(
        decode_accs(&meta[1..]).collect::<Vec<_>>(),
        [10, 11, 12, 13, 14, 15, 16]
    );
    // fasta records in id order as well, each header pointing at its own ids
    let long = String::from_utf8(long).unwrap();
    let expected = [
        ">pg|0:0\nPEPTIDE\n".to_string(),
        format!(
            ">pg|1:1\n{}\n{}\n{}\n",
            &long[..60],
            &long[60..120],
            &long[120..]
        ),
        format!(">pg|3:0\n{}\n", &long[..60]),
        ">pg|4:2\nKR\n".to_string(),
    ]
    .concat();
    assert_eq!(fasta, expected);
}

#[test]
fn decimal_matches_format() {
    let mut values = vec![
        0,
        1,
        9,
        10,
        11,
        99,
        100,
        101,
        999,
        1000,
        u64::MAX,
        u64::MAX - 1,
    ];
    values.extend((0..20).map(|e| 10u64.pow(e)));
    values.extend((1..20).map(|e| 10u64.pow(e) - 1));
    for v in values {
        let mut buf = b"x".to_vec();
        push_decimal(&mut buf, v);
        assert_eq!(buf, format!("x{v}").into_bytes(), "{v}");
    }
}
