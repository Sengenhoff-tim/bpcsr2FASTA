//! Record formats: accession ids, worker batches, shard records, output batches.

use std::{fs, io::Read};

use flate2::{bufread::GzDecoder, read::MultiGzDecoder};
use tempfile::tempdir;

use crate::deduplicate_output::{
    FormattedBatch, METADATA_FILE, OutputSink, PEPTIDES_FILE, output_path, push_decimal,
};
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
    let (fasta, meta) = write_out_of_order_to(batches, send_order, false);
    (String::from_utf8(fasta).unwrap(), meta)
}

/// Like `write_out_of_order`; returns the raw file bytes (gzip with `zip`).
fn write_out_of_order_to(
    batches: Vec<OutputBatch>,
    send_order: &[usize],
    zip: bool,
) -> (Vec<u8>, Vec<u8>) {
    let dir = tempdir().unwrap();
    let sink = OutputSink::spawn(dir.path(), zip.then_some(3)).unwrap();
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
    let read = |name| fs::read(output_path(dir.path(), name, zip)).unwrap();
    (read(PEPTIDES_FILE), read(METADATA_FILE))
}

fn gunzip_all(bytes: &[u8]) -> Vec<u8> {
    let mut out = Vec::new();
    MultiGzDecoder::new(bytes).read_to_end(&mut out).unwrap();
    out
}

/// Number of gzip members in `bytes`.
fn gzip_members(mut bytes: &[u8]) -> usize {
    let mut n = 0;
    while !bytes.is_empty() {
        let mut dec = GzDecoder::new(bytes);
        std::io::copy(&mut dec, &mut std::io::sink()).unwrap();
        bytes = dec.into_inner();
        n += 1;
    }
    n
}

fn batches_for_zip() -> Vec<OutputBatch> {
    (0..5u32)
        .map(|b| {
            let mut batch = OutputBatch::default();
            for p in 0..50u32 {
                let seq: Vec<u8> = b"ACDEFGHIKLMNPQRSTVWY"
                    .iter()
                    .cycle()
                    .skip((b * 7 + p) as usize)
                    .take(5 + p as usize * 3)
                    .copied()
                    .collect();
                batch.push(&packed(&seq), &ids(&[b * 100 + p, 7]));
            }
            batch
        })
        .collect()
}

#[test]
fn zip_output_is_the_plain_output_in_one_gzip_member_per_batch() {
    let order = [3, 0, 4, 2, 1];
    let (fasta, meta) = write_out_of_order_to(batches_for_zip(), &order, false);
    let (fasta_gz, meta_gz) = write_out_of_order_to(batches_for_zip(), &order, true);

    assert_eq!(gunzip_all(&fasta_gz), fasta);
    assert_eq!(gunzip_all(&meta_gz), meta);
    // compressed by the senders, one member each; metadata has the width byte in front
    assert_eq!(gzip_members(&fasta_gz), 5);
    assert_eq!(gzip_members(&meta_gz), 6);
    assert!(fasta_gz.len() < fasta.len() / 2);
}

#[test]
fn empty_zip_output_is_valid_gzip() {
    let (fasta_gz, meta_gz) = write_out_of_order_to(Vec::new(), &[], true);
    assert!(!fasta_gz.is_empty());
    assert!(gunzip_all(&fasta_gz).is_empty());
    assert_eq!(gunzip_all(&meta_gz), [ACC_BYTES as u8]);
    // the system tool agrees, if there is one
    let dir = tempdir().unwrap();
    let file = dir.path().join("peptides.fasta.gz");
    fs::write(&file, &fasta_gz).unwrap();
    if let Ok(out) = std::process::Command::new("gzip")
        .arg("-t")
        .arg(&file)
        .output()
    {
        assert!(
            out.status.success(),
            "{}",
            String::from_utf8_lossy(&out.stderr)
        );
    }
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
