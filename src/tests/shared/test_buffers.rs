//! Record formats: accession ids, worker batches, shard records, output batches.

use crate::deduplicate_output::push_decimal;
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

#[test]
fn output_batch_holds_wrapped_fasta_lines() {
    let long: Vec<u8> = b"ACDEFGHIKLMNPQRSTVWY".repeat(7); // 140 residues
    let mut out = OutputBatch::default();
    out.push(&packed(b"PEPTIDE"), &[1]);
    out.push(&packed(&long), &[2, 3]);
    out.push(&packed(&long[..60]), &[]);

    let wrapped = [
        &long[..60],
        b"\n",
        &long[60..120],
        b"\n",
        &long[120..],
        b"\n",
    ]
    .concat();
    let exact = [&long[..60], b"\n"].concat();
    let items: Vec<_> = out.iter().collect();
    assert_eq!(
        items,
        [
            (&b"PEPTIDE\n"[..], &[1u8][..]),
            (&wrapped[..], &[2, 3][..]),
            (&exact[..], &[][..])
        ]
    );
    assert_eq!(out.len(), 3);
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
