//! Shard records and shard files.

use std::fs;

use super::{ShardBuffer, ShardRecord, ShardSet, read_record, write_record};

#[test]
fn disk_buffer_roundtrip() {
    let mut buf = ShardBuffer::default();
    buf.push(b"seq1", &[1, 0, 0, 0, 2, 0, 0, 0]).unwrap();
    buf.push(&[7; 300], &[9, 9, 9, 9]).unwrap();
    assert!(
        buf.push(b"x", &[1, 2, 3]).is_err(),
        "partial id must be rejected"
    );

    let recs: Vec<_> = buf.iter().collect::<anyhow::Result<_>>().unwrap();
    assert_eq!(
        recs[0],
        ShardRecord {
            seq: b"seq1",
            accs: &[1, 0, 0, 0, 2, 0, 0, 0]
        }
    );
    assert_eq!(recs[1].seq, &[7; 300][..]);
    assert_eq!(recs.len(), 2);

    // a truncated buffer reports an error instead of silently stopping
    let bytes = buf.as_bytes()[..buf.as_bytes().len() - 1].to_vec();
    let mut truncated = ShardBuffer::default();
    truncated.read_from(&mut &bytes[..], 0).unwrap();
    let results: Vec<_> = truncated.iter().collect();
    assert_eq!(results.len(), 2);
    assert!(results[0].is_ok() && results[1].is_err());
}

#[test]
fn shard_files_carry_their_counts() {
    let tmp = tempfile::tempdir().unwrap();
    let mut set = ShardSet::new(tmp.path().join("w0"), "shard_".into(), 3, false);
    set.write(0, &[1, 2], &[0, 0, 0, 7]).unwrap();
    set.write(0, &[3], &[0, 0, 0, 8]).unwrap();
    set.write(2, &[4, 5, 6], &[]).unwrap();
    let files = set.finish().unwrap();
    assert_eq!(files.len(), 2, "no file for shard 1");
    assert_eq!((files[0].raw, files[0].records), (14 + 13, 2));
    assert_eq!((files[1].raw, files[1].records), (11, 1));
    for file in &files {
        assert_eq!(fs::metadata(&file.path).unwrap().len(), file.compressed);
        let bytes = zstd::decode_all(fs::File::open(&file.path).unwrap()).unwrap();
        assert_eq!(bytes.len() as u64, file.raw);
    }
}

#[test]
fn a_damaged_frame_fails_its_checksum() {
    let tmp = tempfile::tempdir().unwrap();
    let mut set = ShardSet::new(tmp.path().to_path_buf(), "shard_".into(), 1, false);
    for i in 0..1000u32 {
        set.write(0, &i.to_le_bytes(), &[0, 0, 0, 7]).unwrap();
    }
    let path = set.finish().unwrap().remove(0).path;
    let mut bytes = fs::read(&path).unwrap();
    assert!(zstd::decode_all(&bytes[..]).is_ok());
    // the frame's last 4 bytes are its checksum
    *bytes.last_mut().unwrap() ^= 1;
    let err = zstd::decode_all(&bytes[..]).unwrap_err().to_string();
    assert!(err.contains("checksum"), "{err}");
}

#[test]
fn records_stream_back_and_a_cut_one_is_an_error() {
    let mut bytes = Vec::new();
    write_record(&mut bytes, &[9, 9], &[0, 0, 0, 1, 0, 0, 0, 2]).unwrap();
    write_record(&mut bytes, &[5], &[]).unwrap();
    let (mut reader, mut scratch) = (&bytes[..], Vec::new());
    let first = read_record(&mut reader, &mut scratch).unwrap().unwrap();
    assert_eq!((first.seq, first.accs.len()), (&[9u8, 9][..], 8));
    let second = read_record(&mut reader, &mut scratch).unwrap().unwrap();
    assert_eq!((second.seq, second.accs), (&[5u8][..], &[][..]));
    assert!(read_record(&mut reader, &mut scratch).unwrap().is_none());

    for cut in [3, 12] {
        let err = read_record(&mut &bytes[..cut], &mut scratch)
            .unwrap_err()
            .to_string();
        assert!(err.contains("truncated"), "{cut}: {err}");
    }
}
