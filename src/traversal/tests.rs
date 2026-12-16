//! Worker batches.

use super::{WorkerBatch, WorkerRecord};

#[test]
fn mem_buffer_roundtrip() {
    let mut buf = WorkerBatch::with_capacity(1024);
    buf.push(1, 10, b"abc");
    buf.push(2, 20, b"");
    buf.push(3, 30, b"defgh");
    let recs: Vec<_> = buf.iter().collect();
    assert_eq!(
        recs,
        [
            WorkerRecord {
                hash: 1,
                acc: 10,
                seq: b"abc"
            },
            WorkerRecord {
                hash: 2,
                acc: 20,
                seq: b""
            },
            WorkerRecord {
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
