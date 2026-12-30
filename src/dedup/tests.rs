//! A writer's partition over passes: complete entries to the output, the rest to the
//! pass' spill files.

use std::{fs, path::Path};

use tempfile::tempdir;

use super::{Partition, PartitionReport, ShardBuffer, Spiller, TableConfig};
use crate::{model::unpack_into, output::OutputBatch, test_common::packed};

/// Distinct, well spread hashes.
fn hash(i: u64) -> u64 {
    (i + 1).wrapping_mul(0x9e37_79b9_7f4a_7c15)
}

fn letters(i: u64) -> String {
    format!("{i:0>4}")
        .bytes()
        .map(|d| b"ACDEFGHIKL"[(d - b'0') as usize] as char)
        .collect()
}

/// Inserts sequences `range` (each with accession 1 and, for even ones, 2 as well), then
/// finishes the pass. Returns the report and the sequences sent to the output.
fn pass(p: &mut Partition, range: std::ops::Range<u64>) -> (PartitionReport, Vec<String>) {
    for i in range {
        let seq = packed(&letters(i));
        p.insert(hash(i), &seq, 1).unwrap();
        if i % 2 == 0 {
            p.insert(hash(i), &seq, 2).unwrap();
        }
    }
    let mut emitted = Vec::new();
    let report = p
        .finish_pass(|batch: OutputBatch| {
            let mut buf = Vec::new();
            for (seq, _) in batch.iter() {
                unpack_into(&mut buf, seq.iter().copied());
                emitted.push(String::from_utf8(buf.clone()).unwrap());
            }
            Ok(())
        })
        .unwrap();
    emitted.sort();
    (report, emitted)
}

/// Records in the spill files under `dir`.
fn spilled_records(dir: &Path) -> usize {
    if !dir.exists() {
        return 0;
    }
    let mut buf = ShardBuffer::default();
    let mut n = 0;
    for shard in fs::read_dir(dir).unwrap() {
        let file = fs::File::open(shard.unwrap().path()).unwrap();
        buf.read_from(&mut zstd::stream::read::Decoder::new(file).unwrap(), 0)
            .unwrap();
        n += buf.iter().map(Result::unwrap).count();
    }
    n
}

#[test]
fn without_pressure_everything_goes_to_the_output() {
    let tmp = tempdir().unwrap();
    let table = TableConfig {
        n_buckets: 64,
        bucket_size: 16,
        heap_budget: 1 << 20,
    };
    let mut p = Partition::new(0, table, tmp.path(), 4);
    let (report, emitted) = pass(&mut p, 0..100);
    assert!(report.spilled.is_empty());
    assert_eq!(report.direct, 100);
    assert_eq!((report.stats.inserted, report.stats.hits), (100, 50));
    assert_eq!(report.stats.evicted, 0);
    assert_eq!(emitted, (0..100).map(letters).collect::<Vec<_>>());
    assert_eq!(
        fs::read_dir(tmp.path()).unwrap().count(),
        0,
        "no spill files"
    );
}

#[test]
fn evicting_buckets_go_to_the_spill_files_of_the_pass() {
    let tmp = tempdir().unwrap();
    // one bucket of two entries: every third sequence evicts
    let table = TableConfig {
        n_buckets: 1,
        bucket_size: 2,
        heap_budget: 1 << 20,
    };
    let mut p = Partition::new(3, table, tmp.path(), 2);
    let (report, emitted) = pass(&mut p, 0..10);
    assert_eq!(report.spilled.len(), 1, "one bucket, so one shard");
    assert_eq!(report.spilled.iter().map(|f| f.records).sum::<u64>(), 10);
    assert_eq!(
        report.direct, 0,
        "the only bucket evicted, so nothing is complete"
    );
    assert!(emitted.is_empty());
    assert_eq!(report.stats.evicted, 8);
    // evicted entries plus the two drained at the end: every sequence once
    let dir = Spiller::pass_dir(tmp.path(), 0).join("w3");
    assert_eq!(spilled_records(&dir), 10);

    // the next pass counts only its own inserts and writes its own directory
    let (report, _) = pass(&mut p, 10..13);
    assert_eq!(report.stats.inserted, 3);
    assert_eq!(report.stats.evicted, 1);
    assert_eq!(
        spilled_records(&Spiller::pass_dir(tmp.path(), 1).join("w3")),
        3
    );
    assert_eq!(spilled_records(&dir), 10, "pass 0 untouched");
}

#[test]
fn a_spiller_without_writes_creates_nothing() {
    let tmp = tempdir().unwrap();
    let mut spiller = Spiller::new(tmp.path(), 0, 8);
    assert!(spiller.finish_pass().unwrap().is_empty());
    assert!(
        spiller.finish_pass().unwrap().is_empty(),
        "nor in the next pass"
    );
    assert_eq!(fs::read_dir(tmp.path()).unwrap().count(), 0);
}
