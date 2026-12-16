//! The final dedup of the spill files: one shard file at a time, and all of them.

use std::{
    collections::BTreeMap,
    fs,
    path::{Path, PathBuf},
};

use smallvec::SmallVec;
use tempfile::tempdir;

use super::{dedup_spilled, group::group_shard, spill_need};
use crate::{
    config::defaults::{EXPANSION_ESTIMATE, OUTPUT_BATCH_BYTES},
    dedup::{Entry, ShardBuffer, Spiller},
    model::{decode_accs, encode_acc, unpack_into},
    output::{OutputBatch, OutputSink},
    test_common::{packed, read_plain_output},
};

fn entry(letters: &str, accs: &[u32]) -> Entry {
    Entry {
        seq: SmallVec::from_slice(&packed(letters)),
        accs: accs.iter().flat_map(|&a| encode_acc(a)).collect(),
    }
}

/// Writes `entries` (bucket, entry) as spill files of writer `writer` in pass 0 under
/// `tmp`, with `n_shards` shards; returns the pass directory.
fn spill(tmp: &Path, writer: usize, n_shards: usize, entries: &[(usize, Entry)]) -> PathBuf {
    let mut spiller = Spiller::new(tmp, writer, n_shards);
    for (bucket, e) in entries {
        spiller.write(*bucket, e).unwrap();
    }
    assert!(spiller.finish_pass().unwrap());
    Spiller::pass_dir(tmp, 0)
}

fn shard_paths(dir: &Path) -> Vec<PathBuf> {
    let mut out = Vec::new();
    for w in fs::read_dir(dir).unwrap() {
        let w = w.unwrap().path();
        if w.is_dir() {
            out.extend(fs::read_dir(w).unwrap().map(|s| s.unwrap().path()));
        }
    }
    out.sort();
    out
}

/// Every peptide `group_shard` emits for `path`: letters → accession ids, plus the batches.
fn group(path: &Path) -> (BTreeMap<String, Vec<u32>>, Vec<OutputBatch>) {
    let mut batches = Vec::new();
    group_shard(path, &mut ShardBuffer::default(), |b| {
        batches.push(b);
        Ok(())
    })
    .unwrap();
    let mut peptides = BTreeMap::new();
    let mut letters = Vec::new();
    for batch in &batches {
        for (seq, accs) in batch.iter() {
            unpack_into(&mut letters, seq.iter().copied());
            let name = String::from_utf8(letters.clone()).unwrap();
            assert!(peptides.insert(name, decode_accs(accs).collect()).is_none());
        }
    }
    (peptides, batches)
}

#[test]
fn copies_of_a_sequence_merge_into_one_entry() {
    let tmp = tempdir().unwrap();
    // one shard: an evicted copy and a later copy share accession 2
    let dir = spill(
        tmp.path(),
        0,
        1,
        &[
            (0, entry("PEPTIDE", &[7, 2])),
            (0, entry("ACDK", &[3])),
            (0, entry("PEPTIDE", &[2, 5])),
        ],
    );
    let (peptides, _) = group(&shard_paths(&dir)[0]);
    assert_eq!(
        peptides,
        BTreeMap::from([
            ("ACDK".to_string(), vec![3]),
            ("PEPTIDE".to_string(), vec![2, 5, 7]),
        ])
    );
}

#[test]
fn group_shard_emits_bounded_batches() {
    let tmp = tempdir().unwrap();
    // ~1.5 MiB of distinct sequences, so more than one output batch
    let entries: Vec<_> = (0..6000)
        .map(|i| {
            let letters: String = format!("{i:0>6}")
                .bytes()
                .map(|d| b"ACDEFGHIKL"[(d - b'0') as usize] as char)
                .cycle()
                .take(400)
                .collect();
            (0, entry(&letters, &[i]))
        })
        .collect();
    let dir = spill(tmp.path(), 0, 1, &entries);
    let (peptides, batches) = group(&shard_paths(&dir)[0]);
    assert_eq!(peptides.len(), entries.len());
    assert!(batches.len() >= 2, "{} batches", batches.len());
    // a batch is sent once it reaches the limit, so it exceeds it by one peptide at most
    for b in &batches {
        assert!(b.byte_len() < OUTPUT_BATCH_BYTES + 1024, "{}", b.byte_len());
    }
}

#[test]
fn a_truncated_shard_names_its_file() {
    let tmp = tempdir().unwrap();
    let path = tmp.path().join("shard_0.zst");
    // a record header cut after 5 of its 8 bytes
    fs::write(&path, zstd::encode_all(&[3u8, 0, 0, 0, 1][..], 1).unwrap()).unwrap();
    let err = format!(
        "{:#}",
        group_shard(&path, &mut ShardBuffer::default(), |_| Ok(())).unwrap_err()
    );
    assert!(
        err.contains("shard_0.zst") && err.contains("truncated"),
        "{err}"
    );
}

#[test]
fn spill_need_counts_shard_files_only() {
    let tmp = tempdir().unwrap();
    let dir = spill(
        tmp.path(),
        0,
        4,
        &[
            (0, entry("ACDK", &[1])),
            (1, entry("EFGH", &[2])),
            (3, entry("KLMN", &[3])),
        ],
    );
    let shards: u64 = shard_paths(&dir)
        .iter()
        .map(|p| fs::metadata(p).unwrap().len())
        .sum();
    // neither a stray file in a writer directory nor one beside them counts
    fs::write(dir.join("w0").join("notes.txt"), [0u8; 4096]).unwrap();
    fs::write(dir.join("stray.zst"), [0u8; 4096]).unwrap();
    assert_eq!(spill_need(&[dir]).unwrap(), shards * EXPANSION_ESTIMATE);
}

#[test]
fn dedup_spilled_merges_every_pass_and_removes_the_shards() {
    let tmp = tempdir().unwrap();
    let pass0 = spill(
        &tmp.path().join("a"),
        0,
        2,
        &[
            (0, entry("ACDK", &[1])),
            (1, entry("EFGH", &[2])),
            (0, entry("ACDK", &[4])),
        ],
    );
    // a second writer of the same pass
    spill(&tmp.path().join("a"), 1, 2, &[(1, entry("KLMN", &[3]))]);
    let pass1 = spill(&tmp.path().join("b"), 0, 2, &[(0, entry("PQRS", &[5, 1]))]);

    let outdir = tmp.path().join("out");
    let sink = OutputSink::spawn(&outdir, None).unwrap();
    // 0 threads still runs one worker
    dedup_spilled(&[pass0.clone(), pass1.clone()], 0, 1 << 30, sink.sender()).unwrap();
    let stats = sink.finish().unwrap();

    let peptides = read_plain_output(&outdir);
    assert_eq!(
        peptides,
        BTreeMap::from([
            ("ACDK".to_string(), vec![1, 4]),
            ("EFGH".to_string(), vec![2]),
            ("KLMN".to_string(), vec![3]),
            ("PQRS".to_string(), vec![1, 5]),
        ])
    );
    assert_eq!((stats.peptides, stats.accessions), (4, 6));
    assert!(shard_paths(&pass0).is_empty() && shard_paths(&pass1).is_empty());
}

#[test]
fn dedup_spilled_refuses_a_shard_larger_than_the_budget() {
    let tmp = tempdir().unwrap();
    let dir = spill(tmp.path(), 0, 1, &[(0, entry("ACDEFGHIK", &[1]))]);
    let sink = OutputSink::spawn(&tmp.path().join("out"), None).unwrap();
    let err = dedup_spilled(std::slice::from_ref(&dir), 4, 1, sink.sender())
        .unwrap_err()
        .to_string();
    assert!(err.contains("raise --memory"), "{err}");
    assert_eq!(shard_paths(&dir).len(), 1, "nothing removed");
    sink.finish().unwrap();
}

#[test]
fn dedup_spilled_without_shard_files_emits_nothing() {
    let tmp = tempdir().unwrap();
    let empty = tmp.path().join("p0");
    fs::create_dir(&empty).unwrap();
    let outdir = tmp.path().join("out");
    let sink = OutputSink::spawn(&outdir, None).unwrap();
    dedup_spilled(&[empty], 4, 1 << 20, sink.sender()).unwrap();
    assert_eq!(sink.finish().unwrap().peptides, 0);
    assert!(read_plain_output(&outdir).is_empty());
}
