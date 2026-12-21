//! The final dedup of the spill files: one shard file at a time, and all of them.

use std::{
    collections::BTreeMap,
    fs,
    path::{Path, PathBuf},
};

use smallvec::SmallVec;
use tempfile::tempdir;
use xxhash_rust::xxh64::xxh64;

use super::{
    dedup_spilled,
    group::{GroupBuffers, group_shard, group_shard_by, merge_need},
    is_corrupt_spill,
    shards::split_oversized,
    spill_need,
    split::{part_of, split_file},
};
use crate::{
    config::defaults::{MERGE_INDEX_BYTES, OUTPUT_BATCH_BYTES, SEED, SPILL_BUFFER_BYTES},
    dedup::{Entry, ShardFile, Spiller},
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
/// `tmp`, with `n_shards` shards; returns the files written.
fn spill(tmp: &Path, writer: usize, n_shards: usize, entries: &[(usize, Entry)]) -> Vec<ShardFile> {
    let mut spiller = Spiller::new(tmp, writer, n_shards);
    for (bucket, e) in entries {
        spiller.write(*bucket, e).unwrap();
    }
    let files = spiller.finish_pass().unwrap();
    assert!(!files.is_empty());
    files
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

/// Every peptide `group_shard` emits for `file`: letters → accession ids, plus the batches.
fn group(file: &ShardFile) -> (BTreeMap<String, Vec<u32>>, Vec<OutputBatch>) {
    collect(|emit| group_shard(file, &mut GroupBuffers::default(), emit))
}

/// [`group`] with `hash` as the sort index's sequence hash.
fn group_by(
    file: &ShardFile,
    hash: impl Fn(&[u8]) -> u64,
) -> (BTreeMap<String, Vec<u32>>, Vec<OutputBatch>) {
    collect(|emit| group_shard_by(file, &mut GroupBuffers::default(), hash, emit))
}

/// The batches `run` emits, and their peptides. Fails on a sequence emitted twice.
fn collect(
    run: impl FnOnce(&mut dyn FnMut(OutputBatch) -> anyhow::Result<()>) -> anyhow::Result<()>,
) -> (BTreeMap<String, Vec<u32>>, Vec<OutputBatch>) {
    let mut batches = Vec::new();
    run(&mut |b| {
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
            let accs = decode_accs(accs).collect();
            assert!(
                peptides.insert(name, accs).is_none(),
                "sequence emitted twice"
            );
        }
    }
    (peptides, batches)
}

#[test]
fn copies_of_a_sequence_merge_into_one_entry() {
    let tmp = tempdir().unwrap();
    // one shard: an evicted copy and a later copy share accession 2
    let files = spill(
        tmp.path(),
        0,
        1,
        &[
            (0, entry("PEPTIDE", &[7, 2])),
            (0, entry("ACDK", &[3])),
            (0, entry("PEPTIDE", &[2, 5])),
        ],
    );
    let (peptides, _) = group(&files[0]);
    assert_eq!(
        peptides,
        BTreeMap::from([
            ("ACDK".to_string(), vec![3]),
            ("PEPTIDE".to_string(), vec![2, 5, 7]),
        ])
    );
}

/// Sequences whose sort-index hashes collide are still told apart by their bytes: each is
/// written once with all of its accessions, whatever the hash. The copies are interleaved
/// (every sequence once, then again, then again), so grouping by hash alone, or a sort
/// without the byte tie-break, would split them and write sequences twice.
#[test]
fn sequences_with_colliding_hashes_are_grouped_apart() {
    let tmp = tempdir().unwrap();
    let mut entries = Vec::new();
    let mut expected = BTreeMap::new();
    for copy in 0..3u32 {
        for i in 0..200u32 {
            let id = 3 * i + copy;
            entries.push((0, entry(&name(i), &[id])));
            expected.entry(name(i)).or_insert_with(Vec::new).push(id);
        }
    }
    let file = spill(tmp.path(), 0, 1, &entries).remove(0);

    type Hash = fn(&[u8]) -> u64;
    let hashes: [(&str, Hash); 4] = [
        ("one value for all", |_| 7),
        ("two values", |seq| xxh64(seq, SEED) & 1),
        ("16 values", |seq| xxh64(seq, SEED) >> 60),
        ("xxh64", |seq| xxh64(seq, SEED)),
    ];
    for (label, hash) in hashes {
        let (peptides, _) = group_by(&file, hash);
        assert_eq!(peptides, expected, "{label}");
    }
    // the hash the merge uses
    assert_eq!(group(&file).0, expected);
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
    let files = spill(tmp.path(), 0, 1, &entries);
    let (peptides, batches) = group(&files[0]);
    assert_eq!(peptides.len(), entries.len());
    assert!(batches.len() >= 2, "{} batches", batches.len());
    // a batch is sent once it reaches the limit, so it exceeds it by one peptide at most
    for b in &batches {
        assert!(b.byte_len() < OUTPUT_BATCH_BYTES + 1024, "{}", b.byte_len());
    }
}

/// Spill data that is not what its writer wrote is refused by both readers (grouping and
/// splitting) with the file and the reason, and marked as corrupt, so the run keeps its
/// staging directory: a flipped byte (zstd checksum), a cut record, missing data.
#[test]
fn corrupt_spill_files_are_named_and_marked() {
    type Spoil = fn(&mut Vec<u8>, &mut ShardFile);
    let flip: Spoil = |bytes, _| {
        let at = bytes.len() / 2;
        bytes[at] ^= 0x40;
    };
    let cases: [(&str, Spoil, &str); 6] = [
        ("flipped byte", flip, "checksum"),
        // a valid frame whose record ends inside its header; the counts agree with it
        (
            "cut record",
            |bytes, file| {
                *bytes = zstd::encode_all(&[3u8, 0, 0, 0, 1][..], 1).unwrap();
                (file.raw, file.records) = (5, 1);
            },
            "(truncated)",
        ),
        (
            "missing bytes",
            |_, file| file.raw += 15,
            "its writer wrote",
        ),
        (
            "missing records",
            |_, file| file.records += 1,
            "its writer wrote",
        ),
        // the reader that splits a file record by record
        ("flipped byte (split)", flip, "checksum"),
        (
            "missing records (split)",
            |_, file| file.records += 1,
            "its writer wrote",
        ),
    ];
    for (name, spoil, reason) in cases {
        let tmp = tempdir().unwrap();
        let entries: Vec<_> = (0..2000).map(|i| (0, entry("PEPTIDEK", &[i]))).collect();
        let mut file = spill(tmp.path(), 0, 1, &entries).remove(0);
        let mut bytes = fs::read(&file.path).unwrap();
        spoil(&mut bytes, &mut file);
        fs::write(&file.path, &bytes).unwrap();

        let err = if name.ends_with("(split)") {
            split_file(&file, 2, 0).unwrap_err()
        } else {
            group_shard(&file, &mut GroupBuffers::default(), |_| Ok(())).unwrap_err()
        }
        .context("merging the spill files");
        let msg = format!("{err:#}");
        let head = format!("spill file {} is corrupt: ", file.path.display());
        assert!(msg.contains(&head) && msg.contains(reason), "{name}: {msg}");
        assert!(is_corrupt_spill(&err), "{name}: not marked: {msg}");
    }

    // an error that is not about the data is not marked
    let missing = ShardFile {
        path: PathBuf::from("/nonexistent/shard_0.zst"),
        compressed: 0,
        raw: 0,
        records: 0,
    };
    let err = group_shard(&missing, &mut GroupBuffers::default(), |_| Ok(())).unwrap_err();
    assert!(!is_corrupt_spill(&err), "{err:#}");
}

#[test]
fn spill_need_counts_the_largest_files_per_thread() {
    let tmp = tempdir().unwrap();
    let files = spill(
        tmp.path(),
        0,
        4,
        &[
            (0, entry("ACDK", &[1])),
            (0, entry("ACDK", &[2])),
            (1, entry("EFGH", &[2])),
            (3, entry("KLMN", &[3])),
        ],
    );
    // a record: 8 B header, 3 B packed sequence, 4 B id; plus its index entry
    let one = 15 + MERGE_INDEX_BYTES as u64;
    assert_eq!(spill_need(&files, 1), 2 * one);
    assert_eq!(spill_need(&files, 2), 3 * one);
    assert_eq!(spill_need(&files, 8), 4 * one);
}

#[test]
fn dedup_spilled_merges_every_pass_and_removes_the_shards() {
    let tmp = tempdir().unwrap();
    let mut files = spill(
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
    files.extend(spill(
        &tmp.path().join("a"),
        1,
        2,
        &[(1, entry("KLMN", &[3]))],
    ));
    files.extend(spill(
        &tmp.path().join("b"),
        0,
        2,
        &[(0, entry("PQRS", &[5, 1]))],
    ));
    let pass0 = Spiller::pass_dir(&tmp.path().join("a"), 0);
    let pass1 = Spiller::pass_dir(&tmp.path().join("b"), 0);

    let outdir = tmp.path().join("out");
    let sink = OutputSink::spawn(&outdir, None).unwrap();
    // 0 threads still runs one worker
    dedup_spilled(files, 0, 1 << 30, sink.sender()).unwrap();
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
    let files = spill(tmp.path(), 0, 1, &[(0, entry("ACDEFGHIK", &[1]))]);
    let dir = Spiller::pass_dir(tmp.path(), 0);
    let sink = OutputSink::spawn(&tmp.path().join("out"), None).unwrap();
    let err = dedup_spilled(files, 4, 1, sink.sender())
        .unwrap_err()
        .to_string();
    assert!(err.contains("raise --memory"), "{err}");
    assert_eq!(shard_paths(&dir).len(), 1, "nothing removed");
    sink.finish().unwrap();
}

#[test]
fn dedup_spilled_without_shard_files_emits_nothing() {
    let tmp = tempdir().unwrap();
    let outdir = tmp.path().join("out");
    let sink = OutputSink::spawn(&outdir, None).unwrap();
    dedup_spilled(Vec::new(), 4, 1 << 20, sink.sender()).unwrap();
    assert_eq!(sink.finish().unwrap().peptides, 0);
    assert!(read_plain_output(&outdir).is_empty());
}

/// Sequence `i` as residues, one per decimal digit.
fn name(i: u32) -> String {
    format!("{i:0>5}")
        .bytes()
        .map(|d| b"ACDEFGHIKL"[(d - b'0') as usize] as char)
        .collect()
}

#[test]
fn a_shard_of_many_frames_reads_back_whole() {
    let tmp = tempdir().unwrap();
    // ~10 buffers of records, a record larger than a buffer, and copies of one sequence
    // in different frames; shards 1 to 7 get nothing
    let mut entries: Vec<(usize, Entry)> = (0..12_000u32)
        .map(|i| (8 * i as usize, entry(&format!("PEPTW{}", name(i)), &[i])))
        .collect();
    let big: Vec<u32> = (0..SPILL_BUFFER_BYTES as u32).collect();
    entries.insert(5000, (0, entry("MMMM", &big)));
    entries.push((0, entry(&format!("PEPTW{}", name(0)), &[7])));
    let shards = spill(tmp.path(), 0, 8, &entries);
    assert_eq!(shards.len(), 1, "no files for shards without records");
    assert_eq!(shard_paths(&Spiller::pass_dir(tmp.path(), 0)).len(), 1);
    // record header, packed sequence, accession ids
    let raw: usize = entries
        .iter()
        .map(|(_, e)| 8 + e.seq.len() + e.accs.len())
        .sum();
    assert!(raw > 10 * SPILL_BUFFER_BYTES);

    let (peptides, _) = group(&shards[0]);
    assert_eq!(peptides.len(), 12_001);
    assert_eq!(peptides["MMMM"], big);
    assert_eq!(peptides[&format!("PEPTW{}", name(0))], [0, 7]);
    assert_eq!(peptides[&format!("PEPTW{}", name(11_999))], [11_999]);
}

/// Every peptide of the spill `files` in `dir`, merged by `dedup_spilled`.
fn merge_all(dir: &Path, files: Vec<ShardFile>, threads: usize, budget: u64) -> Peptides {
    let tmp = tempdir().unwrap();
    let outdir = tmp.path().join("out");
    let sink = OutputSink::spawn(&outdir, None).unwrap();
    dedup_spilled(files, threads, budget, sink.sender()).unwrap();
    sink.finish().unwrap();
    assert!(shard_paths(dir).is_empty(), "merged files are removed");
    read_plain_output(&outdir)
}

/// Peptides as letters → accession ids.
type Peptides = BTreeMap<String, Vec<u32>>;

/// 3000 sequences over 4 shards, each in two copies with an id each, the second copy
/// 1500 entries later.
fn copies() -> (Vec<(usize, Entry)>, Peptides) {
    let mut entries = Vec::new();
    let mut expected = BTreeMap::new();
    for round in 0..2u32 {
        for i in 0..3000u32 {
            let id = 2 * i + round;
            entries.push((i as usize, entry(&name(i), &[id])));
            expected.entry(name(i)).or_insert_with(Vec::new).push(id);
        }
    }
    (entries, expected)
}

#[test]
fn files_larger_than_a_threads_share_are_split_until_they_fit() {
    let tmp = tempdir().unwrap();
    let (entries, expected) = copies();
    let files = spill(tmp.path(), 0, 4, &entries);
    let dir = Spiller::pass_dir(tmp.path(), 0);
    let need: u64 = files.iter().map(merge_need).sum();

    // a share of a 50th of the spill: several rounds of 2 parts (the buffers of more
    // parts would not fit the share)
    let share = need / 50;
    let split = split_oversized(files, share, 3).unwrap();
    assert!(split.len() >= 50, "{} files", split.len());
    assert!(split.iter().all(|f| merge_need(f) <= share));
    assert_eq!(split.iter().map(|f| f.records).sum::<u64>(), 6000);
    assert_eq!(
        shard_paths(&dir).len(),
        split.len(),
        "split files are removed"
    );

    // the merge splits by itself, on any thread count
    for threads in [1, 4] {
        let tmp = tempdir().unwrap();
        let files = spill(tmp.path(), 0, 4, &entries);
        let dir = Spiller::pass_dir(tmp.path(), 0);
        assert_eq!(merge_all(&dir, files, threads, need / 20), expected);
    }
}

#[test]
fn a_file_of_copies_of_one_sequence_is_merged_whole_or_refused() {
    let tmp = tempdir().unwrap();
    let entries: Vec<_> = (0..2000u32).map(|i| (0, entry("PEPTIDE", &[i]))).collect();
    let file = spill(tmp.path(), 0, 1, &entries).remove(0);
    let need = merge_need(&file);

    // no split divides it: tried once, then left whole
    let split = split_oversized(vec![file], need / 10, 2).unwrap();
    assert_eq!(split.len(), 1);
    assert_eq!(split[0].records, 2000);

    // fits the whole budget: merged on one thread
    let peptides = merge_all(&Spiller::pass_dir(tmp.path(), 0), split, 4, need);
    assert_eq!(peptides["PEPTIDE"], (0..2000).collect::<Vec<_>>());

    let files = spill(&tmp.path().join("b"), 0, 1, &entries);
    let sink = OutputSink::spawn(&tmp.path().join("out"), None).unwrap();
    let err = dedup_spilled(files, 4, need / 2, sink.sender())
        .unwrap_err()
        .to_string();
    assert!(
        err.contains("can't be split") && err.contains("raise --memory"),
        "{err}"
    );
    sink.finish().unwrap();
}

#[test]
fn split_parts_spread_evenly_and_anew_at_every_depth() {
    let hashes: Vec<u64> = (0..200_000u64)
        .map(|i| xxhash_rust::xxh64::xxh64(&i.to_le_bytes(), 0))
        .collect();
    let spread = |hashes: &[u64], depth, parts: usize| {
        let mut counts = vec![0usize; parts];
        for &h in hashes {
            counts[part_of(h, depth, parts)] += 1;
        }
        let mean = hashes.len() / parts;
        counts.iter().all(|&c| c.abs_diff(mean) < mean / 10)
    };
    assert!(spread(&hashes, 0, 16));
    // the records of one part of depth 0 spread over all parts of depth 1
    let part0: Vec<u64> = hashes
        .iter()
        .copied()
        .filter(|&h| part_of(h, 0, 4) == 0)
        .collect();
    assert!(spread(&part0, 1, 16));
    // and over the passes, which use the raw hash
    assert!(spread(&part0, 1, 4));
}
