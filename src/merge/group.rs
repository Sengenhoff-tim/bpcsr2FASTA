//! Deduplicating one shard file. Every copy of a sequence within a pass is in the same
//! shard, so merging the accession lists per sequence (without repeats) gives the final
//! result.
//!
//! The file is read whole; its records are sorted by (sequence hash, sequence) through an
//! index of [`MERGE_INDEX_BYTES`] per record, and each run of equal sequences is written
//! once. No allocation per sequence: the memory is the file's decompressed size plus the
//! index ([`merge_need`]).

use std::{fs, mem};

use anyhow::{Context, Result, ensure};
use xxhash_rust::xxh64::xxh64;

use super::CorruptSpill;
use crate::{
    config::defaults::{MERGE_INDEX_BYTES, OUTPUT_BATCH_BYTES, SEED},
    dedup::{ShardBuffer, ShardFile},
    model::dedup_accs,
    output::OutputBatch,
};

/// Memory to group `file`: its records plus the sort index.
pub fn merge_need(file: &ShardFile) -> u64 {
    file.raw + file.records * MERGE_INDEX_BYTES as u64
}

/// Buffers of a shard worker, reused from file to file.
#[derive(Debug, Default)]
pub struct GroupBuffers {
    data: ShardBuffer,
    /// (sequence hash, record offset)
    index: Vec<(u64, u64)>,
    accs: Vec<u8>,
    ids: Vec<u32>,
}

/// Reads `file` and emits its sequences, each once with all of its accessions, in batches.
pub fn group_shard(
    file: &ShardFile,
    buffers: &mut GroupBuffers,
    emit: impl FnMut(OutputBatch) -> Result<()>,
) -> Result<()> {
    group_shard_by(file, buffers, |seq| xxh64(seq, SEED), emit)
}

/// [`group_shard`] with the sequence hash of the sort index given: sequences with equal
/// hashes are told apart by their bytes (tests pass hashes that collide on purpose).
pub(super) fn group_shard_by(
    file: &ShardFile,
    buffers: &mut GroupBuffers,
    hash: impl Fn(&[u8]) -> u64,
    mut emit: impl FnMut(OutputBatch) -> Result<()>,
) -> Result<()> {
    let path = &file.path;
    let GroupBuffers {
        data,
        index,
        accs,
        ids,
    } = buffers;
    let reader = fs::File::open(path).with_context(|| format!("opening {}", path.display()))?;
    let mut decoder = zstd::stream::read::Decoder::new(reader)?;
    index.clear();
    index.reserve_exact(file.records as usize);
    let mut read_index = || -> Result<()> {
        let read = data.read_from(&mut decoder, file.raw as usize)?;
        ensure!(
            read as u64 == file.raw,
            "it holds {read} bytes, its writer wrote {}",
            file.raw
        );
        for record in data.iter_offsets() {
            let (offset, record) = record?;
            index.push((hash(record.seq), offset as u64));
        }
        ensure!(
            index.len() as u64 == file.records,
            "it holds {} records, its writer wrote {}",
            index.len(),
            file.records
        );
        Ok(())
    };
    read_index().with_context(|| CorruptSpill(path.clone()))?;
    let seq = |offset: u64| data.record_at(offset as usize).seq;
    index.sort_unstable_by(|a, b| a.0.cmp(&b.0).then_with(|| seq(a.1).cmp(seq(b.1))));

    let mut out = OutputBatch::default();
    let mut start = 0;
    while start < index.len() {
        let first = data.record_at(index[start].1 as usize);
        accs.clear();
        accs.extend_from_slice(first.accs);
        let mut end = start + 1;
        while end < index.len() && index[end].0 == index[start].0 {
            let next = data.record_at(index[end].1 as usize);
            if next.seq != first.seq {
                break;
            }
            accs.extend_from_slice(next.accs);
            end += 1;
        }
        // an evicted entry and a later copy of the sequence can share accessions; the
        // ids are written sorted
        dedup_accs(accs, ids);
        out.push(first.seq, accs);
        if out.byte_len() >= OUTPUT_BATCH_BYTES {
            emit(mem::take(&mut out))?;
        }
        start = end;
    }
    if !out.is_empty() {
        emit(out)?;
    }
    Ok(())
}
