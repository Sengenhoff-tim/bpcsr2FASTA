//! Final dedup of the shard files of all passes that spilled.
//!
//! Each file's merge needs its decompressed size plus a sort index ([`merge_need`]), both
//! known from the counts written with it. Files that need more than a thread's share of
//! the memory are split first (`split.rs`); then the merge threads take the files, largest
//! first.

use std::{
    cmp::Reverse,
    fs::{self, read_dir},
    path::PathBuf,
    thread,
};

use anyhow::{Context, Result, anyhow, bail};
use crossbeam_channel::{Receiver, bounded, unbounded};
use tracing::{debug, warn};

use crate::{
    config::defaults::{
        MAX_SPLIT_PARTS, SHARD_PATHS_PER_WORKER, SPILL_BUFFER_BYTES, SPLIT_FILL_PERCENT,
    },
    dedup::ShardFile,
    output::OutputSender,
    support::{count, join, join_all, spawn, spawn_scoped},
};

use super::{
    group::{GroupBuffers, group_shard, merge_need},
    split::split_file,
};

/// Shard files (`*.zst`) of the given pass directories (`dir/w*/shard_*.zst`), with their
/// counts.
fn spill_files(dirs: &[PathBuf]) -> Result<Vec<ShardFile>> {
    let mut files = Vec::new();
    for dir in dirs {
        for writer_dir in read_dir(dir)? {
            let writer_dir = writer_dir?.path();
            if !writer_dir.is_dir() {
                continue;
            }
            for shard in read_dir(&writer_dir)? {
                let path = shard?.path();
                if path.is_file() && path.extension().is_some_and(|e| e == "zst") {
                    files.push(ShardFile::read(&path)?);
                }
            }
        }
    }
    Ok(files)
}

/// Memory the merge of the spill files under `dirs` needs to run on `threads` threads
/// without splitting: its `threads` largest files at once.
pub fn spill_need(dirs: &[PathBuf], threads: usize) -> Result<u64> {
    let mut needs: Vec<u64> = spill_files(dirs)?.iter().map(merge_need).collect();
    needs.sort_unstable_by_key(|&n| Reverse(n));
    Ok(needs.iter().take(threads.max(1)).sum())
}

/// Deduplicates every shard file under `dirs` within `memory_budget` and sends the results
/// to the output.
pub fn dedup_spilled(
    dirs: &[PathBuf],
    threads: usize,
    memory_budget: u64,
    tx_out: OutputSender,
) -> Result<()> {
    let files = spill_files(dirs)?;
    if files.is_empty() {
        return Ok(());
    }
    let threads = threads.max(1);
    let mut files = split_oversized(files, memory_budget / threads as u64, threads)?;
    // largest first, so the most memory hungry files don't end up running alone at the end
    files.sort_by_key(|f| Reverse(merge_need(f)));

    let max_need = merge_need(&files[0]).max(1);
    if max_need > memory_budget {
        bail!(
            "spill file {} needs {} MiB to merge, more than the {} MiB left for merging, and \
             can't be split (copies of one sequence); raise --memory",
            files[0].path.display(),
            max_need >> 20,
            memory_budget >> 20
        );
    }
    let workers = ((memory_budget / max_need) as usize).clamp(1, threads);
    if workers < threads {
        warn!(
            "MERGE: the largest spill file needs {} MiB of the {} MiB for merging; merging \
             with {}",
            max_need >> 20,
            memory_budget >> 20,
            count(workers, "thread")
        );
    }
    debug!(
        "MERGE: {} ({} MiB compressed, {} MiB to merge, largest {} MiB) with {}",
        count(files.len(), "spill file"),
        files.iter().map(|f| f.compressed).sum::<u64>() >> 20,
        files.iter().map(merge_need).sum::<u64>() >> 20,
        max_need >> 20,
        count(workers, "thread")
    );

    let (tx_files, rx_files) = bounded::<ShardFile>(workers * SHARD_PATHS_PER_WORKER);
    let handles = (0..workers)
        .map(|_| {
            let (rx, tx) = (rx_files.clone(), tx_out.clone());
            spawn("shard worker", move || shard_worker(rx, tx))
        })
        .collect::<Result<Vec<_>>>()?;
    drop((rx_files, tx_out));

    let mut send_err = None;
    for file in files {
        if let Err(e) = tx_files.send(file) {
            send_err = Some(anyhow!("all merge threads stopped early: {e}"));
            break;
        }
    }
    drop(tx_files);

    for handle in handles {
        join(handle)?;
    }
    send_err.map_or(Ok(()), Err)
}

/// Splits the files that need more than `share` to merge, in rounds on `threads` threads,
/// until all fit. A part that holds all records of its file (copies of one sequence) is
/// not split again, so every round shrinks what is left. Returns the files to merge.
pub(super) fn split_oversized(
    files: Vec<ShardFile>,
    share: u64,
    threads: usize,
) -> Result<Vec<ShardFile>> {
    // largest part a split aims for, and most parts per split (their buffers stay within
    // half the share)
    let target = (share / 100 * SPLIT_FILL_PERCENT).max(1);
    let max_parts = ((share / 2) as usize / SPILL_BUFFER_BYTES).clamp(2, MAX_SPLIT_PARTS);

    let (mut todo, mut done): (Vec<_>, Vec<_>) = files
        .into_iter()
        .partition(|f| merge_need(f) > share && f.records > 1);
    let mut depth = 0;
    while !todo.is_empty() {
        debug!(
            "MERGE: splitting {} ({} MiB to merge) for {} MiB per thread",
            count(todo.len(), "spill file"),
            todo.iter().map(merge_need).sum::<u64>() >> 20,
            share >> 20
        );
        let (tx, rx) = unbounded();
        for file in todo.drain(..) {
            tx.send(file).expect("receiver alive");
        }
        drop(tx);
        let results = thread::scope(|s| {
            let handles = (0..threads)
                .map(|i| {
                    let rx = rx.clone();
                    spawn_scoped(s, format!("split {i}"), move || {
                        let mut out = Vec::new();
                        for file in rx {
                            let parts = merge_need(&file)
                                .div_ceil(target)
                                .clamp(2, max_parts as u64);
                            let written = split_file(&file, parts as usize, depth)?;
                            out.push((file.records, written));
                        }
                        Ok(out)
                    })
                })
                .collect::<Result<Vec<_>>>()?;
            join_all(handles)
        })?;
        for (records, parts) in results.into_iter().flatten() {
            for part in parts {
                // a part holding the whole file (copies of one sequence) won't split further
                if merge_need(&part) > share && part.records > 1 && part.records < records {
                    todo.push(part);
                } else {
                    done.push(part);
                }
            }
        }
        depth += 1;
    }
    Ok(done)
}

/// Shard worker thread: deduplicates the shard files from `rx_files` and sends the results
/// to the output. Processed shard files are deleted.
fn shard_worker(rx_files: Receiver<ShardFile>, tx_out: OutputSender) -> Result<()> {
    let mut buffers = GroupBuffers::default();
    for file in rx_files {
        group_shard(&file, &mut buffers, |batch| tx_out.send(batch))?;
        fs::remove_file(&file.path).with_context(|| format!("removing {}", file.path.display()))?;
    }
    Ok(())
}
