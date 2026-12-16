//! Final dedup of the shard files of all passes that spilled.

use std::{
    fs::{self, read_dir},
    path::PathBuf,
};

use anyhow::{Context, Result, anyhow, bail};
use crossbeam_channel::{Receiver, bounded};
use tracing::{debug, warn};

use crate::{
    config::defaults::{EXPANSION_ESTIMATE, SHARD_PATHS_PER_WORKER},
    dedup::DiskBuffer,
    output::OutputSender,
    support::{count, join, spawn},
};

use super::group::group_shard;

/// Estimated memory to deduplicate all shard files under `dirs` at once.
pub fn spill_need(dirs: &[PathBuf]) -> Result<u64> {
    Ok(total_bytes(&shard_files(dirs)?) * EXPANSION_ESTIMATE)
}

/// A shard file and its (compressed) size.
struct ShardFile {
    path: PathBuf,
    bytes: u64,
}

fn total_bytes(files: &[ShardFile]) -> u64 {
    files.iter().map(|f| f.bytes).sum()
}

/// Shard files (`*.zst`) of the given pass directories (`dir/w*/shard_*.zst`).
fn shard_files(dirs: &[PathBuf]) -> Result<Vec<ShardFile>> {
    let mut files = Vec::new();
    for dir in dirs {
        for writer_dir in read_dir(dir)? {
            let writer_dir = writer_dir?.path();
            if !writer_dir.is_dir() {
                continue;
            }
            for shard in read_dir(&writer_dir)? {
                let shard = shard?;
                let path = shard.path();
                if path.is_file() && path.extension().is_some_and(|e| e == "zst") {
                    let bytes = shard.metadata()?.len();
                    files.push(ShardFile { path, bytes });
                }
            }
        }
    }
    Ok(files)
}

/// Deduplicates every shard file under `dirs` and sends the results to the output.
pub fn dedup_spilled(
    dirs: &[PathBuf],
    threads: usize,
    memory_budget: u64,
    tx_out: OutputSender,
) -> Result<()> {
    let mut files = shard_files(dirs)?;
    if files.is_empty() {
        return Ok(());
    }
    // largest first, so the most memory hungry shards don't end up running alone at the end
    files.sort_by_key(|f| std::cmp::Reverse(f.bytes));

    let max_file = files[0].bytes;
    if max_file > memory_budget {
        bail!(
            "spill file {} ({} MiB) does not fit into the memory left for merging ({} MiB); \
             raise --avail_memory or use more --passes",
            files[0].path.display(),
            max_file >> 20,
            memory_budget >> 20
        );
    }
    let per_worker = (max_file * EXPANSION_ESTIMATE).max(1);
    let workers = ((memory_budget / per_worker) as usize).clamp(1, threads.max(1));
    if per_worker > memory_budget {
        warn!(
            "the largest spill file may not fit into memory once decompressed \
             (~{} MiB of {} MiB); merging with one thread",
            per_worker >> 20,
            memory_budget >> 20
        );
    }
    debug!(
        "MERGE: {} ({} MiB compressed) with {}",
        count(files.len(), "spill file"),
        total_bytes(&files) >> 20,
        count(workers, "thread")
    );

    let (tx_paths, rx_paths) = bounded::<PathBuf>(workers * SHARD_PATHS_PER_WORKER);
    let handles = (0..workers)
        .map(|_| {
            let (rx, tx) = (rx_paths.clone(), tx_out.clone());
            spawn("shard worker", move || shard_worker(rx, tx))
        })
        .collect::<Result<Vec<_>>>()?;
    drop((rx_paths, tx_out));

    let mut send_err = None;
    for ShardFile { path, .. } in files {
        if let Err(e) = tx_paths.send(path) {
            send_err = Some(anyhow!("all merge threads stopped early: {e}"));
            break;
        }
    }
    drop(tx_paths);

    for handle in handles {
        join(handle)?;
    }
    send_err.map_or(Ok(()), Err)
}

/// Shard worker thread: deduplicates the shard files from `rx_paths` and sends the results
/// to the output.
/// Processed shard files are deleted.
fn shard_worker(rx_paths: Receiver<PathBuf>, tx_out: OutputSender) -> Result<()> {
    let mut buffer = DiskBuffer::default();
    for path in rx_paths {
        group_shard(&path, &mut buffer, |batch| tx_out.send(batch))?;
        fs::remove_file(&path).with_context(|| format!("removing {}", path.display()))?;
    }
    Ok(())
}
