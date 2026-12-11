//! Shard worker thread: deduplicates shard files until none is left.

use std::{fs, path::PathBuf};

use anyhow::{Context, Result};
use crossbeam_channel::Receiver;

use crate::{dedup::DiskBuffer, merge::group::group_shard, output::OutputSender};

/// Deduplicates the shard files from `rx_paths` and sends the results to the output.
/// Processed shard files are deleted.
pub fn shard_worker(rx_paths: Receiver<PathBuf>, tx_out: OutputSender) -> Result<()> {
    let mut buffer = DiskBuffer::default();
    for path in rx_paths {
        group_shard(&path, &mut buffer, |batch| tx_out.send(batch))?;
        fs::remove_file(&path).with_context(|| format!("removing {}", path.display()))?;
    }
    Ok(())
}
