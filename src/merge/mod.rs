//! End of the run: the dedup of the spilled shards. `shards.rs` is the orchestrator: it
//! splits files too large for a thread's memory (`split.rs`), then sizes and runs the shard
//! worker threads, which deduplicate one shard file at a time (`group.rs`).
mod group;
mod shards;
mod split;

use std::{fmt, path::PathBuf};

pub use shards::{dedup_spilled, spill_need};

/// The context of an error reading a spill file back: its data is not what its writer
/// wrote (a zstd checksum mismatch, a cut record, other counts). Such a run keeps its
/// staging directory for inspection (see [`is_corrupt_spill`]); other errors remove it.
#[derive(Debug)]
pub struct CorruptSpill(pub PathBuf);

impl fmt::Display for CorruptSpill {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "spill file {} is corrupt", self.0.display())
    }
}

/// Whether `e` came from a [`CorruptSpill`], however much context was added above it.
pub fn is_corrupt_spill(e: &anyhow::Error) -> bool {
    e.downcast_ref::<CorruptSpill>().is_some()
}

#[cfg(test)]
mod tests;
