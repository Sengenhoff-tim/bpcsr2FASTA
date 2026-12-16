//! End of the run: the dedup of the spilled shards. `shards.rs` is the orchestrator: it
//! sizes and runs the shard worker threads, which deduplicate one shard file at a time
//! (`group.rs`).
mod group;
mod shards;

pub use shards::{dedup_spilled, spill_need};

#[cfg(test)]
mod tests;
