//! End of the run: the dedup of the spilled shards. `shards.rs` is the orchestrator: it
//! splits files too large for a thread's memory (`split.rs`), then sizes and runs the shard
//! worker threads, which deduplicate one shard file at a time (`group.rs`).
mod group;
mod shards;
mod split;

pub use shards::{dedup_spilled, spill_need};

#[cfg(test)]
mod tests;
