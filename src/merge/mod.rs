//! End of the run: the dedup of the spilled shards. `shards.rs` is the orchestrator: it
//! sizes and runs the shard worker threads (`shard_worker.rs`), which deduplicate one shard file at a
//! time (`group.rs`).
mod group;
mod shard_worker;
mod shards;

pub use shards::{dedup_spilled, spill_need};
