//! One writer's in-memory dedup, no threads. `partition.rs` is the orchestrator: a
//! partition of the hash space with its `table/` and its `spill/` files.
mod partition;
mod spill;
mod table;

pub use partition::{Partition, PartitionReport};
pub use spill::{ShardBuffer, ShardFile, ShardSet, Spiller, read_record};
pub use table::{DedupTable, Entry, TableConfig, TableStats};

#[cfg(test)]
mod tests;
