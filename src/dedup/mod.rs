//! One writer's in-memory dedup, no threads. `partition.rs` is the orchestrator: a
//! partition of the hash space with its [`table`] and its [`spill`] files.
mod partition;
mod spill;
mod table;

pub use partition::{Partition, PartitionReport};
pub use spill::{DiskBuffer, DiskRecord, Spiller, open_writer, write_record};
pub use table::{AccBytes, DedupTable, Entry, SeqBytes, TableConfig, TableStats};
