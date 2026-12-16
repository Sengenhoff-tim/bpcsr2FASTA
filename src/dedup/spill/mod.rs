//! Entries evicted from a table: shard files of zstd frames with their counts
//! (`shard_set.rs`), one set per writer and pass (`spiller.rs`), of records (`records.rs`).
mod records;
mod shard_set;
mod spiller;

#[cfg(test)]
pub use records::ShardRecord;
pub use records::{ShardBuffer, read_record, record_len, write_record};
pub use shard_set::{ShardFile, ShardSet};
pub use spiller::Spiller;

#[cfg(test)]
mod tests;
