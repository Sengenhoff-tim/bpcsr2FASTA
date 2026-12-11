//! Entries evicted from a table: zstd shard files (`spiller.rs`) of records
//! (`records.rs`).
mod bin_writer;
mod records;
mod spiller;

pub use bin_writer::open_writer;
pub use records::{DiskBuffer, DiskRecord, write_record};
pub use spiller::Spiller;
