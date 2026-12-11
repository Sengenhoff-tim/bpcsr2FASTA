//! Entries evicted from a table: zstd shard files (`spiller.rs`) of records
//! (`records.rs`).
mod records;
mod spiller;

#[cfg(test)]
pub use records::DiskRecord;
pub use records::{DiskBuffer, write_record};
pub use spiller::Spiller;

#[cfg(test)]
mod tests;
