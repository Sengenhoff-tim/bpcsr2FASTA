//! The dedup table: fixed-size buckets of sequence slots plus a heap for long entries.
mod dedup_table;
mod table_entry;

pub use dedup_table::{DedupTable, TableConfig, TableStats};
pub use table_entry::{AccBytes, Entry, SeqBytes};

#[cfg(test)]
mod tests;
