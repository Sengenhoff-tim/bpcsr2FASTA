//! The dedup table: fixed-size buckets of sequence slots plus a heap for long entries.
mod dedup_table;
mod table_config;
mod table_entry;
mod table_stats;

pub use dedup_table::DedupTable;
pub use table_config::TableConfig;
pub use table_entry::{AccBytes, Entry, SeqBytes};
pub use table_stats::TableStats;

#[cfg(test)]
mod tests;
