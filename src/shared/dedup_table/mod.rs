//! In-memory dedup of `sequence → accession ids` with bounded memory.
//!
//! The table is a flat array of buckets with `bucket_size` slots each, addressed by the
//! top bits of the sequence hash; each slot keeps a 16-bit tag of the hash to skip most
//! sequence comparisons. The slots are allocated and initialized up front, so inserts
//! never allocate (except for oversized entries, see below).
//!
//! A hit appends the accession to its entry; a new sequence takes the next free slot of
//! its bucket. Only when the bucket is full does it replace an entry, picked by bits of its
//! hash (no order is kept: for unordered input that is as good as LRU and needs no state),
//! which is evicted with all its accessions. Entries whose sequence or accession list
//! outgrew the inline storage count against a separate heap budget; when that is exceeded,
//! such entries are evicted round-robin, even from buckets that aren't full.
//!
//! Each accession is kept at most once per sequence.
//!
//! Every copy of a sequence lands in the same bucket, so a bucket that never evicted
//! holds complete results. Buckets that evicted are marked; their remaining entries must
//! be merged with the evicted ones later (see [`DedupTable::drain`]).

mod table;
mod table_config;
mod table_entry;
mod table_stats;

pub use table::DedupTable;
pub use table_config::TableConfig;
pub use table_entry::{AccBytes, Entry, SeqBytes};
pub use table_stats::TableStats;
