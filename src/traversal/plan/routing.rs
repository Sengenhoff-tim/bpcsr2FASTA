//! Which writer a peptide goes to. Every copy of a sequence must reach the same writer, so
//! the route depends on the sequence alone.

use xxhash_rust::xxh64::xxh64;

use crate::config::tuning::SEED;

/// Hash of a packed sequence, and the writer it goes to (of `n_writers`). The writer's
/// table reuses the hash (bucket and tag), so it is computed once here.
#[inline]
pub fn route(sequence: &[u8], n_writers: usize) -> (u64, usize) {
    let hash = xxh64(sequence, SEED);
    (hash, writer_of(hash, n_writers))
}

/// Routes a sequence hash to its writer by its low bits; the table picks the bucket by
/// the top bits and the tag from bits 16..32.
#[inline]
fn writer_of(hash: u64, n_writers: usize) -> usize {
    (hash % n_writers as u64) as usize
}
