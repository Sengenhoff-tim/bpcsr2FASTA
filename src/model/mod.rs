//! Domain types without I/O or threads (a type library, no orchestrator):
//! - `interval.rs`: mass intervals in 1e-9 Da, merging and splitting them into passes;
//! - `residues.rs`: residue codes and packed sequences;
//! - `accession.rs`: accession ids as stored bytes.
mod accession;
mod interval;
mod residues;

pub use accession::{ACC_BYTES, decode_accs};
pub(crate) use accession::{dedup_accs, encode_acc};
pub(crate) use interval::split_intervals;
pub use interval::{Interval, IntervalVecExt, WEIGHT_FACTOR};
pub(crate) use residues::{encode_residue, pack_codes_into, unpack_into};

#[cfg(test)]
mod tests;
