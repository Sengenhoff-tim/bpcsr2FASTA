//! Reads protein graphs produced by ProtGraph (`.bpcsr`), finds all peptides within the
//! queried mass intervals and writes them deduplicated.
//!
//! [`run()`] (`run.rs`) is the orchestrator of a run:
//!
//! ```text
//!         ┌─────────────── per pass (one by default) ────────────────┐
//! .bpcsr ─▶ reader ─jobs─▶ workers ─batches─▶ writers ─complete─▶ output files
//!                         (graph search)     (dedup)  ─evicted──▶ shard files
//!         └──────────────────────────────────────────────────────────┘
//! end of run: shard files ─▶ merge ─▶ output files; accessions.csv, graphs.idx
//! ```
//!
//! The stages, each a directory with its orchestrator named in its `mod.rs`:
//! - [`input`]: the `.bpcsr` file, read again in every pass;
//! - [`graph`]: one protein graph in memory and the single-threaded search over it;
//! - [`traversal`]: one pass over all graphs, the threads that read, search and route;
//! - `dedup`: one writer's in-memory dedup table and its spill to disk;
//! - `merge`: the dedup of the spilled shards at the end of the run;
//! - [`output`]: the output files;
//! - [`recover`]: `recover_metadata`'s side: how an output peptide was built.
//!
//! Shared by all: [`config`] (CLI, run parameters, tunables), [`model`] (domain types) and
//! [`support`] (logging, threads).
pub mod config;
mod dedup;
pub mod graph;
pub mod input;
mod merge;
pub mod model;
pub mod output;
pub mod recover;
mod run;
pub mod support;
pub mod traversal;

pub use run::run;

/// Version of `bpcsr2fasta` and `recover_metadata` (`--version`): the one in `Cargo.toml`
/// (`-dev` until releases are tagged).
pub const VERSION: &str = env!("CARGO_PKG_VERSION");

#[cfg(test)]
mod test_common;
