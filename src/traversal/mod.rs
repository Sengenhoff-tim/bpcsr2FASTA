//! One pass over all graphs:
//!
//! ```text
//! reader ─jobs─▶ workers ─batches─▶ writers (dedup partitions) ─▶ output / shard files
//! ```
//!
//! `pass.rs` is the orchestrator (`Traversal`): it keeps the dedup partitions between
//! passes and, per pass, spawns and wires the threads (`stages.rs`) and joins them. The
//! reader splits every graph into jobs of root edges, big graphs also below the root. A
//! pass ends by closing the channels: when the reader is done, workers and writers run dry
//! in that order, and the writers finish the pass (complete entries to the output, the
//! rest to the pass' shard files).
//!
//! `sizing.rs` holds the parameters and the sizes derived from them, `job.rs` and
//! `batch.rs` the messages from the reader to the workers and from the workers to the
//! writers. The thread bodies sit next to the orchestrator: `reader.rs`, `worker.rs`
//! (which also routes each peptide to its writer and, when passes split the sequences,
//! drops those of other passes), and `writer.rs` (each writer feeds one dedup partition).
mod batch;
mod job;
mod pass;
mod reader;
mod sizing;
mod stages;
mod worker;
mod writer;

pub(crate) use batch::WorkerBatch;
#[cfg(test)]
pub(crate) use batch::WorkerRecord;
pub(crate) use job::TraversalJob;
pub(crate) use pass::{PassReport, Traversal};
pub use sizing::TraversalParams;
pub(crate) use sizing::sys_open_files;
pub(crate) use worker::PassFilter;

#[cfg(test)]
mod tests;
