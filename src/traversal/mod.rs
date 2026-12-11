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
//! `plan/` sizes the pass and holds its messages and routing. The thread bodies sit next
//! to the orchestrator: `reader.rs`, `worker.rs`, and `writer.rs` (each writer feeds one
//! dedup partition).
mod pass;
mod plan;
mod reader;
mod stages;
mod worker;
mod writer;

pub(crate) use pass::Traversal;
pub use plan::ProcessParams;
pub(crate) use plan::{MemBuffer, PassReport, TraversalJob};
