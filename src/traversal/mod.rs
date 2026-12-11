//! One pass over all graphs. `pass.rs` is the orchestrator ([`Traversal`]): it keeps the
//! dedup partitions between passes and, per pass, spawns and wires the threads
//! (`stages.rs`) and joins them. [`plan`] sizes the pass and holds its messages and
//! routing; `threads/` holds the thread bodies: the reader turns graphs into jobs, workers
//! search them, writers feed a [`crate::dedup::Partition`] each.
mod pass;
mod plan;
mod stages;
mod threads;

pub(crate) use pass::Traversal;
#[cfg(test)]
pub(crate) use plan::MemRecord;
pub use plan::ProcessParams;
pub(crate) use plan::{MemBuffer, PassReport, TraversalJob};
