//! One pass over all graphs. `pass.rs` is the orchestrator: it spawns and wires the
//! threads of a pass and keeps the writers between passes. [`plan`] sizes the pass and
//! holds its messages; `threads/` holds the thread bodies (reader, worker; the writer
//! thread drives a [`crate::dedup::Writer`]).
mod pass;
mod plan;
mod stages;
mod threads;

pub use pass::ProcessPipeline;
pub use plan::{MemBuffer, MemRecord, PassReport, ProcessParams, TraversalJob};
