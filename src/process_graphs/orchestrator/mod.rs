//! Traversal pipeline, run in passes (one by default, `--passes N` for more):
//!
//! ```text
//! reader ─jobs─▶ workers ─batches─▶ writers (dedup tables) ─▶ output / shards
//! ```
//!
//! The threads of a pass are scoped to it ([`stages`], [`ProcessPipeline::run_pass`]);
//! the coordinator is the reader; it splits every graph into jobs of root edges. A pass
//! ends by closing the channels: when the reader is done, workers and writers run dry in
//! that order, and the writers finish the pass (complete entries to the output, the rest
//! to the pass' shard files). The writers' dedup tables persist between passes.
mod pass_report;
mod process_params;
mod process_pipeline;
mod sizing;
mod stages;

pub use pass_report::PassReport;
pub use process_params::ProcessParams;
pub use process_pipeline::ProcessPipeline;
