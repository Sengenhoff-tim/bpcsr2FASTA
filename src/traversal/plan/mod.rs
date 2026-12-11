//! Sizing and messages of a pass: thread counts and buffer sizes (`sizing.rs`), the
//! parameters (`params.rs`), the report (`report.rs`), jobs (`job.rs`), the batches
//! workers send to writers (`batch.rs`) and which writer gets a peptide (`routing.rs`).
mod batch;
mod job;
mod params;
mod report;
mod routing;
mod sizing;

pub use batch::MemBuffer;
#[cfg(test)]
pub use batch::MemRecord;
pub use job::TraversalJob;
pub use params::ProcessParams;
pub use report::PassReport;
pub use routing::route;
pub(crate) use sizing::Sizing;

#[cfg(test)]
mod tests;
