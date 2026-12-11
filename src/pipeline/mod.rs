//! Whole run after conversion:
//!
//! 1. the query intervals are split into groups of roughly equal width; per group one
//!    pass over all graphs, dedup in memory; complete results go straight to the output,
//!    evicted ones to the pass's shard files
//! 2. dedup the shard files of all passes that spilled and append them to the output

mod run;
mod run_params;
mod run_report;

pub use run::run;
pub use run_params::{EndOfTraversal, RunParams};
pub use run_report::RunReport;

#[cfg(test)]
mod tests;
