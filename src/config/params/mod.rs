//! The command line, the query file, and the parameters a run derives from them.
mod cli;
mod queries;
mod run_params;
mod run_report;

pub use cli::{Cli, LogLevel};
pub use queries::read_query_csv;
pub use run_params::{EndOfTraversal, RunParams};
pub use run_report::RunReport;

#[cfg(test)]
mod tests;
