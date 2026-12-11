//! Configuration of a run: [`load`] (`load.rs`) parses the command line (`cli.rs`) and
//! reads the queries (`queries.rs`); `run_params.rs` derives the run parameters from them
//! and holds the run's report; [`tuning`] holds the internal tunables.
mod cli;
pub mod load;
mod queries;
mod run_params;
pub mod tuning;

pub use cli::{Cli, DEFAULT_LIMIT, DEFAULT_LOWER_BOUND, DEFAULT_UPPER_BOUND, LogLevel};
pub use load::Config;
pub use queries::read_query_csv;
pub use run_params::{EndOfTraversal, RunParams, RunReport};

#[cfg(test)]
mod tests;
