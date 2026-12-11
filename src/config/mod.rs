//! Configuration of a run: [`load`] (`load.rs`) parses the command line (`cli.rs`) and
//! reads the queries (`queries.rs`); `run_params.rs` derives the run parameters from them
//! and holds the run's report; [`defaults`] holds every built-in value: the argument
//! defaults and the internal tunables.
mod cli;
pub mod defaults;
pub mod load;
mod queries;
mod run_params;

pub use cli::{Cli, LogLevel};
pub use load::Config;
pub use queries::read_query_csv;
pub use run_params::{EndOfTraversal, RunParams, RunReport};

#[cfg(test)]
mod tests;
