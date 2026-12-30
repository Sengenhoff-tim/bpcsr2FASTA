//! Configuration of a run: the command line (`cli.rs`) and [`load`] (`load.rs`), which reads
//! the queries it names (`queries.rs`); `run_params.rs` derives the run parameters from them
//! (`memory.rs`: how `--memory` is split) and holds the run's report; [`defaults`] holds
//! every built-in value: the argument defaults and the internal tunables.
mod cli;
pub mod defaults;
pub mod load;
mod memory;
mod queries;
mod run_params;

pub use cli::{Cli, LogLevel};
pub use load::Config;
pub use memory::MemoryPlan;
pub use queries::{QueryFile, read_query_csv};
pub use run_params::{EndOfTraversal, RunParams, RunReport};

#[cfg(test)]
mod tests;
