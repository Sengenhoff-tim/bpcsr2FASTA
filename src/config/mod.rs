//! Configuration of a run: [`load`] (`load.rs`) parses the command line and reads the
//! queries; [`params`] derives the run parameters from them; [`tuning`] holds the internal
//! tunables.
pub mod load;
pub mod params;
pub mod tuning;

pub use load::Config;
pub use params::{Cli, EndOfTraversal, LogLevel, RunParams, RunReport, read_query_csv};

#[cfg(test)]
mod tests;
