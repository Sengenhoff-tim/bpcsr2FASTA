use anyhow::Result;
use clap::Parser;

use super::{Cli, read_query_csv};
use crate::model::{Interval, merge_intervals};

/// What a run is given: the command line and the query intervals.
pub struct Config {
    pub cli: Cli,
    /// clamped to the global bounds, sorted and merged
    pub intervals: Box<[Interval]>,
}

impl Config {
    /// Parses the command line and reads the query file it names.
    pub fn from_args() -> Result<Config> {
        let cli = Cli::parse();
        let intervals = read_query_csv(&cli.query_input_path, cli.lower_bound, cli.upper_bound)?;
        Ok(Config {
            cli,
            intervals: merge_intervals(intervals),
        })
    }
}
