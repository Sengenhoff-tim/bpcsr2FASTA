use anyhow::Result;

use super::{Cli, read_query_csv};
use crate::model::{Interval, merge_intervals};

/// What a run is given: the command line and the query intervals.
pub struct Config {
    pub cli: Cli,
    /// within the global bounds (cut to them), sorted and merged
    pub intervals: Box<[Interval]>,
    /// query ranges wholly outside the global bounds, left out
    pub outside_bounds: usize,
}

impl Config {
    /// Reads the query file `cli` names. Called once logging runs, so that an error in the
    /// file is logged too.
    pub fn load(cli: Cli) -> Result<Config> {
        let queries = read_query_csv(&cli.queries, cli.lower_bound, cli.upper_bound)?;
        Ok(Config {
            cli,
            intervals: merge_intervals(queries.intervals),
            outside_bounds: queries.outside,
        })
    }
}
