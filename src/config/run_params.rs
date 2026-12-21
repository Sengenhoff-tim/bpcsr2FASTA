use std::path::PathBuf;

use tracing::info;

use crate::{
    config::defaults::{
        BATCH_MEMORY_PERCENT, GIB, SHARD_DEDUP_MEMORY_PERCENT, SPILL_BUFFER_PERCENT,
        TABLE_MEMORY_PERCENT,
    },
    graph::PathLimits,
    output::OutputStats,
    support::count,
    traversal::TraversalParams,
};

use super::Cli;

#[derive(Debug, Clone)]
pub struct RunParams {
    pub outdir: PathBuf,
    /// gzip level of the output files, if zipped
    pub zip: Option<u32>,
    /// traversal passes over all graphs, each keeping its share of the sequences
    pub passes: usize,
    /// keep the graphs of the first pass for the later ones (memory from the tables' share)
    pub keep_graphs: bool,
    pub traversal: TraversalParams,
    /// all memory the run may use (`--memory`)
    pub memory: u64,
    /// memory for the final shard dedup when the dedup tables are freed first
    pub dedup_budget: u64,
    /// the process ends right after the run, so the dedup tables may be left to the process
    /// exit (see [`Self::end_of_traversal`]). Off for callers that run several times in one
    /// process (tests).
    pub exit_after_run: bool,
}

impl RunParams {
    /// Splits `--memory` into the tables' and the batches' share during traversal and
    /// the shard dedup's share at the end (see `config::defaults`).
    pub fn from_cli(cli: &Cli) -> Self {
        let memory = cli.memory as u64 * GIB;
        let share = |percent: u64| memory / 100 * percent;
        Self {
            outdir: cli.outdir.clone(),
            zip: (!cli.no_zip).then_some(cli.zip_level),
            passes: cli.passes as usize,
            keep_graphs: !cli.no_keep_graphs,
            traversal: TraversalParams {
                threads: worker_threads(cli.threads),
                limits: PathLimits {
                    variants: cli.max_variants,
                    ptms: cli.max_ptms,
                    missed_cleavages: cli.max_missed_cleavages,
                },
                bucket_size: cli.bucket_size as usize,
                table_budget: share(TABLE_MEMORY_PERCENT) as usize,
                batch_budget: share(BATCH_MEMORY_PERCENT) as usize,
                spill_budget: share(SPILL_BUFFER_PERCENT) as usize,
                max_file_handles: cli.max_file_handles,
                keep_graphs_up_to: None,
            },
            memory,
            dedup_budget: share(SHARD_DEDUP_MEMORY_PERCENT),
            exit_after_run: true,
        }
    }

    /// What happens to the dedup tables after the traversal. `spill_need` is the memory
    /// the shard dedup needs on all threads without splitting (see `spill_need`), `None` if
    /// nothing spilled.
    ///
    /// Freeing the tables visits every entry (~7 s for ~88 GB), while the kernel reclaims
    /// leaked pages at exit without touching them. So they are freed only when the shard
    /// dedup needs their memory: when it does not fit into the memory the tables leave
    /// free. Callers that run several times in one process always free them.
    pub fn end_of_traversal(&self, spill_need: Option<u64>) -> EndOfTraversal {
        let free_all = EndOfTraversal {
            free_tables: true,
            dedup_budget: self.dedup_budget,
        };
        if !self.exit_after_run {
            return free_all;
        }
        let beside_tables = self
            .memory
            .saturating_sub(self.traversal.table_budget as u64);
        match spill_need {
            None => EndOfTraversal {
                free_tables: false,
                dedup_budget: 0,
            },
            Some(need) if need <= beside_tables => EndOfTraversal {
                free_tables: false,
                dedup_budget: beside_tables,
            },
            Some(_) => free_all,
        }
    }
}

/// `--threads` if given, else the processors this process may use.
fn worker_threads(arg: Option<u64>) -> usize {
    match arg {
        Some(n) => {
            info!("CONFIG: {} (--threads)", count(n, "worker thread"));
            n as usize
        }
        None => {
            let n = std::thread::available_parallelism().map_or(1, |n| n.get());
            info!("CONFIG: {} (detected)", count(n, "worker thread"));
            n
        }
    }
}

/// See [`RunParams::end_of_traversal`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct EndOfTraversal {
    pub free_tables: bool,
    /// memory for the shard dedup
    pub dedup_budget: u64,
}

/// Summary of a whole run.
#[derive(Debug, Default, Clone, Copy)]
pub struct RunReport {
    pub intervals: usize,
    /// traversal passes over all graphs
    pub passes: usize,
    /// whether entries were spilled to disk and deduplicated from there
    pub spilled: bool,
    /// peptides written to the output straight from the dedup tables; the others
    /// (`output.peptides - direct`) came from the merge of the spill files
    pub direct: u64,
    pub output: OutputStats,
}
