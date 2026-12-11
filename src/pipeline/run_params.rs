use std::path::PathBuf;

use crate::{parameters::Cli, process_graphs::ProcessParams};

const GIB: u64 = 1024 * 1024 * 1024;

#[derive(Debug, Clone)]
pub struct RunParams {
    pub outdir: PathBuf,
    pub zip: bool,
    /// number of groups the query intervals are split into, one traversal pass each
    pub passes: usize,
    pub process: ProcessParams,
    /// all memory the run may use (`--avail_memory`)
    pub memory: u64,
    /// memory for the final shard dedup when the dedup tables are freed first
    pub dedup_budget: u64,
    /// the process ends right after the run, so the dedup tables may be left to the process
    /// exit (see [`Self::end_of_traversal`]). Off for callers that run several times in one
    /// process (tests).
    pub exit_after_run: bool,
}

impl RunParams {
    /// Splits `avail_memory`: 80% dedup tables and at most 5% worker batches during
    /// traversal (the rest is headroom for graphs in flight, spill encoders and allocator
    /// overhead); 70% for the final shard dedup (the tables are freed by then).
    pub fn from_cli(cli: &Cli) -> Self {
        let memory = cli.avail_memory as u64 * GIB;
        let share = |percent: u64| (memory / 100 * percent) as usize;
        Self {
            outdir: cli.outdir_path.clone(),
            zip: cli.zip,
            passes: cli.passes as usize,
            process: ProcessParams {
                threads: cli.avail_processors,
                max_vars: cli.max_vars,
                max_ptms: cli.max_ptms,
                max_cleavages: cli.max_cleavages,
                bucket_size: cli.bucket_size as usize,
                table_budget: share(80),
                batch_budget: share(5),
                max_handles: cli.max_handles,
            },
            memory,
            dedup_budget: memory / 100 * 70,
            exit_after_run: true,
        }
    }

    /// What happens to the dedup tables after the traversal. `spill_need` is the estimated
    /// memory of the shard dedup (see `dedup_spilled`), `None` if nothing spilled.
    ///
    /// Freeing the tables visits every entry (~7 s for ~88 GB), while the kernel reclaims
    /// leaked pages at exit without touching them. So they are freed only when the shard
    /// dedup needs their memory: when its whole input does not fit into the memory the
    /// tables leave free. Callers that run several times in one process always free them.
    pub fn end_of_traversal(&self, spill_need: Option<u64>) -> EndOfTraversal {
        let free_all = EndOfTraversal {
            free_tables: true,
            dedup_budget: self.dedup_budget,
        };
        if !self.exit_after_run {
            return free_all;
        }
        let beside_tables = self.memory.saturating_sub(self.process.table_budget as u64);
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

/// See [`RunParams::end_of_traversal`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct EndOfTraversal {
    pub free_tables: bool,
    /// memory for the shard dedup
    pub dedup_budget: u64,
}
