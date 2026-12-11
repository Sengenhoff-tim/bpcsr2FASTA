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
    /// memory for the final shard dedup
    pub dedup_budget: u64,
    /// the process ends right after the run: if nothing spilled, the dedup tables are left
    /// to the process exit instead of being dropped (saves visiting every entry). Off for
    /// callers that run several times in one process (tests).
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
                jobs_per_graph: 10 * cli.avail_processors,
            },
            dedup_budget: memory / 100 * 70,
            exit_after_run: true,
        }
    }
}
