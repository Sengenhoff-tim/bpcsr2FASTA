//! The parameters of the traversal ([`TraversalParams`]) and the thread counts, queue depths
//! and buffer sizes derived from them.

use tracing::debug;

use crate::{
    config::defaults::{
        JOBS_PER_THREAD, MAX_BATCH_BYTES, MIN_BATCH_BYTES, SHARDS_PER_WRITER, SPILL_BUFFER_BYTES,
        WRITERS_PER_THREAD,
    },
    dedup::TableConfig,
    graph::PathLimits,
};

/// Sizing and limits of the traversal pipeline.
#[derive(Debug, Clone)]
pub struct TraversalParams {
    /// worker threads
    pub threads: usize,
    pub limits: PathLimits,
    /// entries per dedup bucket
    pub bucket_size: usize,
    /// memory for all dedup tables together
    pub table_budget: usize,
    /// upper bound for the worker → writer batch pool (buffers are at most
    /// [`MAX_BATCH_BYTES`] each)
    pub batch_budget: usize,
    /// upper bound for the spill buffers of all writers ([`SPILL_BUFFER_BYTES`] per shard
    /// file), which caps the default shard count
    pub spill_budget: usize,
    /// open spill files over all writers; defaults to
    /// [`FILE_HANDLE_PERCENT`](crate::config::defaults::FILE_HANDLE_PERCENT) of the
    /// process limit
    pub max_file_handles: Option<u32>,
    /// keep the graphs the first pass reads in memory for the later passes, up to this
    /// many bytes (reserved out of `table_budget`); beyond it they are dropped
    pub keep_graphs_up_to: Option<usize>,
}

#[derive(Debug, Clone, Copy)]
pub(crate) struct Sizing {
    /// workers
    pub threads: usize,
    pub n_writers: usize,
    /// bound of the job channel
    pub queue_depth: usize,
    /// batch buffers: one per worker and writer, plus a spare per writer in flight
    pub pool_size: usize,
    pub batch_bytes: usize,
    pub table: TableConfig,
    /// spill files per writer and pass, each with a [`SPILL_BUFFER_BYTES`] buffer
    pub n_shards: usize,
}

impl Sizing {
    pub fn new(params: &TraversalParams) -> Self {
        let threads = params.threads.max(1);
        let n_writers = WRITERS_PER_THREAD * threads;
        let pool_size = threads * n_writers + n_writers;
        // a given handle count is used as is; by default SHARDS_PER_WRITER, within the
        // handle limit and the spill buffers' memory
        let n_shards = match params.max_file_handles {
            Some(n) => n as usize / n_writers,
            None => (sys_open_files() as usize)
                .min(params.spill_budget / SPILL_BUFFER_BYTES)
                .div_euclid(n_writers)
                .min(SHARDS_PER_WRITER),
        }
        .max(1);
        Self {
            threads,
            n_writers,
            queue_depth: threads * JOBS_PER_THREAD,
            pool_size,
            // the pool grows with threads², so the budget only caps it
            batch_bytes: (params.batch_budget / pool_size).clamp(MIN_BATCH_BYTES, MAX_BATCH_BYTES),
            table: TableConfig::from_budget(params.table_budget / n_writers, params.bucket_size),
            n_shards,
        }
    }

    pub fn log(&self) {
        debug!(
            "SIZING: {} writers x {} buckets x {} entries ({} MiB slots + {} MiB heap each); \
             {} batch buffers x {} KiB; {} spill files per writer",
            self.n_writers,
            self.table.n_buckets,
            self.table.bucket_size,
            self.table.fixed_bytes() >> 20,
            self.table.heap_budget >> 20,
            self.pool_size,
            self.batch_bytes >> 10,
            self.n_shards
        );
    }
}

/// [`FILE_HANDLE_PERCENT`](crate::config::defaults::FILE_HANDLE_PERCENT) of the process' file handle limit.
#[cfg(unix)]
fn sys_open_files() -> u32 {
    use nix::sys::resource::{Resource, getrlimit};

    use crate::config::defaults::{
        FALLBACK_FILE_HANDLES, FILE_HANDLE_PERCENT, MAX_FILE_HANDLES, MIN_FILE_HANDLES,
    };

    match getrlimit(Resource::RLIMIT_NOFILE) {
        Ok((soft, _)) => {
            (soft * FILE_HANDLE_PERCENT / 100).clamp(MIN_FILE_HANDLES, MAX_FILE_HANDLES) as u32
        }
        Err(_) => FALLBACK_FILE_HANDLES,
    }
}

#[cfg(windows)]
fn sys_open_files() -> u32 {
    crate::config::defaults::WINDOWS_FILE_HANDLES
}
