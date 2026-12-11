//! Thread counts, queue depths and buffer sizes derived from [`ProcessParams`].

use crate::config::tuning::{
    JOBS_PER_THREAD, MAX_BATCH_BYTES, MIN_BATCH_BYTES, WRITERS_PER_THREAD,
};
use tracing::debug;

use super::ProcessParams;
use crate::shared::TableConfig;

#[derive(Debug, Clone, Copy)]
pub(super) struct Sizing {
    /// workers
    pub threads: usize,
    pub n_writers: usize,
    /// bound of the job channel
    pub queue_depth: usize,
    /// batch buffers: one per worker and writer, plus a spare per writer in flight
    pub pool_size: usize,
    pub batch_bytes: usize,
    pub table: TableConfig,
    /// spill files per writer and interval
    pub n_shards: usize,
}

impl Sizing {
    pub fn new(params: &ProcessParams) -> Self {
        let threads = params.threads.max(1);
        let n_writers = WRITERS_PER_THREAD * threads;
        let pool_size = threads * n_writers + n_writers;
        let handles = params.max_handles.unwrap_or_else(sys_open_files) as usize;
        let n_shards = (handles / n_writers).max(1);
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
            "dedup tables: {} writers x {} buckets x {} entries ({} MiB fixed, {} MiB heap each); \
             batches: {} x {} KiB; spill: {} shards per writer",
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

/// [`FILE_HANDLE_PERCENT`] of the process' file handle limit.
#[cfg(unix)]
fn sys_open_files() -> u32 {
    use nix::sys::resource::{Resource, getrlimit};

    use crate::config::tuning::{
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
    crate::config::tuning::WINDOWS_FILE_HANDLES
}
