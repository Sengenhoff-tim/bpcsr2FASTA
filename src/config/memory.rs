//! How `--memory` is split during the traversal: everything besides the dedup tables is
//! counted (the batch pool, the spill buffers, the read-ahead, the output queues) or, where
//! it can't be (graphs in flight, allocator overhead), covered by a headroom; the tables get
//! the rest. Too many threads for the memory leave the tables too little: an explicit
//! `--threads` is then an error, a detected count is lowered.

use anyhow::{Result, bail};
use tracing::{info, warn};

use crate::{
    config::defaults::{
        FILE_QUEUE_DEPTH, HEADROOM_BYTES, HEADROOM_PER_THREAD_BYTES, HEADROOM_PERCENT,
        MIN_TABLE_BYTES_PER_WRITER, OUTPUT_BATCH_BYTES, OUTPUT_QUEUE_DEPTH, READ_AHEAD_BLOCK_BYTES,
        READ_AHEAD_DEPTH, REORDER_BATCHES_PER_THREAD, SHARDS_PER_WRITER, SPILL_BUFFER_BYTES,
        WRITERS_PER_THREAD,
    },
    support::count,
};

const MIB: u64 = 1 << 20;

/// The split of `--memory` for one thread count, in bytes.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct MemoryPlan {
    pub threads: usize,
    /// all dedup tables together: what is left
    pub tables: u64,
    /// worker → writer batch buffers: one per (worker, writer) pair plus one per writer
    pub batch_pool: u64,
    /// the spill buffers of all writers at their most shards
    pub spill_buffers: u64,
    /// read-ahead blocks of the input
    pub read_ahead: u64,
    /// formatted batches queued for the output and its file threads, and waiting in the
    /// output thread's reorder map
    pub output: u64,
    /// what isn't counted: graphs in flight, allocator overhead, small structures
    pub headroom: u64,
}

impl MemoryPlan {
    /// The split of `memory` for `threads` worker threads and batches of `batch_bytes`;
    /// `None` if the tables would get less than [`MIN_TABLE_BYTES_PER_WRITER`] per writer.
    pub fn new(memory: u64, threads: usize, batch_bytes: usize) -> Option<Self> {
        let threads = threads.max(1);
        let t = threads as u64;
        let writers = WRITERS_PER_THREAD as u64 * t;
        let batch_pool = (t * writers + writers) * batch_bytes as u64;
        let spill_buffers = writers * (SHARDS_PER_WRITER * SPILL_BUFFER_BYTES) as u64;
        // the reader fills one block while `READ_AHEAD_DEPTH` wait for the parser
        let read_ahead = ((READ_AHEAD_DEPTH + 1) * READ_AHEAD_BLOCK_BYTES) as u64;
        // an upper bound: a formatted batch (FASTA text and ids, maybe gzipped) is at most
        // ~3x the packed records it holds, and each file queue holds only one of its two
        // parts. The output thread's reorder map grows with the senders (measured)
        let batches =
            OUTPUT_QUEUE_DEPTH + 2 * FILE_QUEUE_DEPTH + REORDER_BATCHES_PER_THREAD * threads;
        let output = (batches * 3 * OUTPUT_BATCH_BYTES) as u64;
        let headroom =
            HEADROOM_BYTES + t * HEADROOM_PER_THREAD_BYTES + memory / 100 * HEADROOM_PERCENT;
        let besides = batch_pool + spill_buffers + read_ahead + output + headroom;
        let tables = memory.checked_sub(besides)?;
        (tables >= writers * MIN_TABLE_BYTES_PER_WRITER).then_some(Self {
            threads,
            tables,
            batch_pool,
            spill_buffers,
            read_ahead,
            output,
            headroom,
        })
    }

    /// The most threads whose plan fits into `memory`, 0 if not even one does.
    pub fn max_threads(memory: u64, batch_bytes: usize) -> usize {
        // what is reserved grows with the thread count, so the fitting counts are 1..=max
        let (mut fits, mut too_many) = (0usize, 1usize);
        while Self::new(memory, too_many, batch_bytes).is_some() {
            fits = too_many;
            too_many *= 2;
        }
        while too_many - fits > 1 {
            let mid = fits + (too_many - fits) / 2;
            if Self::new(memory, mid, batch_bytes).is_some() {
                fits = mid;
            } else {
                too_many = mid;
            }
        }
        fits
    }

    /// The plan for `threads` (`explicit` if given by `--threads`). Too many for the memory
    /// is an error if explicit, else they are lowered to the most that fit, with a warning.
    pub fn for_threads(
        memory: u64,
        threads: usize,
        explicit: bool,
        batch_bytes: usize,
    ) -> Result<Self> {
        if let Some(plan) = Self::new(memory, threads, batch_bytes) {
            return Ok(plan);
        }
        let gib = memory >> 30;
        let max = Self::max_threads(memory, batch_bytes);
        let need = |t: usize| {
            let t = t.max(1) as u64;
            WRITERS_PER_THREAD as u64 * t * MIN_TABLE_BYTES_PER_WRITER
        };
        if max == 0 {
            bail!(
                "--memory {gib} GiB is too small even for 1 worker thread: the batch pool, \
                 buffers and headroom leave the dedup tables less than {} MiB",
                need(1) / MIB
            );
        }
        if explicit {
            bail!(
                "--threads {threads} is too many for --memory {gib} GiB: the batch pool \
                 ({} buffers, growing with threads²), buffers and headroom would leave the \
                 dedup tables less than {} MiB; at most {} fit, or raise --memory",
                2 * threads * threads + 2 * threads,
                need(threads) / MIB,
                count(max, "thread")
            );
        }
        warn!(
            "CONFIG: {} detected, but --memory {gib} GiB holds the batch pool and dedup tables \
             of at most {max}; running {}",
            count(threads, "processor"),
            count(max, "worker thread")
        );
        Ok(Self::new(memory, max, batch_bytes).expect("max_threads fits"))
    }

    /// One line of how `memory` is split.
    pub fn log(&self, memory: u64) {
        let percent = |bytes: u64| bytes as f64 * 100.0 / memory as f64;
        info!(
            "MEMORY: dedup tables {} MiB ({:.1}% of --memory); batch pool {} MiB, spill \
             buffers {} MiB, read-ahead {} MiB, output queues {} MiB, headroom {} MiB",
            self.tables / MIB,
            percent(self.tables),
            self.batch_pool / MIB,
            self.spill_buffers / MIB,
            self.read_ahead / MIB,
            self.output / MIB,
            self.headroom / MIB
        );
    }
}
