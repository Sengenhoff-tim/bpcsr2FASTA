//! Writer thread of a pass: inserts the workers' batches into its [`Partition`], then
//! drains it to the output.

use std::time::{Duration, Instant};

use anyhow::Result;
use crossbeam_channel::{Receiver, Sender};
use tracing::debug;

use crate::{
    dedup::{Partition, PartitionReport},
    output::{OutputBatch, OutputSender},
    traversal::WorkerBatch,
};

/// Inserts batches until every worker is done, then finishes the pass. Emptied buffers go
/// back to the workers on `tx_reuse`.
pub fn writer_loop(
    idx: usize,
    partition: &mut Partition,
    rx: Receiver<WorkerBatch>,
    tx_reuse: Sender<WorkerBatch>,
    tx_out: &OutputSender,
) -> Result<PartitionReport> {
    for mut batch in rx {
        for rec in batch.iter() {
            partition.insert(rec.hash, rec.seq, rec.acc)?;
        }
        batch.clear();
        // the workers may all be done already
        let _ = tx_reuse.send(batch);
    }

    // at its largest now: only evictions shrink it
    let heap = partition.heap_bytes();
    let start = Instant::now();
    // time blocked on a full output queue: high means the output thread is the limit
    let mut waited = Duration::ZERO;
    let report = partition.finish_pass(|batch: OutputBatch| {
        // formatting is this writer's own work; only the queue wait counts
        let formatted = tx_out.format(batch)?;
        let t = Instant::now();
        tx_out.send_formatted(formatted)?;
        waited += t.elapsed();
        Ok(())
    })?;
    let stats = report.stats;
    debug!(
        "WRITER {idx}: {} new, {} duplicates, {} evicted ({} for the heap budget), heap {} MiB; \
         {} to the output directly; drained in {:.1} s, {:.1} s of it waiting for the output \
         queue",
        stats.inserted,
        stats.hits,
        stats.evicted,
        stats.evicted_heap,
        heap >> 20,
        report.direct,
        start.elapsed().as_secs_f64(),
        waited.as_secs_f64()
    );
    Ok(report)
}
