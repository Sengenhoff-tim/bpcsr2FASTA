//! Writer threads: each owns the dedup table for its share of the hash space.
//!
//! Records are deduplicated in memory; entries evicted from the table go to the
//! [`Spiller`]. At the end of a pass, entries of buckets that never evicted are
//! complete and go straight to the output; entries of evicting buckets are spilled as
//! well, so the final shard dedup can merge them with their evicted copies.

use std::{
    mem,
    path::Path,
    time::{Duration, Instant},
};

use anyhow::Result;
use crossbeam_channel::{Receiver, Sender};
use tracing::debug;

use super::Spiller;
use crate::{
    deduplicate_output::OutputSender,
    shared::{DedupTable, MemBuffer, OutputBatch, TableConfig, TableStats},
};

/// Size of the output batches sent at the end of a pass.
const OUTPUT_BATCH_BYTES: usize = 1 << 20;

#[derive(Debug, Default, Clone, Copy)]
pub struct WriterReport {
    /// whether anything of this pass was written to shard files
    pub spilled: bool,
    /// peptides sent directly to the output
    pub direct: u64,
    pub stats: TableStats,
}

/// State of one writer, kept between passes (a writer thread lives for one pass).
pub struct Writer {
    idx: usize,
    table: DedupTable,
    spiller: Spiller,
    /// table stats at the end of the previous pass
    stats_before: TableStats,
}

impl Writer {
    pub fn new(idx: usize, table: TableConfig, tmp_dir: &Path, n_shards: usize) -> Self {
        Self {
            idx,
            spiller: Spiller::new(tmp_dir, idx, n_shards),
            table: DedupTable::new(table),
            stats_before: TableStats::default(),
        }
    }

    /// Inserts batches until every worker is done, then finishes the pass. Emptied
    /// buffers go back to the workers on `tx_reuse`.
    pub fn run_pass(
        &mut self,
        rx: Receiver<MemBuffer>,
        tx_reuse: Sender<MemBuffer>,
        tx_out: &OutputSender,
    ) -> Result<WriterReport> {
        for batch in rx {
            self.insert(batch, &tx_reuse)?;
        }
        self.finish_pass(tx_out)
    }

    fn insert(&mut self, mut batch: MemBuffer, tx_reuse: &Sender<MemBuffer>) -> Result<()> {
        let spiller = &mut self.spiller;
        for rec in batch.iter() {
            self.table
                .insert(rec.hash, rec.seq, rec.acc, &mut |bucket, entry| {
                    spiller.write(bucket, &entry)
                })?;
        }
        batch.clear();
        // the workers may all be done already
        let _ = tx_reuse.send(batch);
        Ok(())
    }

    /// Drains the table: complete entries to the output, the rest to the spill files.
    fn finish_pass(&mut self, tx_out: &OutputSender) -> Result<WriterReport> {
        let start = Instant::now();
        // time blocked on a full output queue: high means the output thread is the limit
        let mut waited = Duration::ZERO;
        let mut send = |batch: OutputBatch| -> Result<()> {
            // formatting is this writer's own work; only the queue wait counts
            let formatted = tx_out.format(batch)?;
            let t = Instant::now();
            tx_out.send_formatted(formatted)?;
            waited += t.elapsed();
            Ok(())
        };
        let spiller = &mut self.spiller;
        let mut out = OutputBatch::default();
        let mut direct = 0u64;
        self.table.drain(|bucket, entry, evicted| {
            if evicted {
                return spiller.write(bucket, &entry);
            }
            out.push(&entry.seq, &entry.accs);
            direct += 1;
            if out.byte_len() >= OUTPUT_BATCH_BYTES {
                send(mem::take(&mut out))?;
            }
            Ok(())
        })?;
        if !out.is_empty() {
            send(out)?;
        }
        let spilled = self.spiller.finish_pass()?;

        let stats = self.pass_stats();
        debug!(
            "writer {}: {} new, {} duplicates, {} evicted ({} for the heap budget), {} direct; \
             drained in {:.1} s, {:.1} s of it waiting for the output",
            self.idx,
            stats.inserted,
            stats.hits,
            stats.evicted,
            stats.evicted_heap,
            direct,
            start.elapsed().as_secs_f64(),
            waited.as_secs_f64()
        );
        Ok(WriterReport {
            spilled,
            direct,
            stats,
        })
    }

    /// Table stats since the previous pass.
    fn pass_stats(&mut self) -> TableStats {
        let total = self.table.stats();
        let before = mem::replace(&mut self.stats_before, total);
        total.since(before)
    }
}
