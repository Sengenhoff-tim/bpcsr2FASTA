use anyhow::{Context, Result};
use crossbeam_channel::{Receiver, Sender};
use xxhash_rust::xxh64::xxh64;

use crate::{
    process_graphs::utilities::{TraversalContext, TraversalJob, pack_codes_into},
    shared::MemBuffer,
};

pub const SEED: u64 = 0x1203012301203;

/// Routes a sequence hash to its writer. Every copy of a sequence goes to the same writer.
#[inline]
pub fn writer_of(hash: u64, n_writers: usize) -> usize {
    (hash % n_writers as u64) as usize
}

/// Traverses jobs and batches the results per writer. When the job channel closes (the
/// pass is traversed), sends the partially filled batches and returns.
pub fn worker_loop(
    rx_jobs: Receiver<TraversalJob>,
    rx_reuse: Receiver<MemBuffer>,
    txs_writer: Vec<Sender<MemBuffer>>,
    ctx: &TraversalContext,
    batch_target_size: usize,
) -> Result<()> {
    let n_writers = txs_writer.len();
    let mut batches: Vec<MemBuffer> = (0..n_writers)
        .map(|_| take_empty(&rx_reuse))
        .collect::<Result<_>>()?;
    let mut sequence_buffer: Vec<u8> = Vec::new();
    let mut codes: Vec<u8> = Vec::new();
    let mut path = Vec::new();

    for job in rx_jobs {
        let graph = &job.graph;
        let acc = graph.acc_id();
        graph.traverse_root_edges(
            ctx,
            job.root_edges,
            &mut path,
            &mut codes,
            &mut |_, codes| {
                pack_codes_into(&mut sequence_buffer, codes.iter().copied());
                let hash = xxh64(&sequence_buffer, SEED);
                let idx = writer_of(hash, n_writers);
                batches[idx].push(hash, acc, &sequence_buffer);
                if batches[idx].byte_len() >= batch_target_size {
                    let full = std::mem::replace(&mut batches[idx], take_empty(&rx_reuse)?);
                    txs_writer[idx].send(full).context("writer gone")?;
                }
                Ok(())
            },
        )?;
    }

    for (batch, tx) in batches.into_iter().zip(&txs_writer) {
        if !batch.is_empty() {
            tx.send(batch).context("writer gone")?;
        }
    }
    Ok(())
}

/// An empty batch buffer from the pool; blocks while the writers are behind.
fn take_empty(rx_reuse: &Receiver<MemBuffer>) -> Result<MemBuffer> {
    rx_reuse.recv().context("buffer pool closed")
}
