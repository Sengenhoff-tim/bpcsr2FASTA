//! Worker thread of a pass: searches jobs and batches the peptides per writer.

use anyhow::{Context, Result};
use crossbeam_channel::{Receiver, Sender};
use xxhash_rust::xxh64::xxh64;

use crate::{
    config::defaults::SEED,
    graph::TraversalContext,
    model::pack_codes_into,
    traversal::{MemBuffer, TraversalJob},
};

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
            job.inner,
            &mut path,
            &mut codes,
            &mut |_, codes| {
                pack_codes_into(&mut sequence_buffer, codes.iter().copied());
                let (hash, idx) = route(&sequence_buffer, n_writers);
                batches[idx].push(hash, acc, &sequence_buffer);
                if batches[idx].byte_len() >= batch_target_size {
                    let full = std::mem::replace(&mut batches[idx], take_empty(&rx_reuse)?);
                    txs_writer[idx]
                        .send(full)
                        .context("writer thread stopped early")?;
                }
                Ok(())
            },
        )?;
    }

    for (batch, tx) in batches.into_iter().zip(&txs_writer) {
        if !batch.is_empty() {
            tx.send(batch).context("writer thread stopped early")?;
        }
    }
    Ok(())
}

/// An empty batch buffer from the pool; blocks while the writers are behind.
fn take_empty(rx_reuse: &Receiver<MemBuffer>) -> Result<MemBuffer> {
    rx_reuse.recv().context("all writer threads stopped early")
}

/// Hash of a packed sequence, and the writer it goes to (of `n_writers`). Every copy of a
/// sequence must reach the same writer, so the route depends on the sequence alone. The
/// writer's table reuses the hash (bucket and tag), so it is computed once here.
#[inline]
fn route(sequence: &[u8], n_writers: usize) -> (u64, usize) {
    let hash = xxh64(sequence, SEED);
    (hash, writer_of(hash, n_writers))
}

/// Routes a sequence hash to its writer by its low bits; the table picks the bucket by
/// the top bits and the tag from bits 16..32.
#[inline]
fn writer_of(hash: u64, n_writers: usize) -> usize {
    (hash % n_writers as u64) as usize
}
