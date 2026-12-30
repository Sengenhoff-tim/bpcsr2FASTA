//! Worker thread of a pass: searches jobs and batches the peptides per writer, keeping
//! only the peptides of its pass when passes split the sequences ([`PassFilter`]).

use std::time::Instant;

use anyhow::{Result, ensure};
use crossbeam_channel::{Receiver, Sender};
use xxhash_rust::xxh64::xxh64;

use crate::{
    config::defaults::SEED,
    graph::TraversalContext,
    model::pack_codes_into,
    support::StoppedEarly,
    traversal::{TraversalJob, WorkerBatch, batch::MAX_SEQ_BYTES},
};

/// The part of the sequences a pass keeps when the passes split the sequences: those
/// whose hash falls into part `index` of `count` (see [`pass_of`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct PassFilter {
    pub index: usize,
    pub count: usize,
}

impl PassFilter {
    #[inline]
    fn keeps(self, hash: u64) -> bool {
        pass_of(hash, self.count) == self.index
    }
}

/// Traverses jobs and batches the results per writer, only those `filter` keeps if
/// given. When the job channel closes (the pass is traversed), sends the partially filled
/// batches and returns when it ran out of jobs.
pub fn worker_loop(
    rx_jobs: Receiver<TraversalJob>,
    rx_reuse: Receiver<WorkerBatch>,
    txs_writer: Vec<Sender<WorkerBatch>>,
    ctx: &TraversalContext,
    filter: Option<PassFilter>,
) -> Result<Instant> {
    let n_writers = txs_writer.len();
    let mut batches: Vec<WorkerBatch> = (0..n_writers)
        .map(|_| take_empty(&rx_reuse))
        .collect::<Result<_>>()?;
    let mut sequence_buffer: Vec<u8> = Vec::new();
    let mut codes: Vec<u8> = Vec::new();
    let mut path = Vec::new();

    for job in rx_jobs {
        let graph = &job.graph;
        let acc = graph.acc_id();
        graph.traverse_units(ctx, job.units(), &mut path, &mut codes, &mut |_, codes| {
            pack_codes_into(&mut sequence_buffer, codes.iter().copied());
            let (hash, idx) = route(&sequence_buffer, n_writers);
            if filter.is_some_and(|f| !f.keeps(hash)) {
                return Ok(());
            }
            if !batches[idx].fits(sequence_buffer.len()) {
                make_room(
                    &mut batches[idx],
                    sequence_buffer.len(),
                    &rx_reuse,
                    &txs_writer[idx],
                    idx,
                )?;
            }
            batches[idx].push(hash, acc, &sequence_buffer);
            Ok(())
        })?;
    }
    let done = Instant::now();

    for (idx, (batch, tx)) in batches.into_iter().zip(&txs_writer).enumerate() {
        if !batch.is_empty() {
            tx.send(batch)
                .map_err(|_| StoppedEarly::error(format!("writer {idx} thread")))?;
        }
    }
    Ok(done)
}

/// Sends `batch` to writer `idx` and takes an empty one, when a record of `seq_len` bytes
/// doesn't fit. An empty batch takes it anyway (and grows), so a record never waits.
#[cold]
#[inline(never)]
fn make_room(
    batch: &mut WorkerBatch,
    seq_len: usize,
    rx_reuse: &Receiver<WorkerBatch>,
    tx: &Sender<WorkerBatch>,
    idx: usize,
) -> Result<()> {
    ensure!(
        seq_len <= MAX_SEQ_BYTES,
        "a peptide packs into {seq_len} bytes, more than a batch record holds \
         ({MAX_SEQ_BYTES}); lower --upper_bound"
    );
    if batch.is_empty() {
        return Ok(());
    }
    let full = std::mem::replace(batch, take_empty(rx_reuse)?);
    tx.send(full)
        .map_err(|_| StoppedEarly::error(format!("writer {idx} thread")))?;
    Ok(())
}

/// An empty batch buffer from the pool; blocks while the writers are behind.
fn take_empty(rx_reuse: &Receiver<WorkerBatch>) -> Result<WorkerBatch> {
    rx_reuse
        .recv()
        .map_err(|_| StoppedEarly::error("every writer thread"))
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
pub(super) fn writer_of(hash: u64, n_writers: usize) -> usize {
    (hash % n_writers as u64) as usize
}

/// Part (of `count`) of the sequences a sequence hash belongs to, when passes split the
/// sequences. Every bit of the hash is already in use: the low bits pick the writer, bits
/// 8..32 the victim slot and tag, the top bits the bucket. Taking the part from any of
/// them would leave writers or buckets unused within a pass, so the hash is mixed first
/// (splitmix64 finalizer, a bijection whose top bits depend on every input bit) and the
/// part taken from the top bits of the mix.
#[inline]
pub(super) fn pass_of(hash: u64, count: usize) -> usize {
    let mut x = hash;
    x = (x ^ (x >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    x = (x ^ (x >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    x ^= x >> 31;
    ((x as u128 * count as u128) >> 64) as usize
}
