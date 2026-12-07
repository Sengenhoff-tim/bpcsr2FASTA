//! Spawning the threads of one pass, last stage first so every stage gets its receivers.
//!
//! Every function takes the channel ends it hands out by value, so the coordinator keeps
//! none of them: a stage ends when all senders of its input are gone, which happens in
//! pipeline order once the coordinator closes the graph channel.
//!
//! A thread that fails ends the process (see [`spawn`]): the failures that occur here (a
//! full disk while spilling, a closed output) can't be recovered within the run, and
//! unwinding the pass instead could deadlock (batch buffers queued for a failed writer
//! are lost while the other writers keep the pool open). Builds abort on panic (tests
//! unwind) for the same reason.

use std::thread::{self, Scope, ScopedJoinHandle};

use anyhow::{Error, Result, anyhow};
use crossbeam_channel::{Receiver, Sender, bounded, unbounded};

use super::sizing::Sizing;
use crate::{
    deduplicate_output::OutputSender,
    process_graphs::{
        graph::ProteinGraph,
        io::AccessionNames,
        threading::{Writer, WriterReport, dispatcher_loop, worker_loop},
        utilities::{TraversalContext, TraversalJob},
    },
    shared::MemBuffer,
};

pub(super) type Handle<'s, T> = ScopedJoinHandle<'s, T>;
/// The input of a stage and the handles of its threads.
type Stage<'s, Tx, T> = (Tx, Vec<Handle<'s, T>>);

/// Spawns `f` as a named thread of the pass. If `f` fails, the process exits.
fn spawn<'s, T: Send + 's>(
    s: &'s Scope<'s, '_>,
    name: String,
    f: impl FnOnce() -> Result<T> + Send + 's,
) -> Result<Handle<'s, T>> {
    thread::Builder::new()
        .name(name.clone())
        .spawn_scoped(s, move || f().unwrap_or_else(|e| exit_on(&name, &e)))
        .map_err(|e| anyhow!("failed to spawn thread: {e}"))
}

/// Reports the failure of thread `name` and exits. The log is written by a background
/// thread that `exit` doesn't wait for, so the reason goes to stderr first.
fn exit_on(name: &str, e: &Error) -> ! {
    eprintln!("error: {name}: {e:#}");
    tracing::error!("{name}: {e:#}");
    std::process::exit(1)
}

/// Joins every handle; returns the results, or the first error.
pub(super) fn join_all<T>(handles: Vec<Handle<'_, T>>) -> Result<Vec<T>> {
    let mut results = Vec::with_capacity(handles.len());
    let mut first_err = None;
    for handle in handles {
        match handle.join() {
            Ok(v) => results.push(v),
            // only with unwinding panics (tests); release builds abort
            Err(_) => {
                first_err.get_or_insert(anyhow!("pipeline thread panicked"));
            }
        }
    }
    first_err.map_or(Ok(results), Err)
}

/// Pool of batch buffers shared by workers (take empty ones) and writers (return them).
/// Its size bounds the batches in flight: workers block while writers are behind.
pub(super) fn batch_pool(sizing: &Sizing) -> Result<(Sender<MemBuffer>, Receiver<MemBuffer>)> {
    let (tx, rx) = bounded::<MemBuffer>(sizing.pool_size);
    for _ in 0..sizing.pool_size {
        tx.send(MemBuffer::with_capacity(sizing.batch_bytes))?;
    }
    Ok((tx, rx))
}

/// One writer thread per share of the hash space. Returns the writers' inboxes.
pub(super) fn spawn_writers<'s>(
    s: &'s Scope<'s, '_>,
    writers: &'s mut [Writer],
    tx_reuse: Sender<MemBuffer>,
    tx_out: &'s OutputSender,
) -> Result<Stage<'s, Vec<Sender<MemBuffer>>, WriterReport>> {
    let mut txs = Vec::with_capacity(writers.len());
    let mut handles = Vec::with_capacity(writers.len());
    for (idx, writer) in writers.iter_mut().enumerate() {
        let (tx, rx) = unbounded::<MemBuffer>();
        let tx_reuse = tx_reuse.clone();
        handles.push(spawn(s, format!("writer {idx}"), move || {
            writer.run_pass(rx, tx_reuse, tx_out)
        })?);
        txs.push(tx);
    }
    Ok((txs, handles))
}

/// Workers traverse jobs. Returns the job sender.
pub(super) fn spawn_workers<'s>(
    s: &'s Scope<'s, '_>,
    sizing: &Sizing,
    ctx: &'s TraversalContext,
    txs_writer: Vec<Sender<MemBuffer>>,
    rx_reuse: Receiver<MemBuffer>,
) -> Result<Stage<'s, Sender<TraversalJob>, ()>> {
    let (tx_jobs, rx_jobs) = bounded::<TraversalJob>(sizing.queue_depth);
    let batch_bytes = sizing.batch_bytes;
    let handles = (0..sizing.threads)
        .map(|idx| {
            let (rx_jobs, rx_reuse, txs_writer) =
                (rx_jobs.clone(), rx_reuse.clone(), txs_writer.clone());
            spawn(s, format!("worker {idx}"), move || {
                worker_loop(rx_jobs, rx_reuse, txs_writer, ctx, batch_bytes)
            })
        })
        .collect::<Result<_>>()?;
    Ok((tx_jobs, handles))
}

/// Dispatchers split graphs into jobs. Returns the graph sender.
pub(super) fn spawn_dispatchers<'s>(
    s: &'s Scope<'s, '_>,
    sizing: &Sizing,
    ctx: &'s TraversalContext,
    jobs_per_graph: usize,
    accessions: &'s AccessionNames,
    tx_jobs: Sender<TraversalJob>,
) -> Result<Stage<'s, Sender<ProteinGraph>, ()>> {
    let (tx_graphs, rx_graphs) = bounded::<ProteinGraph>(sizing.queue_depth);
    let handles = (0..sizing.threads)
        .map(|idx| {
            let (rx_graphs, tx_jobs) = (rx_graphs.clone(), tx_jobs.clone());
            spawn(s, format!("dispatcher {idx}"), move || {
                dispatcher_loop(rx_graphs, tx_jobs, ctx, jobs_per_graph, accessions)
            })
        })
        .collect::<Result<_>>()?;
    Ok((tx_graphs, handles))
}
