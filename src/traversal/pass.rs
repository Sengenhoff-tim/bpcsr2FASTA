//! The orchestrator of the traversal ([`Traversal`]): it allocates the writers' dedup
//! partitions once, then runs one pass per interval group. A pass spawns the threads
//! (`stages.rs`), reads the graphs on the calling thread (`reader.rs`), joins the workers
//! and then the writers, and sums their reports ([`PassReport`]).

use std::{path::Path, sync::Arc, thread, time::Instant};

use anyhow::{Result, anyhow, ensure};
use tracing::{debug, info, warn};

use super::{
    PassFilter, TraversalParams,
    reader::{KeptGraphs, read_graphs, send_kept_graphs},
    sizing::Sizing,
    stages,
};
use crate::{
    dedup::{Partition, PartitionReport, ShardFile, TableStats},
    graph::{MAX_PTMS, MAX_VARIANTS, PathLimits, ProteinGraph, TraversalContext},
    input::BpcsrFile,
    model::{Interval, QueryIndex},
    output::OutputSender,
    support::{count, join_all},
};

/// Runs traversal passes. The threads of a pass live only for that pass; the writers'
/// dedup tables and spill files persist between passes, and with `keep_graphs_up_to` so
/// do the graphs the first pass read (if they fit).
pub struct Traversal {
    limits: PathLimits,
    sizing: Sizing,
    source: Arc<BpcsrFile>,
    tx_out: OutputSender,
    partitions: Vec<Partition>,
    /// keep the graphs of the first pass, up to this many bytes
    keep_graphs_up_to: Option<usize>,
    /// the graphs of the first pass, in file order, once it kept them
    kept: Option<Vec<Arc<ProteinGraph>>>,
    /// passes run so far
    pass: usize,
}

impl Traversal {
    /// Allocates the dedup tables. [`Self::finish`] (or dropping the traversal)
    /// releases its output sender.
    pub fn new(
        params: &TraversalParams,
        source: Arc<BpcsrFile>,
        tmp_dir: &Path,
        tx_out: OutputSender,
    ) -> Result<Self> {
        let limits = params.limits;
        ensure!(
            limits.variants <= MAX_VARIANTS,
            "max_variants {} exceeds the supported maximum of {MAX_VARIANTS}",
            limits.variants
        );
        ensure!(
            limits.ptms <= MAX_PTMS,
            "max_ptms {} exceeds the supported maximum of {MAX_PTMS}",
            limits.ptms
        );
        let sizing = Sizing::new(params);
        sizing.log();
        // every table is written in full up front (no allocation or first touch during
        // the traversal); one thread per table, since this is bound by page faults
        let start = Instant::now();
        let partitions = thread::scope(|s| {
            let handles: Vec<_> = (0..sizing.n_writers)
                .map(|idx| {
                    s.spawn(move || Partition::new(idx, sizing.table, tmp_dir, sizing.n_shards))
                })
                .collect();
            handles
                .into_iter()
                .map(|h| {
                    h.join()
                        .map_err(|_| anyhow!("allocating a dedup table panicked"))
                })
                .collect::<Result<Vec<_>>>()
        })?;
        debug!(
            "SIZING: dedup tables allocated in {:.2} s",
            start.elapsed().as_secs_f64()
        );
        Ok(Self {
            limits,
            sizing,
            source,
            tx_out,
            partitions,
            keep_graphs_up_to: params.keep_graphs_up_to,
            kept: None,
            pass: 0,
        })
    }

    /// Ends the traversal and releases the output sender. With `free_tables` the dedup
    /// tables are dropped (the shard dedup needs their memory). Without, they are leaked:
    /// dropping visits every entry (~7 s for ~88 GB), while the process ends soon after
    /// and the kernel reclaims the pages without touching them.
    pub fn finish(self, free_tables: bool) {
        let Self { partitions, .. } = self;
        if free_tables {
            drop(partitions);
        } else {
            std::mem::forget(partitions);
        }
    }

    /// Traverses all graphs against `intervals` (sorted and merged), keeping only the
    /// peptides `filter` keeps if given, and finishes the pass in every writer. Passes are
    /// numbered 0, 1, … in call order (their spill files are under `tmp/p{pass}`). Each
    /// pass deduplicates on its own, so the passes' filters must not keep a sequence twice.
    ///
    /// The calling thread reads the graphs itself. Closing the job channel lets every
    /// stage run dry in order: workers (sending their partial batches), then writers
    /// (draining their tables).
    pub fn run_pass(
        &mut self,
        intervals: &[Interval],
        filter: Option<PassFilter>,
    ) -> Result<PassReport> {
        let ctx = TraversalContext {
            limits: self.limits,
            queries: QueryIndex::new(intervals.into()),
        };
        let sizing = &self.sizing;
        let (source, tx_out, partitions) = (&*self.source, &self.tx_out, &mut self.partitions);
        let kept = self.kept.as_deref();
        // graphs to keep: read in the first pass of a traversal that keeps them
        let first = self.pass == 0;
        let mut keep = self
            .keep_graphs_up_to
            .filter(|_| first)
            .map(KeptGraphs::up_to);
        self.pass += 1;

        let start = Instant::now();
        let (n_graphs, reports) = thread::scope(|s| -> Result<_> {
            let (tx_reuse, rx_reuse) = stages::batch_pool(sizing)?;
            let (txs_writer, writer_handles) =
                stages::spawn_writers(s, partitions, tx_reuse, tx_out)?;
            let (tx_jobs, worker_handles) =
                stages::spawn_workers(s, sizing, &ctx, filter, txs_writer, rx_reuse)?;

            // a read error closes the job channel as well, so the pass runs dry first
            let read = match kept {
                Some(graphs) => send_kept_graphs(graphs, tx_jobs),
                None => read_graphs(source, tx_jobs, keep.as_mut()),
            };
            let read_s = start.elapsed().as_secs_f64();
            let traversed = join_all(worker_handles);
            let traversed_s = start.elapsed().as_secs_f64();
            let reports = join_all(writer_handles);
            // the writers drain their tables once the workers are done: the last stretch
            // is the drain to the output and the spill files
            debug!(
                "PASS timing: graphs read after {read_s:.1} s, traversal done after \
                 {traversed_s:.1} s, writers done after {:.1} s",
                start.elapsed().as_secs_f64()
            );
            let n_graphs = read?;
            log_worker_spread(&traversed?);
            Ok((n_graphs, reports?))
        })?;

        if let Some(keep) = keep {
            match keep.graphs {
                Some(graphs) => {
                    info!(
                        "KEEP: {} kept in memory for the next passes ({} MiB of {} MiB \
                         reserved)",
                        count(graphs.len(), "graph"),
                        keep.bytes >> 20,
                        keep.limit >> 20
                    );
                    self.kept = Some(graphs);
                }
                None => warn!(
                    "KEEP: the graphs outgrew the ~{} MiB reserved for them (estimated from the \
                     input's size); dropped, every pass reads the input",
                    keep.limit >> 20
                ),
            }
        }
        let mut report = PassReport {
            graphs: n_graphs,
            ..PassReport::default()
        };
        for r in reports {
            report.add(r);
        }
        Ok(report)
    }
}

/// Logs how far apart the workers ran out of jobs: the time all but one worker wait at
/// the end of a pass for a job too big to share.
fn log_worker_spread(done: &[Instant]) {
    if let (Some(first), Some(last)) = (done.iter().min(), done.iter().max()) {
        debug!(
            "PASS workers: ran out of jobs within {:.1} s of each other",
            last.duration_since(*first).as_secs_f64()
        );
    }
}

/// Outcome of one pass, summed over all writers.
#[derive(Debug, Default, Clone)]
pub struct PassReport {
    /// graphs read
    pub graphs: usize,
    /// shard files written in this pass, by all writers
    pub spilled: Vec<ShardFile>,
    /// peptides written directly to the output
    pub direct: u64,
    pub stats: TableStats,
}

impl PassReport {
    pub(crate) fn add(&mut self, writer: PartitionReport) {
        self.spilled.extend(writer.spilled);
        self.direct += writer.direct;
        self.stats.add(writer.stats);
    }
}
