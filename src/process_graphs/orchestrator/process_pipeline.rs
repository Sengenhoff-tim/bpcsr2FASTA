use std::{
    path::{Path, PathBuf},
    sync::Arc,
    thread,
    time::Instant,
};

use anyhow::{Result, anyhow, ensure};
use tracing::debug;

use super::{
    PassReport, ProcessParams,
    sizing::Sizing,
    stages::{self, join_all},
};
use crate::{
    deduplicate_output::OutputSender,
    process_graphs::{
        graph::{MAX_PTMS, MAX_VARIANTS},
        io::GraphSource,
        threading::{Spiller, Writer, read_graphs},
        utilities::{Interval, TraversalContext},
    },
};

/// Runs traversal passes. The threads of a pass live only for that pass; the writers'
/// dedup tables and spill files persist between passes.
pub struct ProcessPipeline {
    tmp_dir: PathBuf,
    max_vars: u16,
    max_ptms: u16,
    max_cleavages: u16,
    jobs_per_graph: usize,
    sizing: Sizing,
    source: Arc<dyn GraphSource>,
    tx_out: OutputSender,
    writers: Vec<Writer>,
}

impl ProcessPipeline {
    /// Allocates the dedup tables. [`Self::finish`] (or dropping the pipeline) releases
    /// its output sender.
    pub fn new(
        params: &ProcessParams,
        source: Arc<dyn GraphSource>,
        tmp_dir: &Path,
        tx_out: OutputSender,
    ) -> Result<Self> {
        ensure!(
            params.max_vars <= MAX_VARIANTS,
            "max_vars {} exceeds the supported maximum of {MAX_VARIANTS}",
            params.max_vars
        );
        ensure!(
            params.max_ptms <= MAX_PTMS,
            "max_ptms {} exceeds the supported maximum of {MAX_PTMS}",
            params.max_ptms
        );
        let sizing = Sizing::new(params);
        sizing.log();
        // every table is written in full up front (no allocation or first touch during
        // the traversal); one thread per table, since this is bound by page faults
        let start = Instant::now();
        let writers = thread::scope(|s| {
            let handles: Vec<_> = (0..sizing.n_writers)
                .map(|idx| {
                    s.spawn(move || Writer::new(idx, sizing.table, tmp_dir, sizing.n_shards))
                })
                .collect();
            handles
                .into_iter()
                .map(|h| h.join().map_err(|_| anyhow!("dedup table setup panicked")))
                .collect::<Result<Vec<_>>>()
        })?;
        debug!(
            "dedup tables initialized in {:.2} s",
            start.elapsed().as_secs_f64()
        );
        Ok(Self {
            tmp_dir: tmp_dir.to_path_buf(),
            max_vars: params.max_vars,
            max_ptms: params.max_ptms,
            max_cleavages: params.max_cleavages,
            jobs_per_graph: params.jobs_per_graph,
            sizing,
            source,
            tx_out,
            writers,
        })
    }

    /// Ends the traversal and releases the output sender. With `free_tables` the dedup
    /// tables are dropped (the shard dedup needs their memory). Without, they are leaked:
    /// dropping visits every entry (~7 s for ~88 GB), while the process ends soon after
    /// and the kernel reclaims the pages without touching them.
    pub fn finish(self, free_tables: bool) {
        let Self { writers, .. } = self;
        if free_tables {
            drop(writers);
        } else {
            std::mem::forget(writers);
        }
    }

    /// Directory of the shard files of pass `idx` (exists only if the report says spilled).
    pub fn pass_dir(&self, idx: usize) -> PathBuf {
        Spiller::pass_dir(&self.tmp_dir, idx)
    }

    /// Traverses all graphs against `intervals` (sorted and merged) and finishes the pass in
    /// every writer. Passes are numbered 0, 1, … in call order (see [`Self::pass_dir`]),
    /// and a sequence must not match intervals of two different passes.
    ///
    /// The coordinator reads the graphs itself. Closing the graph channel lets every
    /// stage run dry in order: dispatchers, then workers (sending their partial batches),
    /// then writers (draining their tables).
    pub fn run_pass(&mut self, intervals: &[Interval]) -> Result<PassReport> {
        let ctx = TraversalContext {
            max_variants: self.max_vars,
            max_ptms: self.max_ptms,
            max_missed_cleavages: self.max_cleavages,
            intervals: intervals.into(),
        };
        let (sizing, jobs_per_graph) = (&self.sizing, self.jobs_per_graph);
        let (source, tx_out, writers) = (&*self.source, &self.tx_out, &mut self.writers);

        let start = Instant::now();
        let (n_graphs, reports) = thread::scope(|s| -> Result<_> {
            let (tx_reuse, rx_reuse) = stages::batch_pool(sizing)?;
            let (txs_writer, writer_handles) = stages::spawn_writers(s, writers, tx_reuse, tx_out)?;
            let (tx_jobs, worker_handles) =
                stages::spawn_workers(s, sizing, &ctx, txs_writer, rx_reuse)?;
            let (tx_graphs, dispatcher_handles) = stages::spawn_dispatchers(
                s,
                sizing,
                &ctx,
                jobs_per_graph,
                source.accessions(),
                tx_jobs,
            )?;

            // a read error closes the graph channel as well, so the pass runs dry first
            let read = read_graphs(source, tx_graphs);
            let read_s = start.elapsed().as_secs_f64();
            let dispatched = join_all(dispatcher_handles);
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
            dispatched?;
            traversed?;
            Ok((n_graphs, reports?))
        })?;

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
