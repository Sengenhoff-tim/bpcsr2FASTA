//! The reading stage of a pass, run on the calling thread: parses the graphs one after
//! another (or takes those kept from the first pass, see [`KeptGraphs`]) and cuts each into
//! jobs for the workers. Returning drops the job sender, which lets the rest of the pass
//! run dry.

use std::{sync::Arc, time::Instant};

use anyhow::{Context, Result};
use crossbeam_channel::Sender;
use tracing::{debug, info};

use crate::{
    config::defaults::{DEEP_SPLIT_MIN_ROOT_EDGES, PROGRESS_INTERVAL, UNITS_PER_JOB},
    graph::ProteinGraph,
    input::BpcsrFile,
    support::StoppedEarly,
    traversal::TraversalJob,
};

/// Graphs kept for later passes, up to a memory limit. Past it they are dropped
/// (`graphs` becomes `None`) and later passes read the input again.
pub struct KeptGraphs {
    pub graphs: Option<Vec<Arc<ProteinGraph>>>,
    /// arena bytes of the graphs seen so far
    pub bytes: usize,
    pub limit: usize,
}

impl KeptGraphs {
    pub fn up_to(limit: usize) -> Self {
        Self {
            graphs: Some(Vec::new()),
            bytes: 0,
            limit,
        }
    }

    fn add(&mut self, graph: &Arc<ProteinGraph>) {
        self.bytes += size_of_val(graph.arena());
        if self.bytes > self.limit {
            self.graphs = None;
        }
        if let Some(graphs) = &mut self.graphs {
            graphs.push(Arc::clone(graph));
        }
    }
}

/// Reads all graphs of `source` from the start, splits each into jobs (root edges, and
/// for big graphs their out-edges) and sends them to the workers; with `keep`, also
/// keeps the graphs there for later passes. Returns the number of graphs read.
pub fn read_graphs(
    source: &BpcsrFile,
    tx_jobs: Sender<TraversalJob>,
    mut keep: Option<&mut KeptGraphs>,
) -> Result<usize> {
    let mut graphs = source.graphs()?;
    let mut n = 0usize;
    // the failing graph's own accession may not be readable, so name the previous one
    let mut previous: Option<u32> = None;
    let mut next_progress = Instant::now() + PROGRESS_INTERVAL;
    while let Some(graph) = graphs.next_graph().with_context(|| match previous {
        Some(id) => format!(
            "reading graph {} of {} (after accession {})",
            n + 1,
            source.path().display(),
            source.accessions().display(id)
        ),
        // a wrong file fails here, with garbage counts read as a graph
        None => format!(
            "reading graph 1 of {} (not a ProtGraph .bpcsr file?)",
            source.path().display()
        ),
    })? {
        n += 1;
        let id = graph.acc_id();
        previous = Some(id);
        if Instant::now() >= next_progress {
            next_progress += PROGRESS_INTERVAL;
            info!(
                "PROGRESS: {n} graphs read, now at {}",
                source.accessions().display(id)
            );
        }
        let graph = Arc::new(graph);
        if let Some(keep) = keep.as_deref_mut() {
            keep.add(&graph);
        }
        let (jobs, units) = send_jobs(graph, &tx_jobs)?;
        // ids count up in file order, so the id doubles as progress
        debug!(
            "GRAPH {} (id {id}): {jobs} jobs of {units} units",
            source.accessions().display(id)
        );
    }
    Ok(n)
}

/// Sends the jobs of graphs kept from the first pass, in file order. Returns their number.
pub fn send_kept_graphs(
    graphs: &[Arc<ProteinGraph>],
    tx_jobs: Sender<TraversalJob>,
) -> Result<usize> {
    for graph in graphs {
        send_jobs(Arc::clone(graph), &tx_jobs)?;
    }
    Ok(graphs.len())
}

/// Splits `graph` into jobs and sends them. Returns the number of jobs and of units.
fn send_jobs(graph: Arc<ProteinGraph>, tx_jobs: &Sender<TraversalJob>) -> Result<(usize, usize)> {
    let jobs = TraversalJob::split(graph, UNITS_PER_JOB, DEEP_SPLIT_MIN_ROOT_EDGES);
    let counts = (
        jobs.len(),
        jobs.first().map_or(0, TraversalJob::graph_units),
    );
    for job in jobs {
        tx_jobs
            .send(job)
            .map_err(|_| StoppedEarly::error("every worker thread"))?;
    }
    Ok(counts)
}
