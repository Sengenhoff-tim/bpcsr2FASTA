//! The reading stage of a pass, run on the calling thread: parses the graphs one after
//! another and cuts each into jobs for the workers. Returning drops the job sender, which
//! lets the rest of the pass run dry.

use std::time::Instant;

use anyhow::{Context, Result};
use crossbeam_channel::Sender;
use tracing::{debug, info};

use crate::{
    config::defaults::{DEEP_SPLIT_MIN_ROOT_EDGES, PROGRESS_INTERVAL, ROOT_EDGES_PER_JOB},
    input::BpcsrFile,
    traversal::TraversalJob,
};

/// Reads all graphs of `source` from the start, splits each into jobs (root edges, and
/// for big graphs their out-edges) and sends them to the workers. Returns the number of graphs read.
pub fn read_graphs(source: &BpcsrFile, tx_jobs: Sender<TraversalJob>) -> Result<usize> {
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
        None => format!("reading graph 1 of {}", source.path().display()),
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
        let mut jobs = 0usize;
        for job in TraversalJob::split(graph, ROOT_EDGES_PER_JOB, DEEP_SPLIT_MIN_ROOT_EDGES) {
            tx_jobs
                .send(job)
                .context("all worker threads stopped early")?;
            jobs += 1;
        }
        // ids count up in file order, so the id doubles as progress
        debug!(
            "GRAPH {} (id {id}): {jobs} jobs",
            source.accessions().display(id)
        );
    }
    Ok(n)
}
