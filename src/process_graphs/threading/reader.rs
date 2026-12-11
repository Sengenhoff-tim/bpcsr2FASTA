use std::time::{Duration, Instant};

use anyhow::{Context, Result};
use crossbeam_channel::Sender;
use tracing::{debug, info};

use crate::process_graphs::{
    io::GraphSource,
    utilities::{ROOT_EDGES_PER_JOB, TraversalJob},
};

/// Time between two progress lines in the log.
const PROGRESS_INTERVAL: Duration = Duration::from_secs(60);

/// Reads all graphs of `source` from the start, splits each into jobs of root edges and
/// sends them to the workers. Returns the number of graphs read.
pub fn read_graphs(source: &dyn GraphSource, tx_jobs: Sender<TraversalJob>) -> Result<usize> {
    let mut graphs = source.graphs()?;
    let mut n = 0usize;
    // the failing graph's own accession may not be readable, so name the previous one
    let mut previous: Option<u32> = None;
    let mut next_progress = Instant::now() + PROGRESS_INTERVAL;
    while let Some(graph) = graphs.next_graph().with_context(|| match previous {
        Some(id) => format!(
            "reading graph {n} (after accession {})",
            source.accessions().display(id)
        ),
        None => format!("reading graph {n}"),
    })? {
        n += 1;
        let id = graph.acc_id();
        previous = Some(id);
        if Instant::now() >= next_progress {
            next_progress += PROGRESS_INTERVAL;
            // ids count up in file order
            info!(
                "PROGRESS: {n} graphs read, at accession {id} ({})",
                source.accessions().display(id)
            );
        }
        let mut jobs = 0usize;
        for job in TraversalJob::split(graph, ROOT_EDGES_PER_JOB) {
            tx_jobs.send(job).context("workers gone")?;
            jobs += 1;
        }
        // ids count up in file order, so the id doubles as progress
        debug!(
            "JOBS for accession {id} ({}): {jobs}",
            source.accessions().display(id)
        );
    }
    Ok(n)
}
