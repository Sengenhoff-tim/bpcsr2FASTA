use std::time::{Duration, Instant};

use anyhow::{Context, Result};
use crossbeam_channel::Sender;
use tracing::info;

use crate::process_graphs::{graph::ProteinGraph, io::GraphSource};

/// Time between two progress lines in the log.
const PROGRESS_INTERVAL: Duration = Duration::from_secs(60);

/// Reads all graphs of `source` from the start and sends them downstream. Returns the
/// number of graphs read.
pub fn read_graphs(source: &dyn GraphSource, tx_graphs: Sender<ProteinGraph>) -> Result<usize> {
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
        tx_graphs.send(graph).context("dispatchers gone")?;
    }
    Ok(n)
}
