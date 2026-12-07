use std::sync::Arc;

use anyhow::{Context, Result};
use crossbeam_channel::{Receiver, Sender};
use tracing::debug;

use crate::process_graphs::{
    graph::ProteinGraph,
    utilities::{TraversalContext, TraversalJob},
};

/// Splits every graph into frontier jobs for the workers.
pub fn dispatcher_loop(
    rx_graphs: Receiver<ProteinGraph>,
    tx_jobs: Sender<TraversalJob>,
    ctx: &TraversalContext,
    jobs_per_graph: usize,
) -> Result<()> {
    for graph in rx_graphs {
        let graph = Arc::new(graph);
        let frontier = graph.build_frontier(ctx, jobs_per_graph);
        debug!(
            "FRONTIER for accession {}: {} jobs",
            graph.acc_id(),
            frontier.len()
        );
        for path in frontier {
            tx_jobs
                .send(TraversalJob {
                    graph: Arc::clone(&graph),
                    path,
                })
                .context("workers gone")?;
        }
    }
    Ok(())
}
