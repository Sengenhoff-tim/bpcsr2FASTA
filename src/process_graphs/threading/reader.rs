use anyhow::{Context, Result};
use crossbeam_channel::Sender;

use crate::process_graphs::{graph::ProteinGraph, io::GraphSource};

/// Reads all graphs of `source` from the start and sends them downstream. Returns the
/// number of graphs read.
pub fn read_graphs(source: &dyn GraphSource, tx_graphs: Sender<ProteinGraph>) -> Result<usize> {
    let mut graphs = source.graphs()?;
    let mut n = 0usize;
    // the failing graph's own accession may not be readable, so name the previous one
    let mut previous: Option<u32> = None;
    while let Some(graph) = graphs.next_graph().with_context(|| match previous {
        Some(id) => format!(
            "reading graph {n} (after accession {})",
            source.accessions().display(id)
        ),
        None => format!("reading graph {n}"),
    })? {
        n += 1;
        previous = Some(graph.acc_id());
        tx_graphs.send(graph).context("dispatchers gone")?;
    }
    Ok(n)
}
