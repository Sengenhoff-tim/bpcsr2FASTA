use anyhow::{Context, Result};
use crossbeam_channel::Sender;

use crate::process_graphs::{graph::ProteinGraph, io::GraphSource};

/// Reads all graphs of `source` from the start and sends them downstream. Returns the
/// number of graphs read.
pub fn read_graphs(source: &dyn GraphSource, tx_graphs: Sender<ProteinGraph>) -> Result<usize> {
    let mut graphs = source.graphs()?;
    let mut n = 0usize;
    while let Some(graph) = graphs
        .next_graph()
        .with_context(|| format!("reading graph {n}"))?
    {
        n += 1;
        tx_graphs.send(graph).context("dispatchers gone")?;
    }
    Ok(n)
}
