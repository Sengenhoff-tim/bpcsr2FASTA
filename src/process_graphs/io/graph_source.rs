//! Where the reader thread gets its graphs from: a converted `.pgarena` file or a
//! `.bpcsr` file converted on the fly.

use anyhow::Result;

use crate::process_graphs::graph::ProteinGraph;

/// Graphs that can be read from the start once per pass, plus their accession table.
pub trait GraphSource: Send + Sync {
    /// Accession names indexed by the `acc_id` of the graphs.
    fn accessions(&self) -> &[String];
    /// A fresh stream over all graphs, from the first.
    fn graphs(&self) -> Result<Box<dyn GraphStream>>;
}

/// One read over all graphs of a [`GraphSource`].
pub trait GraphStream {
    /// The next graph, `None` after the last.
    fn next_graph(&mut self) -> Result<Option<ProteinGraph>>;
}
