//! Work items passed between the pipeline stages.

use std::{ops::Range, sync::Arc};

use crate::process_graphs::graph::ProteinGraph;

/// A range of a graph's root edges, traversed depth first by a worker.
pub struct TraversalJob {
    pub graph: Arc<ProteinGraph>,
    pub root_edges: Range<usize>,
}

impl TraversalJob {
    /// Splits `graph` into jobs of at most `per_job` root edges; none for a graph without
    /// root edges.
    pub fn split(graph: ProteinGraph, per_job: usize) -> impl Iterator<Item = TraversalJob> {
        let graph = Arc::new(graph);
        let n = graph.root_edge_count();
        let per_job = per_job.max(1);
        (0..n).step_by(per_job).map(move |start| TraversalJob {
            graph: Arc::clone(&graph),
            root_edges: start..(start + per_job).min(n),
        })
    }
}
