//! Work items passed between the pipeline stages.

use std::{ops::Range, sync::Arc};

use crate::process_graphs::graph::ProteinGraph;

/// Root edges per job. The only reason to split a graph is the end of a pass, where every
/// worker would otherwise wait for one last big graph. Big graphs are big because they have
/// many starts (the root links to every peptide start), so splitting at the root is enough:
/// a 35k-residue graph gives ~550 jobs, a small graph one. Chosen, not measured: smaller
/// means more jobs (an `Arc` clone and a channel send each), larger a longer tail.
pub const ROOT_EDGES_PER_JOB: usize = 64;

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
