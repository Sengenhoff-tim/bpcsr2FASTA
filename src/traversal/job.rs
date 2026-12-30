//! Work items passed between the pipeline stages.

use std::sync::Arc;

use crate::graph::{ProteinGraph, ROOT, Unit};

/// A part of a graph, traversed depth first by a worker: every `stride`-th of the graph's
/// units, from unit `first` on.
pub struct TraversalJob {
    pub graph: Arc<ProteinGraph>,
    units: Arc<[Unit]>,
    first: usize,
    stride: usize,
}

impl TraversalJob {
    /// Splits `graph` into jobs of at most `per_job` units; none for a graph without root
    /// edges. A unit is a root edge; in graphs with at least `deep_min_root_edges` root
    /// edges, each root edge whose target branches is one unit per out-edge instead, so a
    /// single heavy start (a variant-dense region) is spread over the workers too.
    ///
    /// Job `k` of `n` takes units `k, k + n, k + 2n, …`: the out-edges of one start and
    /// the starts of one region fall into different jobs, while the job count (a channel
    /// send each) stays at `units / per_job`. Before, each unit of a deep split was a
    /// job of its own: up to ~170k jobs for one graph, and the single reader thread
    /// spent most of its time sending them.
    pub fn split(
        graph: impl Into<Arc<ProteinGraph>>,
        per_job: usize,
        deep_min_root_edges: usize,
    ) -> Vec<Self> {
        let graph: Arc<ProteinGraph> = graph.into();
        let units: Arc<[Unit]> = units(&graph, deep_min_root_edges).into();
        let n_jobs = units.len().div_ceil(per_job.max(1));
        (0..n_jobs)
            .map(|first| Self {
                graph: Arc::clone(&graph),
                units: Arc::clone(&units),
                first,
                stride: n_jobs,
            })
            .collect()
    }

    /// The units of this job.
    pub fn units(&self) -> impl Iterator<Item = Unit> + '_ {
        self.units[self.first..]
            .iter()
            .step_by(self.stride)
            .copied()
    }

    /// Units of the whole graph this job is part of.
    pub fn graph_units(&self) -> usize {
        self.units.len()
    }
}

/// The units of `graph`, in root edge order; see [`TraversalJob::split`].
fn units(graph: &ProteinGraph, deep_min_root_edges: usize) -> Vec<Unit> {
    let n = graph.root_edge_count();
    if n < deep_min_root_edges {
        return (0..n).map(Unit::root).collect();
    }
    let mut units = Vec::with_capacity(n);
    for (i, edge) in graph.node(ROOT).edges().enumerate() {
        match graph.node(edge.target()).edges().len() {
            branches if branches >= 2 => units.extend((0..branches).map(|j| Unit::below(i, j))),
            _ => units.push(Unit::root(i)),
        }
    }
    units
}
