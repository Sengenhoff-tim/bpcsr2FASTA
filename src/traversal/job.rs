//! Work items passed between the pipeline stages.

use std::{ops::Range, sync::Arc};

use crate::graph::{ProteinGraph, ROOT};

/// A part of a graph, traversed depth first by a worker: the paths starting with the root
/// edges `root_edges`, or, with `inner` set, those continuing over the out-edges `inner`
/// of the (single) root edge's target.
pub struct TraversalJob {
    pub graph: Arc<ProteinGraph>,
    pub root_edges: Range<usize>,
    pub inner: Option<Range<usize>>,
}

impl TraversalJob {
    /// Splits `graph` into jobs of at most `per_job` root edges; none for a graph without
    /// root edges. Graphs with at least `deep_min_root_edges` root edges are cut one level
    /// deeper: each root edge whose target branches becomes one job per out-edge, so a
    /// single heavy start (a variant-dense region) is spread over the workers too.
    pub fn split(
        graph: impl Into<Arc<ProteinGraph>>,
        per_job: usize,
        deep_min_root_edges: usize,
    ) -> Vec<Self> {
        let graph: Arc<ProteinGraph> = graph.into();
        let per_job = per_job.max(1);
        let job = |root_edges: Range<usize>, inner| Self {
            graph: Arc::clone(&graph),
            root_edges,
            inner,
        };
        let n = graph.root_edge_count();
        if n < deep_min_root_edges {
            return (0..n)
                .step_by(per_job)
                .map(|start| job(start..(start + per_job).min(n), None))
                .collect();
        }

        let mut jobs = Vec::new();
        // consecutive root edges that are not cut deeper, grouped as above
        let mut run_start = 0;
        let flush = |jobs: &mut Vec<Self>, run: Range<usize>| {
            for start in run.clone().step_by(per_job) {
                jobs.push(job(start..(start + per_job).min(run.end), None));
            }
        };
        for (i, edge) in graph.node(ROOT).edges().enumerate() {
            let branches = graph.node(edge.target()).edges().len();
            if branches >= 2 {
                flush(&mut jobs, run_start..i);
                jobs.extend((0..branches).map(|j| job(i..i + 1, Some(j..j + 1))));
                run_start = i + 1;
            }
        }
        flush(&mut jobs, run_start..n);
        jobs
    }
}
