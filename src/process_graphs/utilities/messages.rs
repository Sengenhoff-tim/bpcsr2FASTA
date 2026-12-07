//! Work items passed between the pipeline stages.

use std::sync::Arc;

use super::PathState;
use crate::process_graphs::graph::ProteinGraph;

/// A frontier path of a graph, continued depth first by a worker.
pub struct TraversalJob {
    pub graph: Arc<ProteinGraph>,
    pub path: Vec<PathState>,
}
