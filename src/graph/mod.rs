//! One protein graph in memory. `protein_graph.rs` is the orchestrator: it builds the
//! graph and is the entry point of the search. `layout/` packs nodes and edges into one
//! arena; `traversal.rs` is the single-threaded depth-first search over it.
mod layout;
mod protein_graph;
mod traversal;

#[cfg(test)]
pub(crate) use layout::COUNT_CAP;
pub(crate) use layout::{Edge, Node, RawEdge, RawNode};
pub use layout::{MAX_PTMS, MAX_VARIANTS};
pub(crate) use protein_graph::{ProteinGraph, ROOT};
pub use traversal::PathLimits;
#[cfg(test)]
pub(crate) use traversal::PathState;
pub(crate) use traversal::{TraversalContext, Unit};

#[cfg(test)]
mod tests;
