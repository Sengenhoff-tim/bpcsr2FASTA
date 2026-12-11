//! One protein graph in memory. `protein_graph.rs` is the orchestrator: it builds the
//! graph and is the entry point of the search. [`layout`] packs nodes and edges into one
//! arena; [`search`] is the single-threaded depth-first search over it.
mod layout;
mod protein_graph;
mod search;

pub(crate) use layout::{Edge, Node, RawEdge, RawNode};
pub use layout::{MAX_PTMS, MAX_VARIANTS};
pub(crate) use protein_graph::{ProteinGraph, ROOT};
pub(crate) use search::TraversalContext;
#[cfg(test)]
pub(crate) use layout::COUNT_CAP;
#[cfg(test)]
pub(crate) use search::PathState;
