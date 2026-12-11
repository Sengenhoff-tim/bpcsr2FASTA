//! One protein graph in memory. `protein_graph.rs` is the orchestrator: it builds the
//! graph and is the entry point of the search. [`layout`] packs nodes and edges into one
//! arena; [`search`] is the single-threaded depth-first search over it.
mod layout;
mod protein_graph;
mod search;

pub use layout::{
    COUNT_CAP, Edge, MAX_NODE_EDGES, MAX_NODE_PDBS, MAX_NODE_RESIDUES, MAX_OFFSET, MAX_PTMS,
    MAX_VARIANTS, Node, RawEdge, RawNode,
};
pub use protein_graph::{ProteinGraph, ROOT};
pub use search::{PathState, TraversalContext};
