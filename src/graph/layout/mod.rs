//! The arena layout: one block of words per node (`node.rs`), one word per edge
//! (`edge.rs`), and building the arena from parsed nodes (`builder.rs`).
mod builder;
mod edge;
mod node;

pub use builder::RawNode;
#[cfg(test)]
pub use edge::COUNT_CAP;
pub use edge::{Edge, MAX_OFFSET, MAX_PTMS, MAX_VARIANTS, RawEdge};
pub use node::{MAX_NODE_EDGES, MAX_NODE_PDBS, MAX_NODE_RESIDUES, Node};

#[cfg(test)]
mod tests;
