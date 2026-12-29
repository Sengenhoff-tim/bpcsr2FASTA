//! Protein graph stored as a single arena of `u64` words, one block per node
//! (see `layout/node.rs` for the block layout).
//!
//! Nodes are addressed by the word offset of their block. The root is always at
//! offset 0.

use std::fmt;

use super::Node;

/// Word offset of the root node, the first block of the arena.
pub const ROOT: u32 = 0;

pub struct ProteinGraph {
    /// id in the global accession table
    pub(super) acc_id: u32,
    pub(super) arena: Box<[u64]>,
    pub(super) terminal: u32,
}

/// The arena's size, not its words: a graph can have millions of them.
impl fmt::Debug for ProteinGraph {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("ProteinGraph")
            .field("acc_id", &self.acc_id)
            .field("arena_words", &self.arena.len())
            .field("terminal", &self.terminal)
            .finish()
    }
}

impl ProteinGraph {
    pub fn acc_id(&self) -> u32 {
        self.acc_id
    }

    pub fn arena(&self) -> &[u64] {
        &self.arena
    }

    pub fn terminal(&self) -> u32 {
        self.terminal
    }

    /// Edges of the root: one per peptide start.
    pub fn root_edge_count(&self) -> usize {
        self.node(ROOT).edges().len()
    }

    #[inline]
    pub fn node(&self, offset: u32) -> Node<'_> {
        Node::at(&self.arena, offset)
    }
}
