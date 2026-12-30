//! Lays out nodes into the arena, see [`node`](super::node) for the block layout.

use anyhow::{Context, Result, ensure};

use crate::{graph::ProteinGraph, model::Interval};

use super::{
    MAX_NODE_EDGES, MAX_NODE_PDBS, MAX_NODE_RESIDUES, MAX_OFFSET, RawEdge,
    node::{block_words, encode_counts, encode_seq},
};

/// Node as handed to [`ProteinGraph::build`]. Edge targets are node indices.
pub struct RawNode<'a> {
    pub mono_weight: i64,
    pub pdbs: &'a [Interval],
    pub edges: &'a [RawEdge],
    /// residue codes, see [`encode_residue`](crate::model::encode_residue)
    pub seq: &'a [u8],
}

impl ProteinGraph {
    /// Lays out the nodes into the arena. Node 0 is the root, the last node the terminal.
    pub fn build(acc_id: u32, nodes: &[RawNode]) -> Result<Self> {
        Self::build_with(acc_id, nodes, &mut Vec::new())
    }

    /// [`build`](Self::build) with the block offsets in `offsets`, reused from graph to
    /// graph by the reader.
    pub fn build_with(acc_id: u32, nodes: &[RawNode], offsets: &mut Vec<u32>) -> Result<Self> {
        ensure!(!nodes.is_empty(), "graph has no nodes");

        // pass 1: block offsets
        offsets.clear();
        let mut total = 0usize;
        for (i, node) in nodes.iter().enumerate() {
            ensure!(
                node.edges.len() <= MAX_NODE_EDGES,
                "node {i} has {} edges, at most {MAX_NODE_EDGES} supported",
                node.edges.len()
            );
            ensure!(
                node.pdbs.len() <= MAX_NODE_PDBS,
                "node {i} has {} pdb intervals, at most {MAX_NODE_PDBS} supported",
                node.pdbs.len()
            );
            ensure!(
                node.seq.len() <= MAX_NODE_RESIDUES,
                "node {i} has {} residues, at most {MAX_NODE_RESIDUES} supported",
                node.seq.len()
            );
            ensure!(
                total <= MAX_OFFSET,
                "graph too large: node {i} at word offset {total} exceeds 32 bit addressing"
            );
            offsets.push(total as u32);
            // each count is within u32 (checked above), so a block fits a 64-bit usize;
            // the sum is checked anyway
            total = total
                .checked_add(block_words(
                    node.edges.len(),
                    node.pdbs.len(),
                    node.seq.len(),
                ))
                .context("graph too large: its size overflows")?;
        }
        // the start offsets fit 32 bits; the whole arena must too
        ensure!(
            total <= MAX_OFFSET,
            "graph too large: {total} words exceed 32-bit addressing"
        );

        // pass 2: write blocks
        let mut arena = Vec::with_capacity(total);
        for node in nodes {
            arena.push(node.mono_weight as u64);
            arena.push(encode_counts(node.edges.len(), node.pdbs.len()));
            for iv in node.pdbs {
                arena.push(iv.lower as u64);
                arena.push(iv.upper as u64);
            }
            for edge in node.edges {
                arena.push(edge.encode(offsets)?.0);
            }
            arena.extend(encode_seq(node.seq));
        }
        debug_assert_eq!(arena.len(), total);

        Ok(Self {
            acc_id,
            arena: arena.into_boxed_slice(),
            terminal: *offsets.last().expect("non-empty"),
        })
    }
}
