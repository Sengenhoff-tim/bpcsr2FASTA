//! The single-threaded depth-first search over a graph: its limits and queries
//! ([`TraversalContext`], [`PathLimits`]), the state per path step ([`PathState`]), and
//! the search itself.

use std::ops::Range;

use anyhow::Result;

use crate::{
    graph::{Edge, ProteinGraph, ROOT},
    model::QueryIndex,
};

/// The most a peptide may have of each count (`--max_variants`, `--max_ptms`,
/// `--max_missed_cleavages`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct PathLimits {
    /// variants (protgraph `VC`)
    pub variants: u16,
    /// variable modifications (`VARMOD` qualifiers)
    pub ptms: u16,
    pub missed_cleavages: u16,
}

/// Limits and query intervals a traversal checks against.
#[derive(Debug, Clone)]
pub struct TraversalContext {
    pub limits: PathLimits,
    pub queries: QueryIndex,
}

/// State after stepping onto a node; a path is a list of these. The counts and the mass
/// are sums over the path so far.
#[derive(Debug, Clone, Copy)]
pub struct PathState {
    /// word offset of the node block in the graph arena
    pub node: u32,
    pub variants: u16,
    pub ptms: u16,
    pub missed_cleavages: u16,
    /// 1e-9 Da
    pub mass: i64,
}

impl ProteinGraph {
    /// Returns the state after stepping over `edge`, or `None` if the edge is pruned.
    #[inline]
    pub fn process_edge(
        &self,
        edge: Edge,
        ctx: &TraversalContext,
        current: &PathState,
    ) -> Option<PathState> {
        let limits = &ctx.limits;
        let missed_cleavages = current.missed_cleavages + edge.cleaved() as u16;
        if missed_cleavages > limits.missed_cleavages {
            return None;
        }

        let variants = current.variants + edge.variants();
        if variants > limits.variants {
            return None;
        }

        let ptms = current.ptms + edge.ptms();
        if ptms > limits.ptms {
            return None;
        }

        let target = edge.target();
        let node = self.node(target);
        let mass = current.mass + node.mono_weight();

        node.has_overlapping_interval(&ctx.queries, mass)
            .then_some(PathState {
                node: target,
                variants,
                ptms,
                missed_cleavages,
                mass,
            })
    }

    /// Traverses the paths that start with the root edges `root_edges` (indices into the
    /// root's edges) and calls `on_complete` with every completed path and its residue codes.
    /// With `inner`, only the paths continuing over those out-edges (indices) of the root
    /// edge's target are traversed. `path` and `codes` are scratch space.
    pub fn traverse_root_edges(
        &self,
        ctx: &TraversalContext,
        root_edges: Range<usize>,
        inner: Option<Range<usize>>,
        path: &mut Vec<PathState>,
        codes: &mut Vec<u8>,
        on_complete: &mut impl FnMut(&[PathState], &[u8]) -> Result<()>,
    ) -> Result<()> {
        let root = PathState {
            node: ROOT,
            variants: 0,
            ptms: 0,
            missed_cleavages: 0,
            mass: 0,
        };
        let edges = self.node(ROOT).edges();
        for edge in edges.skip(root_edges.start).take(root_edges.len()) {
            let Some(next) = self.process_edge(edge, ctx, &root) else {
                continue;
            };
            let Some(inner) = &inner else {
                path.clear();
                path.extend([root, next]);
                self.traverse_depth_first(ctx, path, codes, on_complete)?;
                continue;
            };
            let edges = self.node(next.node).edges();
            for edge in edges.skip(inner.start).take(inner.len()) {
                if let Some(after) = self.process_edge(edge, ctx, &next) {
                    path.clear();
                    path.extend([root, next, after]);
                    self.traverse_depth_first(ctx, path, codes, on_complete)?;
                }
            }
        }
        Ok(())
    }

    /// Continues `path` (starting at the root) depth first and calls `on_complete`
    /// with every completed path and its residue codes (unpacked, one per residue).
    ///
    /// The codes are kept in step with the path: a node's residues are appended when the
    /// search steps onto it and cut off when it backtracks, so each node is read once per
    /// visit instead of once per completed path through it. `codes` is scratch space.
    pub fn traverse_depth_first(
        &self,
        ctx: &TraversalContext,
        path: &mut Vec<PathState>,
        codes: &mut Vec<u8>,
        on_complete: &mut impl FnMut(&[PathState], &[u8]) -> Result<()>,
    ) -> Result<()> {
        // root and terminal have no residues, so every node of the path can be appended
        codes.clear();
        for state in path.iter() {
            codes.extend(self.node(state.node).seq());
        }
        self.dfs(ctx, path, codes, on_complete)
    }

    fn dfs(
        &self,
        ctx: &TraversalContext,
        path: &mut Vec<PathState>,
        codes: &mut Vec<u8>,
        on_complete: &mut impl FnMut(&[PathState], &[u8]) -> Result<()>,
    ) -> Result<()> {
        let current = *path.last().expect("path must contain at least the root");

        if current.node == self.terminal() {
            return on_complete(path, codes);
        }

        for edge in self.node(current.node).edges() {
            if let Some(next) = self.process_edge(edge, ctx, &current) {
                let len = codes.len();
                codes.extend(self.node(next.node).seq());
                path.push(next);
                self.dfs(ctx, path, codes, on_complete)?;
                path.pop();
                codes.truncate(len);
            }
        }
        Ok(())
    }
}
