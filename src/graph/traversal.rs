//! The single-threaded depth-first search over a graph: its limits and queries
//! ([`TraversalContext`], [`PathLimits`]), the state per path step ([`PathState`]), and
//! the search itself.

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

/// Where a part of a graph's paths starts: a root edge (all paths over it), or one
/// out-edge of a root edge's target (the paths over both). Indices count the edges of
/// the root and of that target.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Unit {
    pub root_edge: u32,
    /// [`Unit::ALL`]: every out-edge
    out_edge: u32,
}

impl Unit {
    const ALL: u32 = u32::MAX;

    /// The paths over root edge `root_edge`.
    pub fn root(root_edge: usize) -> Self {
        Self {
            root_edge: index(root_edge),
            out_edge: Self::ALL,
        }
    }

    /// The paths over root edge `root_edge` and then out-edge `out_edge` of its target.
    pub fn below(root_edge: usize, out_edge: usize) -> Self {
        let out_edge = index(out_edge);
        assert_ne!(out_edge, Self::ALL, "out-edge index out of range");
        Self {
            root_edge: index(root_edge),
            out_edge,
        }
    }

    /// The out-edge of the root edge's target, `None` for all of them.
    pub fn out_edge(self) -> Option<usize> {
        (self.out_edge != Self::ALL).then_some(self.out_edge as usize)
    }
}

fn index(i: usize) -> u32 {
    u32::try_from(i).expect("edge index out of range")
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

    /// Traverses the paths that start with each of `units` and calls `on_complete` with
    /// every completed path and its residue codes. `path` and `codes` are scratch space.
    pub fn traverse_units(
        &self,
        ctx: &TraversalContext,
        units: impl IntoIterator<Item = Unit>,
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
        for unit in units {
            let edge = self.node(ROOT).edge(unit.root_edge as usize);
            let Some(next) = self.process_edge(edge, ctx, &root) else {
                continue;
            };
            path.clear();
            match unit.out_edge() {
                None => path.extend([root, next]),
                Some(j) => {
                    let edge = self.node(next.node).edge(j);
                    let Some(after) = self.process_edge(edge, ctx, &next) else {
                        continue;
                    };
                    path.extend([root, next, after]);
                }
            }
            self.traverse_depth_first(ctx, path, codes, on_complete)?;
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
