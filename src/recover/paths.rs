//! Finds the paths of a graph that spell a peptide and describes how each was built.

use crate::{
    graph::PathLimits,
    input::{FullGraph, NO_POSITION, count_varmods, first_location},
    model::Interval,
};

/// How one path builds the peptide. Counts follow the reader's traversal: over all edges of
/// the path, from the root to the terminal.
#[derive(Debug, Clone, PartialEq)]
pub struct Construction {
    /// accession of the isoform the path runs through (`AC[max IS]`)
    pub accession: String,
    /// position of the first and last residue (isoform position if set), 1-based
    pub start: Option<u32>,
    pub end: Option<u32>,
    pub missed_cleavages: u32,
    /// VC sum (what `--max_variants` limits)
    pub variants: u32,
    /// VARMOD qualifiers (an `OR` counts its smallest alternative; what `--max_ptms` limits)
    pub ptms: u32,
    /// 1e-9 Da
    pub mass: i64,
    /// non-empty qualifiers of the path's edges, in path order
    pub qualifiers: Vec<String>,
}

/// What a run emits: paths within its limits whose mass is in one of its queries.
pub struct EmitRules<'a> {
    pub limits: PathLimits,
    /// sorted and merged query intervals (1e-9 Da)
    pub intervals: &'a [Interval],
}

impl Construction {
    /// Whether the run with `rules` would emit this path.
    pub fn emitted(&self, rules: &EmitRules) -> bool {
        let limits = &rules.limits;
        self.variants <= limits.variants.into()
            && self.ptms <= limits.ptms.into()
            && self.missed_cleavages <= limits.missed_cleavages.into()
            && rules
                .intervals
                .iter()
                .any(|iv| iv.lower <= self.mass && self.mass <= iv.upper)
    }
}

/// Every path from the root to the terminal whose residues spell `peptide`, as edge lists.
pub fn find_paths(g: &FullGraph, peptide: &[u8]) -> Vec<Vec<usize>> {
    let mut out = Vec::new();
    if !peptide.is_empty() {
        dfs(g, peptide, 0, 0, &mut Vec::new(), &mut out);
    }
    out
}

fn dfs(
    g: &FullGraph,
    peptide: &[u8],
    node: usize,
    matched: usize,
    path: &mut Vec<usize>,
    out: &mut Vec<Vec<usize>>,
) {
    for e in g.edges_of(node) {
        let target = g.targets[e] as usize;
        path.push(e);
        if target == g.terminal() {
            if matched == peptide.len() {
                out.push(path.clone());
            }
        } else {
            // nodes without residues (e.g. terminal modifications) match nothing and pass
            let residues = g.residues(target);
            if peptide[matched..].starts_with(residues) {
                dfs(g, peptide, target, matched + residues.len(), path, out);
            }
        }
        path.pop();
    }
}

/// Describes the path given by `edges` (from [`find_paths`]).
pub fn describe(g: &FullGraph, edges: &[usize]) -> Construction {
    let mut c = Construction {
        accession: String::new(),
        start: None,
        end: None,
        missed_cleavages: 0,
        variants: 0,
        ptms: 0,
        mass: 0,
        qualifiers: Vec::new(),
    };
    let mut iso = 0u8;
    // first and last residue node, each with the path edge entering it
    let mut first = None;
    let mut last = None;
    for &e in edges {
        let target = g.targets[e] as usize;
        c.mass += g.mono_weight[target];
        c.missed_cleavages += g.cleaved[e] as u32;
        c.variants += g.var_count[e] as u32;
        let q = &g.qualifiers[e];
        if !q.is_empty() {
            c.ptms += count_varmods(q.as_bytes());
            c.qualifiers.push(q.clone());
        }
        if !g.residues(target).is_empty() {
            iso = iso.max(g.iso_index[target]);
            first.get_or_insert((target, e));
            last = Some((target, e));
        }
    }
    // isoform position where the node has one, else the canonical one; a variant node has
    // neither, its residues start where the feature on its in-edge is located
    let pos = |(n, in_edge): (usize, usize)| {
        let p = if g.iso_position[n] != NO_POSITION {
            g.iso_position[n]
        } else {
            g.position[n]
        };
        if p != NO_POSITION {
            Some(p as u32)
        } else {
            first_location(g.qualifiers[in_edge].as_bytes())
        }
    };
    c.start = first.and_then(pos);
    c.end = last.and_then(|l| pos(l).map(|p| p + g.residues(l.0).len() as u32 - 1));
    c.accession = g
        .accessions
        .get(iso as usize)
        .or(g.accessions.first())
        .cloned()
        .unwrap_or_default();
    c
}
