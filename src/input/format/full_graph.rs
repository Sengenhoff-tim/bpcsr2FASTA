//! One graph of a `.bpcsr` with every section the traversal skips: all accessions
//! (isoforms included), positions, isoform data and the edge qualifiers.

use std::{io::BufRead, ops::Range};

use anyhow::{Context, Result, ensure};
use byteorder::{BigEndian, ReadBytesExt};

use super::{
    binary_read::read_bytes, binary_read::read_cstring_into, binary_read::read_i64_vec,
    binary_read::read_u32_vec, binary_read::skip_bytes,
};

/// Unset position (protgraph exports -1 as the largest u16).
pub const NO_POSITION: u16 = u16::MAX;

/// A graph as protgraph exported it. Node 0 is the root, the last node the terminal.
#[derive(Debug, Clone, PartialEq)]
pub struct FullGraph {
    /// AC: the canonical accession first, then the isoforms
    pub accessions: Vec<String>,
    /// NO: cumulative end of each node's edges
    pub edge_ends: Vec<u32>,
    /// ED: target node per edge
    pub targets: Vec<u32>,
    /// SQ: residues per node as written (root and terminal carry markers, not residues)
    pub seqs: Vec<Vec<u8>>,
    /// PO: 1-based position in the canonical sequence
    pub position: Vec<u16>,
    /// IS: index into `accessions` (0 = canonical)
    pub iso_index: Vec<u8>,
    /// IP: 1-based position in the isoform
    pub iso_position: Vec<u16>,
    /// MW: mono weight per node (1e-9 Da)
    pub mono_weight: Vec<i64>,
    /// CL per edge
    pub cleaved: Vec<bool>,
    /// QU per edge, `&`-separated features (empty: none)
    pub qualifiers: Vec<String>,
    /// VC per edge: counted features (VARIANT by default)
    pub var_count: Vec<u8>,
}

impl FullGraph {
    pub fn n_nodes(&self) -> usize {
        self.edge_ends.len()
    }

    pub fn terminal(&self) -> usize {
        self.n_nodes() - 1
    }

    pub fn edges_of(&self, node: usize) -> Range<usize> {
        let start = if node == 0 {
            0
        } else {
            self.edge_ends[node - 1] as usize
        };
        start..self.edge_ends[node] as usize
    }

    /// Residues of `node`; none for root and terminal.
    pub fn residues(&self, node: usize) -> &[u8] {
        if node == 0 || node == self.terminal() {
            &[]
        } else {
            &self.seqs[node]
        }
    }
}

/// Reads the graph starting at the current position of `reader` (its accession count).
pub fn read_full_graph<R: BufRead>(reader: &mut R) -> Result<FullGraph> {
    let num_acc = reader
        .read_u32::<BigEndian>()
        .context("reading accession count")?;
    let n_nodes = reader
        .read_u32::<BigEndian>()
        .context("reading node count")? as usize;
    let n_edges = reader
        .read_u32::<BigEndian>()
        .context("reading edge count")? as usize;
    let n_pdbs = reader
        .read_u32::<BigEndian>()
        .context("reading pdb count")? as usize;
    ensure!(n_nodes > 0, "graph has no nodes");

    let mut scratch = Vec::new();
    let mut cstrings = |reader: &mut R, n: usize, what: &str| -> Result<Vec<Vec<u8>>> {
        (0..n)
            .map(|_| {
                read_cstring_into(reader, &mut scratch)
                    .with_context(|| format!("reading {what}"))?;
                Ok(scratch.clone())
            })
            .collect()
    };
    let utf8 = |bytes: Vec<u8>| String::from_utf8(bytes).context("not utf-8");

    let accessions = cstrings(reader, num_acc as usize, "accessions")?
        .into_iter()
        .map(utf8)
        .collect::<Result<_>>()?;
    let edge_ends = read_u32_vec(reader, n_nodes).context("reading nodes")?;
    ensure!(
        edge_ends.windows(2).all(|w| w[0] <= w[1])
            && edge_ends.last().is_some_and(|&e| e as usize == n_edges),
        "invalid edge offsets"
    );
    let targets = read_u32_vec(reader, n_edges).context("reading edges")?;
    ensure!(
        targets.iter().all(|&t| (t as usize) < n_nodes),
        "edge target out of range"
    );
    let seqs = cstrings(reader, n_nodes, "sequences")?;
    let mut position = vec![0u16; n_nodes];
    reader
        .read_u16_into::<BigEndian>(&mut position)
        .context("reading positions")?;
    let iso_index = read_bytes(reader, n_nodes).context("reading isoform indices")?;
    let mut iso_position = vec![0u16; n_nodes];
    reader
        .read_u16_into::<BigEndian>(&mut iso_position)
        .context("reading isoform positions")?;
    let mono_weight = read_i64_vec(reader, n_nodes).context("reading mono weights")?;
    let cleaved = read_bytes(reader, n_edges)
        .context("reading cleaved")?
        .into_iter()
        .map(|c| c != 0)
        .collect();
    let qualifiers = cstrings(reader, n_edges, "qualifiers")?
        .into_iter()
        .map(utf8)
        .collect::<Result<_>>()?;
    let var_count = read_bytes(reader, n_edges).context("reading variant counts")?;
    skip_bytes(reader, n_nodes * n_pdbs * 16).context("skipping pdbs")?;

    Ok(FullGraph {
        accessions,
        edge_ends,
        targets,
        seqs,
        position,
        iso_index,
        iso_position,
        mono_weight,
        cleaved,
        qualifiers,
        var_count,
    })
}
