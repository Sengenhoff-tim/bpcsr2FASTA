//! Reads graphs from the .bpcsr files produced by protgraph.

use std::io::{BufRead, ErrorKind};

use anyhow::{Context, Result, anyhow, ensure};
use byteorder::{BigEndian, ReadBytesExt};

use super::{
    AccessionTable,
    binary_read::{read_bytes, read_cstring_into, read_i64_vec, skip_bytes},
    bpcsr_sections::{read_edge_ends, read_pdbs, read_sequences, read_targets},
};
use crate::process_graphs::graph::{ProteinGraph, RawEdge, RawNode};

/// Reads the graphs of a .bpcsr stream one after another, interning their accessions.
pub struct BpcsrGraphs<R> {
    reader: R,
    accessions: AccessionTable,
    n: usize,
}

impl<R: BufRead> BpcsrGraphs<R> {
    pub fn new(reader: R) -> Self {
        Self {
            reader,
            accessions: AccessionTable::default(),
            n: 0,
        }
    }

    /// The next graph, `None` at the end of the input.
    pub fn next_graph(&mut self) -> Result<Option<ProteinGraph>> {
        let Some(num_acc) = read_accession_count(&mut self.reader)? else {
            return Ok(None);
        };
        let graph = read_single_graph(num_acc, &mut self.reader, &mut self.accessions)
            .with_context(|| format!("converting graph {}", self.n))?;
        self.n += 1;
        Ok(Some(graph))
    }

    /// Number of graphs read so far.
    pub fn count(&self) -> usize {
        self.n
    }

    pub fn into_accessions(self) -> AccessionTable {
        self.accessions
    }
}

/// Collects the accession table of a .bpcsr stream without building any graph: the
/// accessions are interned in file order, so ids match those of [`BpcsrGraphs`].
pub fn scan_accessions<R: BufRead>(reader: &mut R) -> Result<AccessionTable> {
    let mut accessions = AccessionTable::default();
    let mut scratch = Vec::new();
    let mut n = 0usize;
    while let Some(num_acc) = read_accession_count(reader)? {
        scan_graph(num_acc, reader, &mut accessions, &mut scratch)
            .with_context(|| format!("scanning graph {n}"))?;
        n += 1;
    }
    Ok(accessions)
}

/// Interns the accession of one graph and skips its body.
fn scan_graph<R: BufRead>(
    num_acc: u32,
    reader: &mut R,
    accessions: &mut AccessionTable,
    scratch: &mut Vec<u8>,
) -> Result<()> {
    let header = read_header(num_acc, reader, scratch)?;
    accessions.intern(header.accession)?;
    let (nodes, edges, pdbs) = (header.n_nodes, header.n_edges, header.n_pdbs);
    let bytes = |count: usize, size: usize| {
        count
            .checked_mul(size)
            .context("section size overflows usize")
    };

    // NO (u32 per node) and ED (u32 per edge)
    skip_bytes(reader, bytes(nodes + edges, 4)?).context("skipping nodes and edges")?;
    for _ in 0..nodes {
        read_cstring_into(reader, scratch).context("skipping sequences")?;
    }
    // PO/IS/IP (5 bytes per node), mono weights (i64 per node), cleaved (u8 per edge)
    skip_bytes(reader, bytes(nodes, 5 + 8)? + edges).context("skipping node data")?;
    for _ in 0..edges {
        read_cstring_into(reader, scratch).context("skipping qualifiers")?;
    }
    // variant counts (u8 per edge), pdbs (2 × i64 per slot)
    skip_bytes(reader, edges + bytes(bytes(nodes, pdbs)?, 16)?).context("skipping pdbs")?;
    Ok(())
}

/// The accession count that starts every graph, `None` at the end of the input.
fn read_accession_count<R: BufRead>(reader: &mut R) -> Result<Option<u32>> {
    match reader.read_u32::<BigEndian>() {
        Ok(n) => Ok(Some(n)),
        Err(e) if e.kind() == ErrorKind::UnexpectedEof => Ok(None),
        Err(e) => Err(anyhow!("Failed to read graph count: {}", e)),
    }
}

/// Counts and first accession of a graph.
struct Header {
    n_nodes: usize,
    n_edges: usize,
    n_pdbs: usize,
    accession: String,
}

/// Reads the counts and the accessions (AC) of one graph: `num_acc` NUL-terminated
/// strings, only the first is kept.
fn read_header<R: BufRead>(num_acc: u32, reader: &mut R, scratch: &mut Vec<u8>) -> Result<Header> {
    let n_nodes = reader
        .read_u32::<BigEndian>()
        .context("reading node count")? as usize;
    let n_edges = reader
        .read_u32::<BigEndian>()
        .context("reading edge count")? as usize;
    let n_pdbs = reader
        .read_u32::<BigEndian>()
        .context("reading pdb count")? as usize;

    let mut accession = None;
    for _ in 0..num_acc {
        read_cstring_into(reader, scratch).context("reading accession")?;
        accession.get_or_insert_with(|| scratch.iter().map(|&b| b as char).collect::<String>());
    }
    Ok(Header {
        n_nodes,
        n_edges,
        n_pdbs,
        accession: accession.unwrap_or_else(|| "unknown".to_string()),
    })
}

/// Reads one graph of a .bpcsr file produced by protgraph and lays it out as arena.
/// Only the first accession is kept (interned into `accessions`); positions and iso
/// data are skipped.
pub fn read_single_graph<R: BufRead>(
    num_acc: u32,
    reader: &mut R,
    accessions: &mut AccessionTable,
) -> Result<ProteinGraph> {
    let mut scratch = Vec::new();
    let header = read_header(num_acc, reader, &mut scratch)?;
    let acc_id = accessions.intern(header.accession.clone())?;
    read_graph_body(
        reader,
        header.n_nodes,
        header.n_edges,
        header.n_pdbs,
        acc_id,
        &mut scratch,
    )
    .with_context(|| format!("reading graph of accession '{}'", header.accession))
}

/// The sections after the accessions, in file order.
fn read_graph_body<R: BufRead>(
    reader: &mut R,
    n_nodes: usize,
    n_edges: usize,
    n_pdbs: usize,
    acc_id: u32,
    scratch: &mut Vec<u8>,
) -> Result<ProteinGraph> {
    ensure!(n_nodes > 0, "graph has no nodes");

    let edge_ends = read_edge_ends(reader, n_nodes, n_edges)?;
    let targets = read_targets(reader, n_edges, n_nodes)?;
    let (seq_codes, seq_ends) = read_sequences(reader, n_nodes, scratch)?;
    // Position (PO): u16, Iso index (IS): u8, Iso position (IP): u16 per node, unused
    skip_bytes(reader, n_nodes * (2 + 1 + 2)).context("skipping position and iso data")?;
    let mono_weight = read_i64_vec(reader, n_nodes).context("reading mono weights")?;
    let cleaved = read_bytes(reader, n_edges).context("reading cleaved")?;
    // Qualifiers (QU): one string per edge, unused
    for _ in 0..n_edges {
        read_cstring_into(reader, scratch).context("reading qualifiers")?;
    }
    let ft_count = read_bytes(reader, n_edges).context("reading variant count")?;
    let (pdbs, pdb_ends) = read_pdbs(reader, n_nodes, n_pdbs).context("reading pdbs")?;

    let edges: Vec<RawEdge> = targets
        .iter()
        .zip(&ft_count)
        .zip(&cleaved)
        .map(|((&target, &features), &cl)| RawEdge {
            target,
            features,
            cleave: cl != 0,
        })
        .collect();

    let range = |ends: &[usize], i: usize| (if i == 0 { 0 } else { ends[i - 1] })..ends[i];
    let edge_ends: Vec<usize> = edge_ends.iter().map(|&e| e as usize).collect();
    let nodes: Vec<RawNode> = (0..n_nodes)
        .map(|i| RawNode {
            mono_weight: mono_weight[i],
            pdbs: &pdbs[range(&pdb_ends, i)],
            edges: &edges[range(&edge_ends, i)],
            seq: &seq_codes[range(&seq_ends, i)],
        })
        .collect();

    ProteinGraph::build(acc_id, &nodes)
}
