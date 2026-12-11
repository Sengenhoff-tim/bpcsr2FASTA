//! Reads graphs from the .bpcsr files produced by protgraph.

use std::io::{BufRead, ErrorKind};

use anyhow::{Context, Result, anyhow, ensure};
use byteorder::{BigEndian, ReadBytesExt};

use super::{
    CountingReader, binary_read::read_bytes, binary_read::read_cstring_into,
    binary_read::read_i64_vec, binary_read::skip_bytes, sections::read_edge_ends,
    sections::read_pdbs, sections::read_sequences, sections::read_targets,
};
use super::{GraphLocation, count_varmods};
use crate::{
    graph::{ProteinGraph, RawEdge, RawNode},
    input::AccessionTable,
};

/// Reads the graphs of a .bpcsr stream one after another, interning their accessions and
/// recording where each graph starts.
pub struct BpcsrGraphs<R> {
    reader: CountingReader<R>,
    accessions: AccessionTable,
    locations: Vec<GraphLocation>,
}

impl<R: BufRead> BpcsrGraphs<R> {
    pub fn new(reader: R) -> Self {
        Self {
            reader: CountingReader::new(reader),
            accessions: AccessionTable::default(),
            locations: Vec::new(),
        }
    }

    /// The next graph, `None` at the end of the input.
    pub fn next_graph(&mut self) -> Result<Option<ProteinGraph>> {
        let offset = self.reader.position();
        let Some(num_acc) = read_accession_count(&mut self.reader)? else {
            return Ok(None);
        };
        let graph = read_single_graph(num_acc, &mut self.reader, &mut self.accessions)
            .with_context(|| format!("converting graph {}", self.count()))?;
        self.locations.push(GraphLocation {
            acc_id: graph.acc_id(),
            offset,
        });
        Ok(Some(graph))
    }

    /// Number of graphs read so far.
    pub fn count(&self) -> usize {
        self.locations.len()
    }

    /// Where each graph read so far starts in the input, in reading order.
    pub fn take_locations(&mut self) -> Vec<GraphLocation> {
        std::mem::take(&mut self.locations)
    }

    /// Accession names interned so far, by id.
    pub fn accession_names(&self) -> &[String] {
        self.accessions.names()
    }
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
/// data are skipped, of the qualifiers only the `VARMOD` count is kept.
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
    // Qualifiers (QU): one string per edge, only its variable modifications are kept
    let mut ptms = Vec::with_capacity(n_edges);
    for _ in 0..n_edges {
        read_cstring_into(reader, scratch).context("reading qualifiers")?;
        ptms.push(count_varmods(scratch).min(u8::MAX as u32) as u8);
    }
    let ft_count = read_bytes(reader, n_edges).context("reading variant count")?;
    let (pdbs, pdb_ends) = read_pdbs(reader, n_nodes, n_pdbs).context("reading pdbs")?;

    let edges: Vec<RawEdge> = (0..n_edges)
        .map(|e| RawEdge {
            target: targets[e],
            variants: ft_count[e],
            ptms: ptms[e],
            cleave: cleaved[e] != 0,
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
