//! Reads graphs from the .bpcsr files produced by protgraph.

use std::io::{BufRead, ErrorKind};

use std::ops::Range;

use anyhow::{Context, Result, anyhow};
use byteorder::{BigEndian, ReadBytesExt};
use tracing::debug;

use super::{
    CountingReader,
    binary_read::{read_bytes_into, read_cstring_into, read_i64s_into, skip_bytes},
    sections::{
        Counts, read_counts, read_edge_ends, read_first_accession, read_pdbs, read_sequences,
        read_targets,
    },
};
use super::{GraphLocation, binary_read::note_truncation, count_varmods};
use crate::{
    graph::{ProteinGraph, RawEdge, RawNode},
    input::AccessionTable,
    model::Interval,
};

/// Reads the graphs of a .bpcsr stream one after another, interning their accessions and
/// recording where each graph starts.
pub struct BpcsrGraphs<R> {
    reader: CountingReader<R>,
    accessions: AccessionTable,
    locations: Vec<GraphLocation>,
    scratch: GraphScratch,
}

impl<R: BufRead> BpcsrGraphs<R> {
    pub fn new(reader: R) -> Self {
        Self {
            reader: CountingReader::new(reader),
            accessions: AccessionTable::default(),
            locations: Vec::new(),
            scratch: GraphScratch::default(),
        }
    }

    /// The bytes of the reused sections, for tests of what a lying count allocates.
    #[cfg(test)]
    pub(crate) fn scratch_bytes(&self) -> usize {
        self.scratch.bytes()
    }

    /// The next graph, `None` at the end of the input.
    pub fn next_graph(&mut self) -> Result<Option<ProteinGraph>> {
        let offset = self.reader.position();
        let Some(num_acc) = read_accession_count(&mut self.reader)? else {
            // not counted in `MemoryPlan` (it depends on the input): part of the headroom
            debug!(
                "INPUT: {} MiB of scratch for reading a graph (the largest graph's sections)",
                self.scratch.bytes() >> 20
            );
            return Ok(None);
        };
        let graph = read_single_graph_with(
            num_acc,
            &mut self.reader,
            &mut self.accessions,
            &mut self.scratch,
        )
        .map_err(note_truncation)?;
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
        Err(e) => Err(anyhow!(e).context("reading the accession count")),
    }
}

/// The sections of one graph while it is read, reused for every graph of a reader: only
/// the arena (and the slice of nodes pointing into these) is allocated per graph. Their
/// capacity follows the largest graph read so far.
#[derive(Default)]
pub struct GraphScratch {
    cstring: Vec<u8>,
    edge_ends: Vec<u32>,
    targets: Vec<u32>,
    seq_codes: Vec<u8>,
    seq_ends: Vec<usize>,
    mono_weight: Vec<i64>,
    cleaved: Vec<u8>,
    ptms: Vec<u8>,
    var_count: Vec<u8>,
    pdbs: Vec<Interval>,
    pdb_ends: Vec<usize>,
    edges: Vec<RawEdge>,
    offsets: Vec<u32>,
}

impl GraphScratch {
    /// Bytes allocated.
    pub fn bytes(&self) -> usize {
        fn of<T>(v: &Vec<T>) -> usize {
            v.capacity() * size_of::<T>()
        }
        of(&self.cstring)
            + of(&self.edge_ends)
            + of(&self.targets)
            + of(&self.seq_codes)
            + of(&self.seq_ends)
            + of(&self.mono_weight)
            + of(&self.cleaved)
            + of(&self.ptms)
            + of(&self.var_count)
            + of(&self.pdbs)
            + of(&self.pdb_ends)
            + of(&self.edges)
            + of(&self.offsets)
    }
}

/// Reads one graph of a .bpcsr file produced by protgraph and lays it out as arena.
/// Only the first accession is kept (interned into `accessions`); positions and iso
/// data are skipped, of the qualifiers only the `VARMOD` count is kept.
/// A scratch per graph: the run reads through [`BpcsrGraphs`], which reuses one.
#[cfg(test)]
pub fn read_single_graph<R: BufRead>(
    num_acc: u32,
    reader: &mut R,
    accessions: &mut AccessionTable,
) -> Result<ProteinGraph> {
    read_single_graph_with(num_acc, reader, accessions, &mut GraphScratch::default())
}

/// [`read_single_graph`] with the sections in `scratch`, reused from graph to graph.
pub fn read_single_graph_with<R: BufRead>(
    num_acc: u32,
    reader: &mut R,
    accessions: &mut AccessionTable,
    scratch: &mut GraphScratch,
) -> Result<ProteinGraph> {
    let counts = read_counts(reader)?;
    let accession = read_first_accession(reader, num_acc, &mut scratch.cstring)?
        .unwrap_or_else(|| "(none)".to_string());
    let acc_id = accessions.intern(accession.clone())?;
    read_graph_body(reader, &counts, acc_id, scratch)
        .with_context(|| format!("accession {accession}"))
}

/// The sections after the accessions, in file order.
fn read_graph_body<R: BufRead>(
    reader: &mut R,
    counts: &Counts,
    acc_id: u32,
    s: &mut GraphScratch,
) -> Result<ProteinGraph> {
    let &Counts {
        n_nodes,
        n_edges,
        n_pdbs,
    } = counts;
    read_edge_ends(reader, n_nodes, n_edges, &mut s.edge_ends)?;
    read_targets(reader, n_edges, n_nodes, &mut s.targets)?;
    read_sequences(
        reader,
        n_nodes,
        &mut s.cstring,
        &mut s.seq_codes,
        &mut s.seq_ends,
    )?;
    // Position (PO): u16, Iso index (IS): u8, Iso position (IP): u16 per node, unused
    let unused = n_nodes
        .checked_mul(2 + 1 + 2)
        .context("position and iso data: size overflows")?;
    skip_bytes(reader, unused).context("skipping position and iso data")?;
    read_i64s_into(reader, n_nodes, &mut s.mono_weight).context("reading mono weights")?;
    read_bytes_into(reader, n_edges, &mut s.cleaved).context("reading cleaved")?;
    // Qualifiers (QU): one string per edge, only its variable modifications are kept
    s.ptms.clear();
    for _ in 0..n_edges {
        read_cstring_into(reader, &mut s.cstring).context("reading qualifiers")?;
        s.ptms
            .push(count_varmods(&s.cstring).min(u8::MAX as u32) as u8);
    }
    read_bytes_into(reader, n_edges, &mut s.var_count).context("reading variant count")?;
    read_pdbs(reader, n_nodes, n_pdbs, &mut s.pdbs, &mut s.pdb_ends).context("reading pdbs")?;

    s.edges.clear();
    s.edges.extend((0..n_edges).map(|e| RawEdge {
        target: s.targets[e],
        variants: s.var_count[e],
        ptms: s.ptms[e],
        cleaved: s.cleaved[e] != 0,
    }));

    let span = |ends: &[usize], i: usize| -> Range<usize> {
        (if i == 0 { 0 } else { ends[i - 1] })..ends[i]
    };
    let edge_span = |i: usize| -> Range<usize> {
        (if i == 0 {
            0
        } else {
            s.edge_ends[i - 1] as usize
        })..s.edge_ends[i] as usize
    };
    let nodes: Vec<RawNode> = (0..n_nodes)
        .map(|i| RawNode {
            mono_weight: s.mono_weight[i],
            pdbs: &s.pdbs[span(&s.pdb_ends, i)],
            edges: &s.edges[edge_span(i)],
            seq: &s.seq_codes[span(&s.seq_ends, i)],
        })
        .collect();

    ProteinGraph::build_with(acc_id, &nodes, &mut s.offsets)
}
