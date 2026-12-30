//! A `.bpcsr` file as graph source: every pass parses the graphs again. A converted copy
//! would not pay off: it is about as large as the `.bpcsr` (the pdbs dominate both), and
//! parsing is not the limit.

use std::{
    fs::File,
    io::{BufReader, Read},
    path::{Path, PathBuf},
    sync::{Arc, OnceLock},
};

use anyhow::{Context, Result, ensure};
use flate2::read::MultiGzDecoder;
use tracing::info;

use super::{AccessionNames, BpcsrGraphs, GRAPH_INDEX_FILE, GraphIndex, GraphLocation, ReadAhead};
use crate::graph::ProteinGraph;

/// Opens the graphs of the `.bpcsr` at `input` (plain or gzipped) for traversal. An empty
/// input (no bytes, or none after decompressing) is an error: the run stops before it
/// creates its output or allocates its tables. Any other input holds a graph or fails to
/// parse.
pub fn open_graphs(input: &Path) -> Result<Arc<BpcsrFile>> {
    // `graphs.idx` records the input's absolute path as UTF-8, at the end of the run
    let absolute =
        std::path::absolute(input).with_context(|| format!("resolving {}", input.display()))?;
    ensure!(
        absolute.to_str().is_some(),
        "the input path {} is not valid UTF-8, which {GRAPH_INDEX_FILE} can't record; \
         rename the file or the directories above it",
        absolute.display()
    );
    let gzip = is_gzip(input)?;
    info!(
        "INPUT: {}{}",
        input.display(),
        if gzip { " (gzip)" } else { "" }
    );
    let mut first = [0u8; 1];
    let read = open_bpcsr(input)?
        .read(&mut first)
        .with_context(|| format!("reading {}", input.display()))?;
    ensure!(
        read > 0,
        "the input {} is empty: no graphs",
        input.display()
    );
    Ok(Arc::new(BpcsrFile::open(input)?))
}

/// First bytes of a gzip member.
const GZIP_MAGIC: [u8; 2] = [0x1f, 0x8b];

/// Whether the file at `path` is gzip compressed, by its first bytes. A plain `.bpcsr`
/// starts with the first graph's accession count (u32 big endian); starting with the gzip
/// magic would mean more than 500 million accessions.
pub fn is_gzip(path: &Path) -> Result<bool> {
    let mut start = Vec::with_capacity(GZIP_MAGIC.len());
    File::open(path)
        .with_context(|| format!("opening {}", path.display()))?
        .take(GZIP_MAGIC.len() as u64)
        .read_to_end(&mut start)?;
    Ok(start == GZIP_MAGIC)
}

/// The bytes of the `.bpcsr` at `path`, decompressed if it is gzipped (also concatenated
/// members, as `pigz` and `bgzip` write them). Offsets in `graphs.idx` count these bytes.
pub fn open_bpcsr(path: &Path) -> Result<Box<dyn Read + Send>> {
    let file = File::open(path).with_context(|| format!("opening {}", path.display()))?;
    Ok(if is_gzip(path)? {
        Box::new(MultiGzDecoder::new(BufReader::new(file)))
    } else {
        Box::new(file)
    })
}

/// The input of a run: read from the start once per pass, plus the accession names.
#[derive(Debug)]
pub struct BpcsrFile {
    path: PathBuf,
    accessions: AccessionNames,
    /// graph starts, from the first pass that read the whole file
    locations: OnceLock<Vec<GraphLocation>>,
}

impl BpcsrFile {
    /// Opens `path`; the accession names are learned while the graphs are read.
    pub fn open(path: &Path) -> Result<Self> {
        File::open(path).with_context(|| format!("opening input {}", path.display()))?;
        Ok(Self {
            path: path.to_path_buf(),
            accessions: AccessionNames::default(),
            locations: OnceLock::new(),
        })
    }

    /// The file's path.
    pub fn path(&self) -> &Path {
        &self.path
    }

    /// Accession names indexed by the `acc_id` of the graphs, as far as read.
    pub fn accessions(&self) -> &AccessionNames {
        &self.accessions
    }

    /// A fresh stream over all graphs, from the first.
    pub fn graphs(&self) -> Result<BpcsrStream<'_>> {
        // a gzipped input is decompressed on the read-ahead thread, off the parser
        Ok(BpcsrStream {
            graphs: BpcsrGraphs::new(ReadAhead::new(open_bpcsr(&self.path)?)?),
            accessions: &self.accessions,
            locations: &self.locations,
        })
    }

    /// Where each graph starts in the file, once a stream has read all graphs.
    pub fn graph_index(&self) -> Result<Option<GraphIndex>> {
        self.locations
            .get()
            .map(|l| GraphIndex::new(&self.path, l.clone()))
            .transpose()
    }
}

/// One read over all graphs of a [`BpcsrFile`].
pub struct BpcsrStream<'a> {
    graphs: BpcsrGraphs<ReadAhead>,
    accessions: &'a AccessionNames,
    locations: &'a OnceLock<Vec<GraphLocation>>,
}

impl BpcsrStream<'_> {
    /// The next graph, `None` after the last.
    pub fn next_graph(&mut self) -> Result<Option<ProteinGraph>> {
        let graph = self.graphs.next_graph()?;
        if let Some(g) = &graph {
            // ids follow the order of first appearance, the same in every pass; a known
            // name stays as it is
            let id = g.acc_id();
            self.accessions
                .learn(id, &self.graphs.accession_names()[id as usize])
                .with_context(|| format!("graph {}", self.graphs.count() - 1))?;
        } else {
            // every pass sees the same graphs at the same offsets; keep the first
            let _ = self.locations.set(self.graphs.take_locations());
        }
        Ok(graph)
    }
}
