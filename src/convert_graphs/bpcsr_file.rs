//! A `.bpcsr` file as graph source: every pass parses the graphs again. A converted copy
//! would not pay off: it is about as large as the `.bpcsr` (the pdbs dominate both), and
//! parsing is not the limit.

use std::{
    fs::File,
    path::{Path, PathBuf},
    sync::{Arc, OnceLock},
};

use anyhow::{Context, Result};
use tracing::info;

use super::bpcsr_reader::BpcsrGraphs;
use crate::{
    process_graphs::{
        graph::ProteinGraph,
        io::{AccessionNames, GraphSource, GraphStream},
    },
    shared::{GraphIndex, GraphLocation, ReadAhead},
};

/// Opens the graphs of the `.bpcsr` at `input` for traversal.
pub fn open_graphs(input: &Path) -> Result<Arc<dyn GraphSource>> {
    info!("INPUT {}", input.display());
    Ok(Arc::new(BpcsrFile::open(input)?))
}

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
        File::open(path).with_context(|| format!("opening {}", path.display()))?;
        Ok(Self {
            path: path.to_path_buf(),
            accessions: AccessionNames::default(),
            locations: OnceLock::new(),
        })
    }
}

impl GraphSource for BpcsrFile {
    fn accessions(&self) -> &AccessionNames {
        &self.accessions
    }

    fn graphs(&self) -> Result<Box<dyn GraphStream + '_>> {
        let file =
            File::open(&self.path).with_context(|| format!("opening {}", self.path.display()))?;
        Ok(Box::new(BpcsrStream {
            graphs: BpcsrGraphs::new(ReadAhead::new(file)?),
            accessions: &self.accessions,
            locations: &self.locations,
        }))
    }

    fn graph_index(&self) -> Result<Option<GraphIndex>> {
        self.locations
            .get()
            .map(|l| GraphIndex::new(&self.path, l.clone()))
            .transpose()
    }
}

struct BpcsrStream<'a> {
    graphs: BpcsrGraphs<ReadAhead>,
    accessions: &'a AccessionNames,
    locations: &'a OnceLock<Vec<GraphLocation>>,
}

impl GraphStream for BpcsrStream<'_> {
    fn next_graph(&mut self) -> Result<Option<ProteinGraph>> {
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
