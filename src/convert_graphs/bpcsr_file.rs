//! A `.bpcsr` file used as graph source without writing a `.pgarena`: every pass parses
//! the graphs again. Worth it when the graphs are read only once.

use std::{
    fs::File,
    path::{Path, PathBuf},
};

use anyhow::{Context, Result};

use super::bpcsr_reader::BpcsrGraphs;
use crate::{
    process_graphs::{
        graph::ProteinGraph,
        io::{AccessionNames, GraphSource, GraphStream},
    },
    shared::ReadAhead,
};

#[derive(Debug)]
pub struct BpcsrFile {
    path: PathBuf,
    accessions: AccessionNames,
}

impl BpcsrFile {
    /// Opens `path`; the accession names are learned while the graphs are read.
    pub fn open(path: &Path) -> Result<Self> {
        File::open(path).with_context(|| format!("opening {}", path.display()))?;
        Ok(Self {
            path: path.to_path_buf(),
            accessions: AccessionNames::default(),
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
        }))
    }
}

struct BpcsrStream<'a> {
    graphs: BpcsrGraphs<ReadAhead>,
    accessions: &'a AccessionNames,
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
        }
        Ok(graph)
    }
}
