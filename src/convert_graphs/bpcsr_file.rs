//! A `.bpcsr` file used as graph source without writing a `.pgarena`: every pass parses
//! the graphs again. Worth it when the graphs are read only once.

use std::{
    fs::File,
    io::BufReader,
    path::{Path, PathBuf},
};

use anyhow::{Context, Result, ensure};

use super::bpcsr_reader::{BpcsrGraphs, scan_accessions};
use crate::process_graphs::{
    graph::ProteinGraph,
    io::{GraphSource, GraphStream},
};

#[derive(Debug, Clone)]
pub struct BpcsrFile {
    path: PathBuf,
    accessions: Vec<String>,
}

impl BpcsrFile {
    /// Opens `path` and collects its accession table (one read over the file that skips
    /// the graph bodies), since the run needs the number of accessions up front.
    pub fn open(path: &Path) -> Result<Self> {
        let mut reader = BufReader::new(
            File::open(path).with_context(|| format!("opening {}", path.display()))?,
        );
        let accessions = scan_accessions(&mut reader)
            .with_context(|| format!("scanning accessions of {}", path.display()))?;
        Ok(Self {
            path: path.to_path_buf(),
            accessions: accessions.names().to_vec(),
        })
    }
}

impl GraphSource for BpcsrFile {
    fn accessions(&self) -> &[String] {
        &self.accessions
    }

    fn graphs(&self) -> Result<Box<dyn GraphStream>> {
        let file =
            File::open(&self.path).with_context(|| format!("opening {}", self.path.display()))?;
        Ok(Box::new(BpcsrStream {
            graphs: BpcsrGraphs::new(BufReader::new(file)),
            n_accessions: self.accessions.len(),
        }))
    }
}

struct BpcsrStream {
    graphs: BpcsrGraphs<BufReader<File>>,
    n_accessions: usize,
}

impl GraphStream for BpcsrStream {
    fn next_graph(&mut self) -> Result<Option<ProteinGraph>> {
        let graph = self.graphs.next_graph()?;
        if let Some(g) = &graph {
            // ids follow the order of first appearance, as in the scan
            ensure!(
                (g.acc_id() as usize) < self.n_accessions,
                "graph {} has an accession the scan did not see (file changed?)",
                self.graphs.count() - 1
            );
        }
        Ok(graph)
    }
}
