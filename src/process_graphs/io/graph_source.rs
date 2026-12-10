//! Where the reader gets its graphs from (a `.bpcsr` file, converted on the fly).

use std::sync::{RwLock, RwLockReadGuard};

use anyhow::{Result, ensure};

use crate::{process_graphs::graph::ProteinGraph, shared::GraphIndex};

/// Graphs that can be read from the start once per pass, plus their accession names.
pub trait GraphSource: Send + Sync {
    /// Accession names indexed by the `acc_id` of the graphs.
    fn accessions(&self) -> &AccessionNames;
    /// A fresh stream over all graphs, from the first.
    fn graphs(&self) -> Result<Box<dyn GraphStream + '_>>;
    /// Where each graph starts in the source, once a stream has read all graphs.
    fn graph_index(&self) -> Result<Option<GraphIndex>>;
}

/// One read over all graphs of a [`GraphSource`].
pub trait GraphStream {
    /// The next graph, `None` after the last.
    fn next_graph(&mut self) -> Result<Option<ProteinGraph>>;
}

/// Accession names by id, ids in order of first appearance. A source either knows all
/// names up front, or learns them while the graphs are read.
#[derive(Debug, Default)]
pub struct AccessionNames {
    /// names of ids `0..len`; the reader appends, the dispatchers read for their log
    names: RwLock<Vec<String>>,
}

impl AccessionNames {
    /// All names known.
    pub fn complete(names: Vec<String>) -> Self {
        Self {
            names: RwLock::new(names),
        }
    }

    fn read(&self) -> RwLockReadGuard<'_, Vec<String>> {
        self.names.read().unwrap_or_else(|e| e.into_inner())
    }

    /// Records the name of `id`. Ids arrive in order of first appearance, so `id` is
    /// either known or the next one.
    pub fn learn(&self, id: u32, name: &str) -> Result<()> {
        let id = id as usize;
        if id < self.read().len() {
            return Ok(());
        }
        let mut names = self.names.write().unwrap_or_else(|e| e.into_inner());
        ensure!(
            id == names.len(),
            "accession id {id} out of order ({} known)",
            names.len()
        );
        names.push(name.to_owned());
        Ok(())
    }

    /// Names of the ids known so far (ids `0..k`).
    pub fn known(&self) -> Vec<String> {
        self.read().clone()
    }

    /// Name of `id` for logs: the name, or `#id` if not known.
    pub fn display(&self, id: u32) -> String {
        self.read()
            .get(id as usize)
            .cloned()
            .unwrap_or_else(|| format!("#{id}"))
    }
}
