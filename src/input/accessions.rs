//! Accession names: interned to ids while parsing ([`AccessionTable`]), and the names of
//! the ids shared with the rest of the run ([`AccessionNames`]).

use std::{
    collections::HashMap,
    sync::{RwLock, RwLockReadGuard},
};

use anyhow::{Context, Result, ensure};

/// Global accession → id mapping, ids in order of first appearance.
#[derive(Debug, Default)]
pub struct AccessionTable {
    ids: HashMap<String, u32>,
    names: Vec<String>,
}

impl AccessionTable {
    /// The id of `accession`; a new one gets the next id (allocating only then).
    pub fn intern(&mut self, accession: &str) -> Result<u32> {
        if let Some(&id) = self.ids.get(accession) {
            return Ok(id);
        }
        let id = u32::try_from(self.names.len()).context("more than 2^32 accessions")?;
        self.names.push(accession.to_owned());
        self.ids.insert(accession.to_owned(), id);
        Ok(id)
    }

    pub fn names(&self) -> &[String] {
        &self.names
    }
}

/// Accession names by id, ids in order of first appearance. Either all names are known up
/// front, or they are learned while the graphs are read.
#[derive(Debug, Default)]
pub struct AccessionNames {
    /// names of ids `0..len`; the reader appends and reads for its log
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
