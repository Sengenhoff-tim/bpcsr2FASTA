//! Recovers how output peptides were built (isoform, positions, variants, modifications,
//! missed cleavages) from a run's output and the input `.bpcsr`, without storing it per
//! peptide: `graphs.idx` says where each graph starts, and the graphs of the requested
//! peptides are read and searched again for the paths that spell them.

pub mod full_graph;
pub mod output_files;
pub mod paths;

use std::{
    collections::{BTreeMap, BTreeSet, HashMap},
    fs::File,
    io::{BufReader, Seek, SeekFrom},
    path::Path,
};

use anyhow::{Context, Result, ensure};

pub use full_graph::{FullGraph, read_full_graph};
pub use output_files::{Peptide, RunOutput};
pub use paths::{Construction, Limits, describe, find_paths};

use crate::shared::{GRAPH_INDEX_FILE, GraphIndex};

/// One way a peptide is built from one graph.
#[derive(Debug, Clone, PartialEq)]
pub struct Recovered {
    pub peptide: u64,
    pub construction: Construction,
}

/// The constructions of the peptides with header ids `ids` from the run output in
/// `outdir`. `graphs` overrides the `.bpcsr` recorded in `graphs.idx` (e.g. after moving
/// it); it must still have the recorded size. Peptides come in id order, their paths in
/// graph and path order. A peptide no path spells is returned in `unexplained`.
pub fn recover(outdir: &Path, ids: &BTreeSet<u64>, graphs: Option<&Path>) -> Result<Recovery> {
    let output = RunOutput::open(outdir)?;
    let index = GraphIndex::read(&outdir.join(GRAPH_INDEX_FILE))?;
    let source = graphs.unwrap_or(&index.source);
    let len = std::fs::metadata(source)
        .with_context(|| format!("reading size of {}", source.display()))?
        .len();
    ensure!(
        len == index.source_len,
        "{} has {len} bytes, but was indexed with {}: not the input of this run",
        source.display(),
        index.source_len
    );
    let names = output.accessions()?;
    let peptides = output.peptides(ids)?;

    let mut offsets: HashMap<u32, Vec<u64>> = HashMap::new();
    for g in &index.graphs {
        offsets.entry(g.acc_id).or_default().push(g.offset);
    }
    // read every needed graph once: graph offset -> (peptide, accession id)
    let mut work: BTreeMap<u64, Vec<(usize, u32)>> = BTreeMap::new();
    for (i, p) in peptides.iter().enumerate() {
        for &acc in &p.acc_ids {
            let at = offsets
                .get(&acc)
                .with_context(|| format!("accession id {acc} not in {GRAPH_INDEX_FILE}"))?;
            for &offset in at {
                work.entry(offset).or_default().push((i, acc));
            }
        }
    }

    let mut file =
        File::open(source).with_context(|| format!("opening {}", source.display()))?;
    let mut found: Vec<Vec<Construction>> = vec![Vec::new(); peptides.len()];
    for (offset, users) in work {
        file.seek(SeekFrom::Start(offset))?;
        let g = read_full_graph(&mut BufReader::new(&mut file))
            .with_context(|| format!("reading the graph at byte {offset}"))?;
        for (i, acc) in users {
            let name = names.get(acc as usize).map(String::as_str);
            ensure!(
                g.accessions.first().map(String::as_str) == name,
                "graph at byte {offset} is {:?}, expected accession {name:?}",
                g.accessions.first()
            );
            let p = &peptides[i];
            found[i].extend(find_paths(&g, &p.seq).iter().map(|e| describe(&g, e)));
        }
    }

    let mut recovery = Recovery::default();
    for (p, constructions) in peptides.iter().zip(found) {
        if constructions.is_empty() {
            recovery.unexplained.push(p.id);
        }
        recovery
            .rows
            .extend(constructions.into_iter().map(|construction| Recovered {
                peptide: p.id,
                construction,
            }));
    }
    Ok(recovery)
}

#[derive(Debug, Default)]
pub struct Recovery {
    pub rows: Vec<Recovered>,
    /// peptides without any path in their graphs (should not happen)
    pub unexplained: Vec<u64>,
}
