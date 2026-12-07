use std::{
    fs::{File, create_dir_all},
    io::BufReader,
    path::{Path, PathBuf},
    sync::Arc,
};

use anyhow::{Context, Result};
use tracing::info;

use super::{BpcsrFile, bpcsr_reader::BpcsrGraphs};
use crate::process_graphs::io::{
    GraphSource,
    arena_io::{ArenaFile, ArenaWriter, EXTENSION, is_arena_file},
};

/// Opens the graphs of `input` for traversal. An arena file is used as-is. A `.bpcsr`
/// is converted into an arena file in `outdir` if `manifest` is set (worth it when the
/// graphs are read in several passes), otherwise it is parsed on the fly in every pass.
pub fn open_graphs(input: &Path, outdir: &Path, manifest: bool) -> Result<Arc<dyn GraphSource>> {
    if manifest || is_arena_file(input)? {
        let path = prepare_graphs(input, outdir)?;
        return Ok(Arc::new(ArenaFile::open(&path)?));
    }
    info!(
        "INPUT {} is read without conversion (single pass)",
        input.display()
    );
    Ok(Arc::new(BpcsrFile::open(input)?))
}

/// Returns the path of an arena file for `input`: `input` itself if it already is one,
/// otherwise the result of converting it into `outdir`.
pub fn prepare_graphs(input: &Path, outdir: &Path) -> Result<PathBuf> {
    if is_arena_file(input)? {
        info!("INPUT {} is already converted", input.display());
        return Ok(input.to_path_buf());
    }

    create_dir_all(outdir).with_context(|| format!("failed to create {}", outdir.display()))?;
    let output = outdir.join("graphs").with_extension(EXTENSION);
    let (graphs, accessions) = convert_graphs(input, &output)?;
    info!(
        "CONVERTED {} graphs ({} accessions) to {}",
        graphs,
        accessions,
        output.display()
    );
    Ok(output)
}

/// Converts every graph of a .bpcsr file into the arena format.
/// Returns the number of graphs and of distinct accessions.
pub fn convert_graphs(input: &Path, output: &Path) -> Result<(usize, usize)> {
    let reader =
        BufReader::new(File::open(input).with_context(|| format!("opening {}", input.display()))?);
    let mut graphs = BpcsrGraphs::new(reader);
    let mut writer = ArenaWriter::create(output)?;

    while let Some(graph) = graphs.next_graph()? {
        writer.write_graph(&graph)?;
    }

    let total = graphs.count();
    let accessions = graphs.into_accessions();
    writer.finish(accessions.names())?;
    Ok((total, accessions.names().len()))
}
