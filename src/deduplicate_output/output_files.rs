//! Output files:
//!
//! - `peptides.fasta`: `>pg|{start}:{count - 1}` + sequence (60 residues per line)
//! - `metadata.bin`: one byte with the accession id width (always 4), then the accession
//!   ids of all peptides in fasta order, u32 little endian each. Peptide `k` owns the ids
//!   `start..start + count` of its header.
//! - `accessions.csv`: `id,accession`
//! - `graphs.idx`: byte offset of every graph in the input `.bpcsr` (see
//!   `shared::graph_index`), never compressed
//!
//! With `zip`, every file is gzip compressed (`.gz` appended). `peptides.fasta.gz` and
//! `metadata.bin.gz` consist of one gzip member per output batch (see `output_sink`);
//! gzip readers that stop after the first member (Python's `gzip` reads all) would see
//! only a part.

use std::{
    fs::{File, create_dir_all},
    io::{BufWriter, Write},
    path::{Path, PathBuf},
};

use anyhow::{Context, Result};
use flate2::{Compression, write::GzEncoder};

use super::io::WriterWrapper;

/// Output file names in the output directory; `.gz` is appended with `--zip`.
pub const PEPTIDES_FILE: &str = "peptides.fasta";
/// Accession ids per peptide, in `peptides.fasta` order.
pub const METADATA_FILE: &str = "metadata.bin";
/// `id,accession` per accession id.
pub const ACCESSIONS_FILE: &str = "accessions.csv";

pub fn output_path(outdir: &Path, name: &str, zip: bool) -> PathBuf {
    if zip {
        outdir.join(format!("{name}.gz"))
    } else {
        outdir.join(name)
    }
}

/// Writes the accession table (`id,accession`), gzipped at level `zip` if given.
pub fn write_accessions(outdir: &Path, accessions: &[String], zip: Option<u32>) -> Result<()> {
    create_dir_all(outdir)?;
    let path = output_path(outdir, ACCESSIONS_FILE, zip.is_some());
    let file = File::create(&path).with_context(|| format!("creating {}", path.display()))?;
    let inner = match zip {
        Some(level) => WriterWrapper::Compressed(GzEncoder::new(file, Compression::new(level))),
        None => WriterWrapper::Uncompressed(file),
    };
    let mut writer = BufWriter::new(inner);
    writeln!(writer, "id,accession")?;
    for (id, acc) in accessions.iter().enumerate() {
        writeln!(writer, "{id},{acc}")?;
    }
    writer.flush()?;
    if let WriterWrapper::Compressed(enc) = writer.into_inner().map_err(|e| e.into_error())? {
        enc.finish()?;
    }
    Ok(())
}
