//! Output files:
//!
//! - `peptides.fasta`: `>pg|{start}:{count - 1}` + sequence (60 residues per line)
//! - `metadata.bin`: one byte with the accession id width (always 4), then the accession
//!   ids of all peptides in fasta order, u32 little endian each. Peptide `k` owns the ids
//!   `start..start + count` of its header.
//! - `accessions.csv`: `id,accession`
//! - `graphs.idx`: byte offset of every graph in the input `.bpcsr` (see
//!   `input/format/graph_index.rs`), never compressed
//! - `run_params.txt`: the run's limits and merged queries for `recover_metadata` (see
//!   `run_record.rs`), never compressed
//!
//! With `zip`, every file is gzip compressed (`.gz` appended). `peptides.fasta.gz` and
//! `metadata.bin.gz` consist of one gzip member per output batch (see [`encode`]);
//! gzip readers that stop after the first member (Python's `gzip` reads all) would see
//! only a part.

use std::{
    fmt::Write,
    fs::{self, create_dir_all},
    io::Write as _,
    path::{Path, PathBuf},
};

use anyhow::{Context, Result};
use flate2::{Compression, write::GzEncoder};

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
    // small (one line per graph): formatted and compressed at once
    let mut csv = String::from("id,accession\n");
    for (id, acc) in accessions.iter().enumerate() {
        writeln!(csv, "{id},{acc}")?;
    }
    fs::write(&path, encode(csv.into_bytes(), zip)?)
        .with_context(|| format!("writing {}", path.display()))
}

/// `bytes` as they go into the file: plain, or one complete gzip member at level `zip`.
/// Every buffer becomes a gzip member of its own, so senders compress in parallel and the
/// file is their concatenation.
pub fn encode(bytes: Vec<u8>, zip: Option<u32>) -> Result<Vec<u8>> {
    match zip {
        Some(level) => gzip_member(&bytes, level),
        None => Ok(bytes),
    }
}

fn gzip_member(bytes: &[u8], level: u32) -> Result<Vec<u8>> {
    let mut enc = GzEncoder::new(
        Vec::with_capacity(bytes.len() / 3 + 64),
        Compression::new(level),
    );
    enc.write_all(bytes)?;
    Ok(enc.finish()?)
}
