//! The thread writing `peptides.fasta` and `metadata.bin` (see `output_files`).

use std::{
    fs::{File, create_dir_all},
    io::Write,
    path::Path,
    thread::{self, JoinHandle},
};

use anyhow::{Context, Result, anyhow, ensure};
use crossbeam_channel::{Receiver, Sender, bounded};

use super::{METADATA_FILE, PEPTIDES_FILE, compressed_stream::CompressedStream, output_path};
use crate::shared::{ACC_BYTES, OutputBatch};

const QUEUE_DEPTH: usize = 64;

#[derive(Debug, Default, Clone, Copy, PartialEq, Eq)]
pub struct OutputStats {
    pub peptides: u64,
    pub accessions: u64,
}

/// Owns the output files; accepts deduplicated batches from any thread and assigns ids.
pub struct OutputSink {
    tx: Sender<OutputBatch>,
    handle: JoinHandle<Result<OutputStats>>,
}

impl OutputSink {
    pub fn spawn(outdir: &Path, zip: bool) -> Result<Self> {
        create_dir_all(outdir)?;
        let create = |name| {
            let path = output_path(outdir, name, zip);
            File::create(&path).with_context(|| format!("creating {}", path.display()))
        };
        let peptides = CompressedStream::open(create(PEPTIDES_FILE)?, zip)?;
        let metadata = CompressedStream::open(create(METADATA_FILE)?, zip)?;

        let (tx, rx) = bounded::<OutputBatch>(QUEUE_DEPTH);
        let handle = thread::Builder::new()
            .name("output".into())
            .spawn(move || sink_loop(rx, peptides, metadata))?;
        Ok(Self { tx, handle })
    }

    pub fn sender(&self) -> Sender<OutputBatch> {
        self.tx.clone()
    }

    /// Waits until every sender is dropped and all batches are written.
    pub fn finish(self) -> Result<OutputStats> {
        drop(self.tx);
        self.handle
            .join()
            .map_err(|_| anyhow!("output thread panicked"))?
    }
}

fn sink_loop(
    rx: Receiver<OutputBatch>,
    mut peptides: CompressedStream,
    mut metadata: CompressedStream,
) -> Result<OutputStats> {
    // bytes per id, kept for readers of the variable-width format
    metadata.buf().push(ACC_BYTES as u8);

    let mut stats = OutputStats::default();
    // index of the peptide's first id in metadata.bin
    let mut id: u64 = 0;

    for batch in rx {
        // the sequence lines are formatted by the senders; only the header needs `id`
        for (lines, accs) in batch.iter() {
            let n = (accs.len() / ACC_BYTES) as u64;
            ensure!(
                n > 0 && accs.len().is_multiple_of(ACC_BYTES),
                "peptide without accessions"
            );
            let fasta = peptides.buf();
            writeln!(fasta, ">pg|{id}:{}", n - 1)?;
            fasta.extend_from_slice(lines);
            metadata.buf().extend_from_slice(accs);
            id += n;
            stats.peptides += 1;
            peptides.rotate_if_full()?;
            metadata.rotate_if_full()?;
        }
    }
    stats.accessions = id;

    peptides.finish()?;
    metadata.finish()?;
    Ok(stats)
}
