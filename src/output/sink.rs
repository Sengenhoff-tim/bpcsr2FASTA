//! The output files `peptides.fasta` and `metadata.bin` (see `format/files.rs`).
//!
//! The senders (writers, shard dedup workers) format their batches into the final file
//! bytes themselves, so that work runs in parallel. Each batch first reserves its range
//! of ids (positions in `metadata.bin`) from a shared counter. The output thread only
//! puts the batches back in id order and forwards their bytes, so both files keep the
//! peptides in id order.
//!
//! With `zip`, every sender also compresses its batch, as a gzip member of its own per
//! file. Concatenated gzip members are one valid gzip file (`gunzip`, `zcat` and
//! `MultiGzDecoder` read all of them), so compression runs on all senders in parallel.

use std::{
    collections::BTreeMap,
    fs::{File, create_dir_all},
    path::Path,
    sync::{
        Arc,
        atomic::{AtomicU64, Ordering},
    },
    thread::JoinHandle,
};

use anyhow::{Context, Result, anyhow, ensure};
use crossbeam_channel::{Receiver, Sender, bounded};

use crate::{
    config::defaults::OUTPUT_QUEUE_DEPTH,
    model::ACC_BYTES,
    support::{join, spawn},
};

use super::{
    FileStream, METADATA_FILE, OutputBatch, PEPTIDES_FILE, encode, output_path, push_fasta,
};

#[derive(Debug, Default, Clone, Copy, PartialEq, Eq)]
pub struct OutputStats {
    pub peptides: u64,
    pub accessions: u64,
}

/// A batch in its final form: `fasta` holds the records of the ids
/// `first_id..first_id + ids`, and `metadata` their accession ids; both gzip members
/// with `zip`.
pub struct FormattedBatch {
    first_id: u64,
    ids: u64,
    peptides: u64,
    fasta: Vec<u8>,
    metadata: Vec<u8>,
}

/// Formats batches and hands them to the output thread. Cheap to clone.
#[derive(Clone)]
pub struct OutputSender {
    tx: Sender<FormattedBatch>,
    next_id: Arc<AtomicU64>,
    /// gzip level, if zipped
    zip: Option<u32>,
}

impl OutputSender {
    /// Formats `batch` and sends it to the output thread.
    pub fn send(&self, batch: OutputBatch) -> Result<()> {
        let formatted = self.format(batch)?;
        self.send_formatted(formatted)
    }

    /// Reserves the ids of `batch` and formats it. Must be followed by
    /// [`Self::send_formatted`]: the output thread waits for every reserved range.
    pub fn format(&self, batch: OutputBatch) -> Result<FormattedBatch> {
        // an empty batch would reserve no ids and share its position with the next one
        ensure!(!batch.is_empty(), "empty output batch");
        ensure!(
            batch.accs().len().is_multiple_of(ACC_BYTES),
            "accession bytes not a multiple of {ACC_BYTES}"
        );
        let ids = (batch.accs().len() / ACC_BYTES) as u64;
        let first_id = self.next_id.fetch_add(ids, Ordering::Relaxed);

        // packed residues grow by 8/5, plus line breaks and the header
        let mut fasta = Vec::with_capacity(batch.byte_len() * 2 + batch.len() * 16);
        push_fasta(&mut fasta, &batch, first_id)?;
        let peptides = batch.len() as u64;
        let metadata = batch.into_accs();
        Ok(FormattedBatch {
            first_id,
            ids,
            peptides,
            fasta: encode(fasta, self.zip)?,
            metadata: encode(metadata, self.zip)?,
        })
    }

    /// Sends a batch from [`Self::format`]; blocks while the output queue is full.
    pub fn send_formatted(&self, batch: FormattedBatch) -> Result<()> {
        self.tx
            .send(batch)
            .map_err(|_| anyhow!("output thread stopped early"))
    }
}

/// Owns the output files and the output thread.
pub struct OutputSink {
    sender: OutputSender,
    handle: JoinHandle<Result<OutputStats>>,
}

impl OutputSink {
    /// `zip`: the gzip level, if the output is zipped.
    pub fn spawn(outdir: &Path, zip: Option<u32>) -> Result<Self> {
        create_dir_all(outdir)?;
        let create = |name| {
            let path = output_path(outdir, name, zip.is_some());
            File::create(&path).with_context(|| format!("creating {}", path.display()))
        };
        // batches arrive compressed already; the file threads only write
        let peptides = FileStream::open(create(PEPTIDES_FILE)?)?;
        let metadata = FileStream::open(create(METADATA_FILE)?)?;

        let (tx, rx) = bounded::<FormattedBatch>(OUTPUT_QUEUE_DEPTH);
        let handle = spawn("output", move || sink_loop(rx, peptides, metadata, zip))?;
        Ok(Self {
            sender: OutputSender {
                tx,
                next_id: Arc::default(),
                zip,
            },
            handle,
        })
    }

    pub fn sender(&self) -> OutputSender {
        self.sender.clone()
    }

    /// Waits until every sender is dropped and all batches are written.
    pub fn finish(self) -> Result<OutputStats> {
        drop(self.sender);
        join(self.handle)
    }
}

fn sink_loop(
    rx: Receiver<FormattedBatch>,
    peptides: FileStream,
    metadata: FileStream,
    zip: Option<u32>,
) -> Result<OutputStats> {
    let encode = |bytes: Vec<u8>| encode(bytes, zip);
    // bytes per id, kept for readers of the variable-width format
    metadata.write(encode(vec![ACC_BYTES as u8])?)?;

    let mut peptide_count = 0u64;
    // batches that arrived before one with lower ids (a sender between reserving and
    // sending). The queue keeps being drained meanwhile, so the late batch can always
    // arrive; few batches wait here.
    let mut early: BTreeMap<u64, FormattedBatch> = BTreeMap::new();
    let mut next_id = 0u64;
    for batch in rx {
        early.insert(batch.first_id, batch);
        while let Some(batch) = early.remove(&next_id) {
            next_id += batch.ids;
            peptide_count += batch.peptides;
            peptides.write(batch.fasta)?;
            metadata.write(batch.metadata)?;
        }
    }
    ensure!(
        early.is_empty(),
        "metadata.bin incomplete: ids from {next_id} were reserved but never sent"
    );

    if peptide_count == 0 {
        // an empty file is no valid gzip file, an empty member is
        peptides.write(encode(Vec::new())?)?;
    }
    peptides.finish()?;
    metadata.finish()?;
    Ok(OutputStats {
        peptides: peptide_count,
        accessions: next_id,
    })
}
