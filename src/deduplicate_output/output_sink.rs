//! The output files `peptides.fasta` and `metadata.bin` (see `output_files`).
//!
//! The senders (writers, shard dedup workers) format their batches into the final file
//! bytes themselves, so that work runs in parallel. Each batch first reserves its range
//! of ids (positions in `metadata.bin`) from a shared counter. The output thread only
//! puts the batches back in id order and forwards their bytes, so both files keep the
//! peptides in id order.

use std::{
    collections::BTreeMap,
    fs::{File, create_dir_all},
    path::Path,
    sync::{
        Arc,
        atomic::{AtomicU64, Ordering},
    },
    thread::{self, JoinHandle},
};

use anyhow::{Context, Result, anyhow, ensure};
use crossbeam_channel::{Receiver, Sender, bounded};

use super::{METADATA_FILE, PEPTIDES_FILE, compressed_stream::CompressedStream, output_path};
use crate::{
    process_graphs::utilities::unpack_into,
    shared::{ACC_BYTES, OutputBatch},
};

/// Formatted batches queued for the output thread.
const QUEUE_DEPTH: usize = 64;
/// Residues per line of `peptides.fasta`.
pub const FASTA_LINE_LEN: usize = 60;

#[derive(Debug, Default, Clone, Copy, PartialEq, Eq)]
pub struct OutputStats {
    pub peptides: u64,
    pub accessions: u64,
}

/// A batch in its final form: `fasta` holds the records of the ids `first_id..`, and
/// `metadata` their accession ids.
pub struct FormattedBatch {
    first_id: u64,
    peptides: u64,
    fasta: Vec<u8>,
    metadata: Vec<u8>,
}

/// Formats batches and hands them to the output thread. Cheap to clone.
#[derive(Clone)]
pub struct OutputSender {
    tx: Sender<FormattedBatch>,
    next_id: Arc<AtomicU64>,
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
        let mut residues = Vec::new();
        let mut id = first_id;
        for (packed, accs) in batch.iter() {
            let n = (accs.len() / ACC_BYTES) as u64;
            ensure!(n > 0, "peptide without accessions");
            // `>pg|{id}:{n - 1}`; `write!` would cost ~3x as much
            fasta.extend_from_slice(b">pg|");
            push_decimal(&mut fasta, id);
            fasta.push(b':');
            push_decimal(&mut fasta, n - 1);
            fasta.push(b'\n');
            unpack_into(&mut residues, packed.iter().copied());
            for line in residues.chunks(FASTA_LINE_LEN) {
                fasta.extend_from_slice(line);
                fasta.push(b'\n');
            }
            id += n;
        }
        Ok(FormattedBatch {
            first_id,
            peptides: batch.len() as u64,
            fasta,
            metadata: batch.into_accs(),
        })
    }

    /// Sends a batch from [`Self::format`]; blocks while the output queue is full.
    pub fn send_formatted(&self, batch: FormattedBatch) -> Result<()> {
        self.tx.send(batch).map_err(|_| anyhow!("output closed"))
    }
}

/// Owns the output files and the output thread.
pub struct OutputSink {
    sender: OutputSender,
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

        let (tx, rx) = bounded::<FormattedBatch>(QUEUE_DEPTH);
        let handle = thread::Builder::new()
            .name("output".into())
            .spawn(move || sink_loop(rx, peptides, metadata))?;
        Ok(Self {
            sender: OutputSender {
                tx,
                next_id: Arc::default(),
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
        self.handle
            .join()
            .map_err(|_| anyhow!("output thread panicked"))?
    }
}

fn sink_loop(
    rx: Receiver<FormattedBatch>,
    peptides: CompressedStream,
    metadata: CompressedStream,
) -> Result<OutputStats> {
    // bytes per id, kept for readers of the variable-width format
    metadata.write(vec![ACC_BYTES as u8])?;

    let mut peptide_count = 0u64;
    // batches that arrived before one with lower ids (a sender between reserving and
    // sending). The queue keeps being drained meanwhile, so the late batch can always
    // arrive; few batches wait here.
    let mut early: BTreeMap<u64, FormattedBatch> = BTreeMap::new();
    let mut next_id = 0u64;
    for batch in rx {
        early.insert(batch.first_id, batch);
        while let Some(batch) = early.remove(&next_id) {
            next_id += (batch.metadata.len() / ACC_BYTES) as u64;
            peptide_count += batch.peptides;
            peptides.write(batch.fasta)?;
            metadata.write(batch.metadata)?;
        }
    }
    ensure!(
        early.is_empty(),
        "metadata.bin incomplete: ids from {next_id} were reserved but never sent"
    );

    peptides.finish()?;
    metadata.finish()?;
    Ok(OutputStats {
        peptides: peptide_count,
        accessions: next_id,
    })
}

/// Two decimal digits per value 0..100.
const DIGIT_PAIRS: &[u8; 200] = b"\
    0001020304050607080910111213141516171819\
    2021222324252627282930313233343536373839\
    4041424344454647484950515253545556575859\
    6061626364656667686970717273747576777879\
    8081828384858687888990919293949596979899";

/// Appends `n` in decimal, two digits per step (~3x faster than `write!`).
pub(crate) fn push_decimal(buf: &mut Vec<u8>, mut n: u64) {
    let mut tmp = [0u8; 20];
    let mut i = tmp.len();
    while n >= 100 {
        let d = (n % 100) as usize * 2;
        n /= 100;
        i -= 2;
        tmp[i..i + 2].copy_from_slice(&DIGIT_PAIRS[d..d + 2]);
    }
    if n >= 10 {
        let d = n as usize * 2;
        i -= 2;
        tmp[i..i + 2].copy_from_slice(&DIGIT_PAIRS[d..d + 2]);
    } else {
        i -= 1;
        tmp[i] = b'0' + n as u8;
    }
    buf.extend_from_slice(&tmp[i..]);
}
