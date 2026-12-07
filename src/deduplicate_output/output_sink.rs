//! The thread writing `peptides.fasta` and `metadata.bin` (see `output_files`).

use std::{
    fs::{File, create_dir_all},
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
            // `>pg|{id}:{n - 1}`; `write!` would take most of this thread's time
            let fasta = peptides.buf();
            fasta.extend_from_slice(b">pg|");
            push_decimal(fasta, id);
            fasta.push(b':');
            push_decimal(fasta, n - 1);
            fasta.push(b'\n');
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
