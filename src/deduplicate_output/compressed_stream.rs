//! An output file written by its own thread (gzip compressed with `zip`).

use std::{fs::File, thread::JoinHandle};

use anyhow::{Result, anyhow};
use crossbeam_channel::{Sender, bounded};

use super::threading::spawn_compressor;

/// Buffers queued for the file thread.
const QUEUE_DEPTH: usize = 8;

/// Takes owned buffers and writes them in order on a file thread, without copying.
pub struct CompressedStream {
    tx: Sender<Vec<u8>>,
    handle: JoinHandle<Result<()>>,
}

impl CompressedStream {
    pub fn open(file: File, zip: bool) -> Result<Self> {
        let (tx, rx) = bounded::<Vec<u8>>(QUEUE_DEPTH);
        let handle = spawn_compressor(rx, file, zip);
        Ok(Self { tx, handle })
    }

    /// Queues `bytes` to be written after everything queued before.
    pub fn write(&self, bytes: Vec<u8>) -> Result<()> {
        self.tx
            .send(bytes)
            .map_err(|_| anyhow!("file writer stopped"))
    }

    /// Waits until everything is written and the file is finished.
    pub fn finish(self) -> Result<()> {
        drop(self.tx);
        self.handle
            .join()
            .map_err(|_| anyhow!("file writer panicked"))?
    }
}
