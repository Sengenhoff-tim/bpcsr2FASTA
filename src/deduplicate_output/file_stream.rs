//! An output file written by its own thread. The bytes arrive in their final form
//! (compressed by the senders with `zip`, see `output_sink`).

use std::{
    fs::File,
    io::{BufWriter, Write},
    thread::{self, JoinHandle},
};

use anyhow::{Result, anyhow};
use crossbeam_channel::{Receiver, Sender, bounded};

/// Buffers queued for the file thread.
const QUEUE_DEPTH: usize = 8;

/// Takes owned buffers and writes them in order on a file thread, without copying.
pub struct FileStream {
    tx: Sender<Vec<u8>>,
    handle: JoinHandle<Result<()>>,
}

impl FileStream {
    pub fn open(file: File) -> Result<Self> {
        let (tx, rx) = bounded::<Vec<u8>>(QUEUE_DEPTH);
        let handle = thread::Builder::new()
            .name("output file".into())
            .spawn(move || write_loop(rx, file))?;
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

fn write_loop(rx: Receiver<Vec<u8>>, file: File) -> Result<()> {
    let mut writer = BufWriter::new(file);
    // chunks larger than the BufWriter's buffer are written straight through
    for chunk in rx {
        writer.write_all(&chunk)?;
    }
    writer.flush()?;
    Ok(())
}
