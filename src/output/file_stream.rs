//! An output file written by its own thread. The bytes arrive in their final form
//! (compressed by the senders with `zip`, see `sink.rs`).

use std::{
    fs::File,
    io::{BufWriter, Write},
    path::{Path, PathBuf},
    thread::JoinHandle,
};

use anyhow::{Context, Result};
use crossbeam_channel::{Receiver, Sender, bounded};

use crate::{
    config::defaults::FILE_QUEUE_DEPTH,
    support::{Failure, join, spawn},
};

/// Takes owned buffers and writes them in order on a file thread, without copying.
pub struct FileStream {
    tx: Sender<Vec<u8>>,
    handle: JoinHandle<Result<()>>,
    failure: Failure,
}

impl FileStream {
    /// Writes to `file`, created at `path` (named in its errors).
    pub fn open(file: File, path: &Path) -> Result<Self> {
        let (tx, rx) = bounded::<Vec<u8>>(FILE_QUEUE_DEPTH);
        let failure = Failure::default();
        let path = path.to_path_buf();
        let handle = spawn("output file", {
            let failure = failure.clone();
            // the error is kept before `rx` closes, so `write` can report it
            move || failure.record(write_loop(&rx, file, path))
        })?;
        Ok(Self {
            tx,
            handle,
            failure,
        })
    }

    /// Queues `bytes` to be written after everything queued before.
    pub fn write(&self, bytes: Vec<u8>) -> Result<()> {
        self.tx
            .send(bytes)
            .map_err(|_| self.failure.closed("output file"))
    }

    /// Waits until everything is written and the file is finished.
    pub fn finish(self) -> Result<()> {
        drop(self.tx);
        join(self.handle)
    }
}

fn write_loop(rx: &Receiver<Vec<u8>>, file: File, path: PathBuf) -> Result<()> {
    let mut writer = BufWriter::new(file);
    let writing = || format!("writing {}", path.display());
    // chunks larger than the BufWriter's buffer are written straight through
    for chunk in rx {
        writer.write_all(&chunk).with_context(writing)?;
    }
    writer.flush().with_context(writing)?;
    Ok(())
}
