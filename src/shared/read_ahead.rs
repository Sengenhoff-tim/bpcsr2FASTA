//! Reads an input in large blocks on a background thread, so that waiting for the disk
//! overlaps with parsing the previous block instead of alternating with it.

use std::{
    io::{self, BufRead, Read},
    thread,
};

use crossbeam_channel::{Receiver, Sender, bounded};

/// Bytes per read from the input.
const BLOCK_SIZE: usize = 4 << 20;
/// Blocks read ahead of the parser.
const DEPTH: usize = 4;

/// A [`BufRead`] over `inner` that is filled by a reader thread. The thread stops at the end
/// of the input, after the first read error (passed on to the parser), or once this
/// reader is dropped.
pub struct ReadAhead {
    rx_full: Receiver<io::Result<Vec<u8>>>,
    tx_empty: Sender<Vec<u8>>,
    block: Vec<u8>,
    pos: usize,
}

impl ReadAhead {
    pub fn new<R: Read + Send + 'static>(inner: R) -> io::Result<Self> {
        let (tx_full, rx_full) = bounded(DEPTH);
        // the parser's block and the ones in flight all come back here
        let (tx_empty, rx_empty) = bounded(DEPTH + 2);
        for _ in 0..DEPTH + 1 {
            tx_empty
                .send(Vec::with_capacity(BLOCK_SIZE))
                .expect("pool has room");
        }
        thread::Builder::new()
            .name("read-ahead".into())
            .spawn(move || read_blocks(inner, rx_empty, tx_full))?;
        Ok(Self {
            rx_full,
            tx_empty,
            block: Vec::new(),
            pos: 0,
        })
    }
}

fn read_blocks<R: Read>(
    mut inner: R,
    rx_empty: Receiver<Vec<u8>>,
    tx_full: Sender<io::Result<Vec<u8>>>,
) {
    // a failed recv or send means the reader was dropped
    while let Ok(mut block) = rx_empty.recv() {
        block.clear();
        match inner
            .by_ref()
            .take(BLOCK_SIZE as u64)
            .read_to_end(&mut block)
        {
            // end of input: dropping `tx_full` tells the parser
            Ok(0) => return,
            Ok(_) => {
                if tx_full.send(Ok(block)).is_err() {
                    return;
                }
            }
            Err(e) => {
                let _ = tx_full.send(Err(e));
                return;
            }
        }
    }
}

impl BufRead for ReadAhead {
    fn fill_buf(&mut self) -> io::Result<&[u8]> {
        if self.pos == self.block.len() {
            match self.rx_full.recv() {
                Ok(Ok(next)) => {
                    let used = std::mem::replace(&mut self.block, next);
                    // the reader thread may be gone already (end of input)
                    let _ = self.tx_empty.try_send(used);
                    self.pos = 0;
                }
                Ok(Err(e)) => return Err(e),
                // the reader thread finished: end of input
                Err(_) => return Ok(&[]),
            }
        }
        Ok(&self.block[self.pos..])
    }

    fn consume(&mut self, amount: usize) {
        self.pos = (self.pos + amount).min(self.block.len());
    }
}

impl Read for ReadAhead {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        let available = self.fill_buf()?;
        let n = available.len().min(buf.len());
        buf[..n].copy_from_slice(&available[..n]);
        self.consume(n);
        Ok(n)
    }
}
