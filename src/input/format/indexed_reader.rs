//! Reads single graphs of a `.bpcsr` at their `graphs.idx` offsets: by seeking in a plain
//! file, forward only (skipping) in a gzipped one, whose offsets count decompressed bytes.

use std::{
    fs::File,
    io::{BufReader, Read, Seek, SeekFrom},
    path::Path,
};

use anyhow::{Context, Result, ensure};

use super::{
    CountingReader,
    binary_read::{note_truncation, skip_bytes},
};
use super::{FullGraph, read_full_graph};
use crate::input::{is_gzip, open_bpcsr};

pub enum GraphReader {
    Plain(File),
    /// decompressed stream and its position
    Gzip(CountingReader<BufReader<Box<dyn Read + Send>>>),
}

impl GraphReader {
    pub fn open(path: &Path) -> Result<Self> {
        Ok(if is_gzip(path)? {
            Self::Gzip(CountingReader::new(BufReader::new(open_bpcsr(path)?)))
        } else {
            Self::Plain(File::open(path).with_context(|| format!("opening {}", path.display()))?)
        })
    }

    /// The graph starting at byte `offset`. With gzip input, offsets must come in
    /// ascending order.
    pub fn graph_at(&mut self, offset: u64) -> Result<FullGraph> {
        self.read_at(offset).map_err(note_truncation)
    }

    fn read_at(&mut self, offset: u64) -> Result<FullGraph> {
        match self {
            Self::Plain(file) => {
                file.seek(SeekFrom::Start(offset))?;
                read_full_graph(&mut BufReader::new(file))
            }
            Self::Gzip(stream) => {
                let pos = stream.position();
                ensure!(
                    offset >= pos,
                    "gzipped input can only be read forward: byte {offset} is before {pos}"
                );
                skip_bytes(stream, (offset - pos) as usize)?;
                read_full_graph(stream)
            }
        }
    }
}
