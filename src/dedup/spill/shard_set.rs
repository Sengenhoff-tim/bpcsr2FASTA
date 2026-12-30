//! A set of shard files written together: each collects its records in a buffer of
//! [`SPILL_BUFFER_BYTES`]; a full buffer is compressed by the set's one zstd compressor and
//! appended to the file as a frame of its own (a reader decodes the frames one after
//! another). A streaming encoder per file would keep its compression window and block
//! buffers, ~1 MiB, for every open file: 8 GiB for 8192 files. Frames of 32 KiB compress
//! only ~4% worse here, since the records (packed sequences, accession ids) hold few long
//! repeats.
//!
//! Every frame carries zstd's content checksum, which the decoder checks. The counts of a
//! file (records, compressed and decompressed bytes) stay in memory: [`ShardSet::finish`]
//! returns them, and the merge checks the decoded files against them.

use std::{
    fs::{File, OpenOptions, create_dir_all},
    io::Write,
    path::PathBuf,
};

use anyhow::{Context, Result};
use zstd::{
    bulk::Compressor,
    zstd_safe::{CParameter, compress_bound},
};

use crate::config::defaults::{SPILL_BUFFER_BYTES, SPILL_ZSTD_LEVEL};

use super::{record_len, write_record};

/// A closed shard file and what it holds.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ShardFile {
    pub path: PathBuf,
    /// size on disk
    pub compressed: u64,
    /// decompressed size: the records' bytes
    pub raw: u64,
    pub records: u64,
}

/// A shard: its file (opened on its first frame; with `keep_open` off only while a frame
/// is written), the records not yet written, and the counts so far.
#[derive(Default)]
struct Shard {
    file: Option<File>,
    /// whether the file exists
    created: bool,
    buffer: Vec<u8>,
    compressed: u64,
    raw: u64,
    records: u64,
}

/// Shard files `{dir}/{stem}{index:x}.zst`. Nothing is created until a frame is written.
pub struct ShardSet {
    dir: PathBuf,
    stem: String,
    /// keep every file open between frames; else one file is open at a time (for sets
    /// whose file count is not bounded by the file handles)
    keep_open: bool,
    shards: Vec<Shard>,
    compressor: Compressor<'static>,
    /// compressed frame, reused
    frame: Vec<u8>,
}

impl ShardSet {
    pub fn new(dir: PathBuf, stem: String, n_shards: usize, keep_open: bool) -> Self {
        Self {
            dir,
            stem,
            keep_open,
            shards: (0..n_shards.max(1)).map(|_| Shard::default()).collect(),
            compressor: spill_compressor(),
            frame: Vec::new(),
        }
    }

    pub fn len(&self) -> usize {
        self.shards.len()
    }

    fn path(&self, s: usize) -> PathBuf {
        self.dir.join(format!("{}{s:x}.zst", self.stem))
    }

    /// Appends a record (packed sequence, accession id bytes) to shard `s`.
    pub fn write(&mut self, s: usize, seq: &[u8], accs: &[u8]) -> Result<()> {
        let len = record_len(seq, accs);
        let buffer = &self.shards[s].buffer;
        // write out first rather than grow the buffer past its size
        if !buffer.is_empty() && buffer.len() + len > SPILL_BUFFER_BYTES {
            self.write_frame(s)?;
        }
        let shard = &mut self.shards[s];
        if shard.buffer.capacity() == 0 {
            shard.buffer.reserve_exact(SPILL_BUFFER_BYTES.max(len));
        }
        write_record(&mut shard.buffer, seq, accs)?;
        shard.raw += len as u64;
        shard.records += 1;
        Ok(())
    }

    /// Compresses the buffer of shard `s` into a frame and appends it to the shard's file.
    fn write_frame(&mut self, s: usize) -> Result<()> {
        let shard = &mut self.shards[s];
        self.frame.clear();
        self.frame.reserve(compress_bound(shard.buffer.len()));
        if let Err(e) = self
            .compressor
            .compress_to_buffer(&shard.buffer, &mut self.frame)
        {
            let path = self.path(s);
            return Err(e)
                .with_context(|| format!("compressing records for spill file {}", path.display()));
        }
        shard.buffer.clear();
        let frame = std::mem::take(&mut self.frame);
        let written = self.append(s, &frame);
        self.frame = frame;
        written
    }

    /// Appends `bytes` to the file of shard `s`, creating it on first use.
    fn append(&mut self, s: usize, bytes: &[u8]) -> Result<()> {
        let path = self.path(s);
        if self.shards[s].file.is_none() {
            if !self.shards[s].created {
                create_dir_all(&self.dir)
                    .with_context(|| format!("creating spill directory {}", self.dir.display()))?;
            }
            let file = OpenOptions::new()
                .create(true)
                .append(true)
                .open(&path)
                .with_context(|| format!("opening spill file {}", path.display()))?;
            self.shards[s].file = Some(file);
            self.shards[s].created = true;
        }
        let shard = &mut self.shards[s];
        let file = shard.file.as_mut().expect("just opened");
        file.write_all(bytes)
            .with_context(|| format!("writing spill file {}", path.display()))?;
        shard.compressed += bytes.len() as u64;
        if !self.keep_open {
            shard.file = None;
        }
        Ok(())
    }

    /// Writes the remaining records and closes the files. Returns the files written, with
    /// their counts, in shard order.
    pub fn finish(mut self) -> Result<Vec<ShardFile>> {
        let mut files = Vec::new();
        for s in 0..self.shards.len() {
            if !self.shards[s].buffer.is_empty() {
                self.write_frame(s)?;
            }
            if !self.shards[s].created {
                continue;
            }
            let path = self.path(s);
            let shard = &mut self.shards[s];
            // closes the file
            shard.file = None;
            files.push(ShardFile {
                path,
                compressed: shard.compressed,
                raw: shard.raw,
                records: shard.records,
            });
        }
        Ok(files)
    }
}

/// The spill compressor: [`SPILL_ZSTD_LEVEL`], with a content checksum in every frame.
fn spill_compressor() -> Compressor<'static> {
    let mut compressor = Compressor::new(SPILL_ZSTD_LEVEL).expect("zstd level in range");
    compressor
        .set_parameter(CParameter::ChecksumFlag(true))
        .expect("zstd checksum flag");
    compressor
}
