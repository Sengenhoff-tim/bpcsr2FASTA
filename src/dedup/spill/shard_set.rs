//! A set of shard files written together: each collects its records in a buffer of
//! [`SPILL_BUFFER_BYTES`]; a full buffer is compressed by the set's one zstd compressor and
//! appended to the file as a frame of its own (a reader decodes the frames one after
//! another). A streaming encoder per file would keep its compression window and block
//! buffers, ~1 MiB, for every open file: 8 GiB for 8192 files. Frames of 32 KiB compress
//! only ~4% worse here, since the records (packed sequences, accession ids) hold few long
//! repeats.
//!
//! When a file is closed, its record count and decompressed size are appended as a zstd
//! skippable frame (which decoders pass over), so the merge knows the memory a file needs
//! without guessing from its compressed size ([`ShardFile::read`]).

use std::{
    fs::{self, File, OpenOptions, create_dir_all},
    io::{Read, Seek, SeekFrom, Write},
    path::{Path, PathBuf},
};

use anyhow::{Context, Result, ensure};
use zstd::{bulk::Compressor, zstd_safe::compress_bound};

use crate::config::defaults::{SPILL_BUFFER_BYTES, SPILL_ZSTD_LEVEL};

use super::{record_len, write_record};

/// First magic number of the zstd skippable frames (`0x184D2A5?`).
const SKIPPABLE_MAGIC: u32 = 0x184D_2A50;
/// Payload of the trailing frame: decompressed bytes and records, u64 LE each.
const COUNTS_LEN: usize = 16;
/// The trailing frame: magic, payload length (u32 LE each) and payload.
const TRAILER_LEN: usize = 8 + COUNTS_LEN;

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

impl ShardFile {
    /// Reads the counts a [`ShardSet`] appended to the file at `path`.
    pub fn read(path: &Path) -> Result<Self> {
        let mut file = File::open(path).with_context(|| format!("opening {}", path.display()))?;
        let compressed = file.metadata()?.len();
        let mut trailer = [0u8; TRAILER_LEN];
        let complete = compressed >= TRAILER_LEN as u64
            && file
                .seek(SeekFrom::End(-(TRAILER_LEN as i64)))
                .and_then(|_| file.read_exact(&mut trailer))
                .is_ok();
        let word = |at: usize| u32::from_le_bytes(trailer[at..at + 4].try_into().unwrap());
        let long = |at: usize| u64::from_le_bytes(trailer[at..at + 8].try_into().unwrap());
        ensure!(
            complete && word(0) == SKIPPABLE_MAGIC && word(4) as usize == COUNTS_LEN,
            "{} has no record counts at its end: not a finished spill file",
            path.display()
        );
        Ok(Self {
            path: path.to_path_buf(),
            compressed,
            raw: long(8),
            records: long(16),
        })
    }
}

/// A shard: its file (opened on its first frame; with `keep_open` off only while a frame
/// is written), the records not yet written, and the counts so far.
#[derive(Default)]
struct Shard {
    file: Option<File>,
    /// whether the file exists
    created: bool,
    buffer: Vec<u8>,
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
            compressor: Compressor::new(SPILL_ZSTD_LEVEL).expect("zstd level in range"),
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
        self.compressor
            .compress_to_buffer(&shard.buffer, &mut self.frame)
            .context("compressing spilled records")?;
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
                    .with_context(|| format!("creating {}", self.dir.display()))?;
            }
            let file = OpenOptions::new()
                .create(true)
                .append(true)
                .open(&path)
                .with_context(|| format!("opening {}", path.display()))?;
            self.shards[s].file = Some(file);
            self.shards[s].created = true;
        }
        let shard = &mut self.shards[s];
        let file = shard.file.as_mut().expect("just opened");
        file.write_all(bytes)
            .with_context(|| format!("writing {}", path.display()))?;
        if !self.keep_open {
            shard.file = None;
        }
        Ok(())
    }

    /// Writes the remaining records and the counts, and closes the files. Returns the
    /// files written, in shard order.
    pub fn finish(mut self) -> Result<Vec<ShardFile>> {
        let mut files = Vec::new();
        for s in 0..self.shards.len() {
            if !self.shards[s].buffer.is_empty() {
                self.write_frame(s)?;
            }
            if !self.shards[s].created {
                continue;
            }
            let (raw, records) = (self.shards[s].raw, self.shards[s].records);
            let mut trailer = Vec::with_capacity(TRAILER_LEN);
            trailer.extend_from_slice(&SKIPPABLE_MAGIC.to_le_bytes());
            trailer.extend_from_slice(&(COUNTS_LEN as u32).to_le_bytes());
            trailer.extend_from_slice(&raw.to_le_bytes());
            trailer.extend_from_slice(&records.to_le_bytes());
            self.append(s, &trailer)?;
            // closes the file
            self.shards[s].file = None;
            let path = self.path(s);
            let compressed = fs::metadata(&path)?.len();
            files.push(ShardFile {
                path,
                compressed,
                raw,
                records,
            });
        }
        Ok(files)
    }
}
