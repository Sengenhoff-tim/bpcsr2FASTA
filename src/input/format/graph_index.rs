//! `graphs.idx`: where each graph of the input `.bpcsr` starts, so the construction of
//! output peptides can be recovered later (see the `recover_metadata` binary) by reading
//! just their graphs.
//!
//! ```text
//! file   = MAGIC | path_len: u32 | source path (utf-8) | source_len: u64 | n: u64 | entry * n
//! entry  = acc_id: u32 | offset: u64
//! ```
//! All integers little endian. `offset` is the byte position of the graph's first byte (its
//! accession count) in the source. Entries are in input order; an accession id appears once
//! per graph whose first accession it is (usually exactly once). `source_len` guards
//! against a changed source.

use std::{
    fs::File,
    io::{BufRead, BufReader, BufWriter, Read, Write},
    path::{Path, PathBuf},
};

use anyhow::{Context, Result, ensure};
use byteorder::{LittleEndian, ReadBytesExt, WriteBytesExt};

use super::binary_read::{note_truncation, read_bytes};

/// Name of the graph index in the output directory.
pub const GRAPH_INDEX_FILE: &str = "graphs.idx";
/// File signature; the last byte is the format version.
const MAGIC: [u8; 6] = *b"PGIDX\x01";

/// Start of one graph in the source `.bpcsr`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct GraphLocation {
    pub acc_id: u32,
    pub offset: u64,
}

#[derive(Debug, PartialEq, Eq)]
pub struct GraphIndex {
    /// the `.bpcsr` the offsets refer to
    pub source: PathBuf,
    /// its size in bytes when indexed
    pub source_len: u64,
    pub graphs: Vec<GraphLocation>,
}

impl GraphIndex {
    /// Index of `source` (made absolute, so the index stays valid from any directory).
    pub fn new(source: &Path, graphs: Vec<GraphLocation>) -> Result<Self> {
        let source = std::path::absolute(source)
            .with_context(|| format!("resolving {}", source.display()))?;
        let source_len = std::fs::metadata(&source)
            .with_context(|| format!("reading size of {}", source.display()))?
            .len();
        Ok(Self {
            source,
            source_len,
            graphs,
        })
    }

    pub fn write(&self, path: &Path) -> Result<()> {
        self.write_to(path)
            .with_context(|| format!("writing {}", path.display()))
    }

    fn write_to(&self, path: &Path) -> Result<()> {
        let file = File::create(path)?;
        let mut w = BufWriter::new(file);
        w.write_all(&MAGIC)?;
        let source = self
            .source
            .to_str()
            .with_context(|| {
                format!(
                    "the input path {} is not valid UTF-8",
                    self.source.display()
                )
            })?
            .as_bytes();
        w.write_u32::<LittleEndian>(source.len().try_into()?)?;
        w.write_all(source)?;
        w.write_u64::<LittleEndian>(self.source_len)?;
        w.write_u64::<LittleEndian>(self.graphs.len() as u64)?;
        for g in &self.graphs {
            w.write_u32::<LittleEndian>(g.acc_id)?;
            w.write_u64::<LittleEndian>(g.offset)?;
        }
        w.flush()?;
        Ok(())
    }

    pub fn read(path: &Path) -> Result<Self> {
        let file = File::open(path).with_context(|| format!("opening {}", path.display()))?;
        let mut r = BufReader::new(file);
        let mut magic = [0u8; MAGIC.len()];
        r.read_exact(&mut magic)
            .with_context(|| format!("reading {}", path.display()))?;
        ensure!(
            magic == MAGIC,
            "{} is not a graph index of version {}",
            path.display(),
            MAGIC[MAGIC.len() - 1]
        );
        let len = r.read_u32::<LittleEndian>()? as usize;
        // grows with the bytes read, not with the length field
        let source = read_bytes(&mut r, len)?;
        let source = PathBuf::from(String::from_utf8(source).context("source path is not utf-8")?);
        let source_len = r.read_u64::<LittleEndian>()?;
        let n = usize::try_from(r.read_u64::<LittleEndian>()?)?;
        // grows with the entries read, not with the count field
        let mut graphs = Vec::new();
        for i in 1..=n {
            let entry = (|| -> Result<GraphLocation> {
                Ok(GraphLocation {
                    acc_id: r.read_u32::<LittleEndian>()?,
                    offset: r.read_u64::<LittleEndian>()?,
                })
            })()
            .map_err(note_truncation)
            .with_context(|| format!("{}: entry {i} of {n}", path.display()))?;
            graphs.push(entry);
        }
        ensure!(
            r.fill_buf()?.is_empty(),
            "{}: trailing bytes after {n} entries",
            path.display()
        );
        Ok(Self {
            source,
            source_len,
            graphs,
        })
    }
}
