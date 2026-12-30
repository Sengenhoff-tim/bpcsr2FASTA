//! Shard file records, one after another:
//!
//! ```text
//! seq_len: u32 | n_acc: u32 | packed sequence | n_acc accession ids (u32 each)
//! ```
//! All integers little endian.

use std::io::{ErrorKind, Read, Write};

use anyhow::{Context, Result, ensure};

use crate::{model::ACC_BYTES, support::BUG};

/// Bytes of a record header: `seq_len` and `n_acc`.
const HEADER_LEN: usize = 8;

/// Bytes of the record [`write_record`] writes for `seq` and `accs`.
pub fn record_len(seq: &[u8], accs: &[u8]) -> usize {
    HEADER_LEN + seq.len() + accs.len()
}

/// Writes one shard record to `out`. `accs` holds whole stored ids.
pub fn write_record<W: Write>(out: &mut W, seq: &[u8], accs: &[u8]) -> Result<()> {
    ensure!(
        accs.len().is_multiple_of(ACC_BYTES),
        "accession bytes not a multiple of {ACC_BYTES} ({BUG})"
    );
    let seq_len = u32::try_from(seq.len()).context("sequence too long")?;
    let n_acc = u32::try_from(accs.len() / ACC_BYTES).context("too many accessions")?;
    out.write_all(&seq_len.to_le_bytes())?;
    out.write_all(&n_acc.to_le_bytes())?;
    out.write_all(seq)?;
    out.write_all(accs)?;
    Ok(())
}

/// Reads the next record from `reader` into `scratch` (sequence, then accession ids).
/// Returns `None` at the end of the input, an error if it ends inside a record.
pub fn read_record<'a, R: Read>(
    reader: &mut R,
    scratch: &'a mut Vec<u8>,
) -> Result<Option<ShardRecord<'a>>> {
    let mut header = [0u8; HEADER_LEN];
    let mut filled = 0;
    while filled < HEADER_LEN {
        match reader.read(&mut header[filled..]) {
            Ok(0) if filled == 0 => return Ok(None),
            Ok(0) => anyhow::bail!("it ends inside a record header (truncated)"),
            Ok(n) => filled += n,
            Err(e) if e.kind() == ErrorKind::Interrupted => {}
            Err(e) => return Err(e.into()),
        }
    }
    let seq_len = u32::from_le_bytes(header[0..4].try_into().unwrap()) as usize;
    let n_acc = u32::from_le_bytes(header[4..8].try_into().unwrap()) as usize;
    scratch.resize(seq_len + n_acc * ACC_BYTES, 0);
    reader.read_exact(scratch).map_err(|e| match e.kind() {
        ErrorKind::UnexpectedEof => anyhow::anyhow!("it ends inside a record (truncated)"),
        _ => e.into(),
    })?;
    let (seq, accs) = scratch.split_at(seq_len);
    Ok(Some(ShardRecord { seq, accs }))
}

/// The bytes of one shard file, read whole and reused from file to file.
#[derive(Debug, Default)]
pub struct ShardBuffer {
    data: Vec<u8>,
}

/// One shard record: a sequence and its accession id bytes.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct ShardRecord<'a> {
    pub seq: &'a [u8],
    pub accs: &'a [u8],
}

impl ShardBuffer {
    #[cfg(test)]
    pub fn as_bytes(&self) -> &[u8] {
        &self.data
    }

    /// Clears the buffer and fills it from `reader` to EOF, reusing the allocation.
    /// `expected` bytes are reserved up front, so a known size is read without regrowing.
    pub fn read_from<R: Read>(
        &mut self,
        reader: &mut R,
        expected: usize,
    ) -> std::io::Result<usize> {
        self.data.clear();
        self.data.reserve_exact(expected);
        reader.read_to_end(&mut self.data)
    }

    /// The record starting at byte `offset`, as [`Self::iter_offsets`] gave it.
    pub fn record_at(&self, offset: usize) -> ShardRecord<'_> {
        let rest = &self.data[offset..];
        let seq_len = u32::from_le_bytes(rest[0..4].try_into().unwrap()) as usize;
        let n_acc = u32::from_le_bytes(rest[4..8].try_into().unwrap()) as usize;
        let seq_end = HEADER_LEN + seq_len;
        ShardRecord {
            seq: &rest[HEADER_LEN..seq_end],
            accs: &rest[seq_end..seq_end + n_acc * ACC_BYTES],
        }
    }

    /// Appends one record. `accs` holds whole stored ids.
    #[cfg(test)]
    pub fn push(&mut self, seq: &[u8], accs: &[u8]) -> Result<()> {
        // on error nothing is written: the checks run before the first byte
        write_record(&mut self.data, seq, accs)
    }

    /// Iterates the records; a truncated trailing record ends the iteration with an error.
    #[cfg(test)]
    pub fn iter(&self) -> impl Iterator<Item = Result<ShardRecord<'_>>> {
        self.iter_offsets().map(|r| r.map(|(_, record)| record))
    }

    /// Iterates the records with their offsets; a truncated trailing record ends the
    /// iteration with an error.
    pub fn iter_offsets(&self) -> impl Iterator<Item = Result<(usize, ShardRecord<'_>)>> {
        let data = &self.data[..];
        let mut offset = 0usize;
        std::iter::from_fn(move || {
            if offset == data.len() {
                return None;
            }
            let rest = &data[offset..];
            if rest.len() < HEADER_LEN {
                offset = data.len();
                return Some(Err(anyhow::anyhow!(
                    "it ends inside a record header (truncated)"
                )));
            }
            let seq_len = u32::from_le_bytes(rest[0..4].try_into().unwrap()) as usize;
            let n_acc = u32::from_le_bytes(rest[4..8].try_into().unwrap()) as usize;
            let total = HEADER_LEN + seq_len + n_acc * ACC_BYTES;
            if rest.len() < total {
                offset = data.len();
                return Some(Err(anyhow::anyhow!("it ends inside a record (truncated)")));
            }
            let at = offset;
            offset += total;
            Some(Ok((
                at,
                ShardRecord {
                    seq: &rest[HEADER_LEN..HEADER_LEN + seq_len],
                    accs: &rest[HEADER_LEN + seq_len..total],
                },
            )))
        })
    }
}
