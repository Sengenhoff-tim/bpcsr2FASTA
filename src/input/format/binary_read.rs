//! Big-endian primitives of the .bpcsr format.

use std::io::{self, BufRead, Read};

use anyhow::{Error, Result, anyhow, ensure};
use byteorder::{BigEndian, ReadBytesExt};

/// What a read past the end of the input reports.
const EOF: &str = "unexpected end of file (truncated input?)";

/// Replaces io's message for a read past the end of the input ("failed to fill whole
/// buffer") by [`EOF`], keeping the context around it.
pub fn note_truncation(e: Error) -> Error {
    let eof = e
        .root_cause()
        .downcast_ref::<io::Error>()
        .is_some_and(|io| io.kind() == io::ErrorKind::UnexpectedEof);
    if !eof {
        return e;
    }
    // the chain without its root, outermost first
    let contexts: Vec<String> = e.chain().map(ToString::to_string).collect();
    let contexts = &contexts[..contexts.len() - 1];
    contexts
        .iter()
        .rev()
        .fold(anyhow!(EOF), |inner, outer| inner.context(outer.clone()))
}

pub fn read_bytes<R: BufRead>(reader: &mut R, count: usize) -> Result<Vec<u8>> {
    let mut buf = vec![0u8; count];
    reader.read_exact(&mut buf)?;
    Ok(buf)
}

pub fn read_u32_vec<R: BufRead>(reader: &mut R, count: usize) -> Result<Vec<u32>> {
    let mut out = vec![0u32; count];
    reader.read_u32_into::<BigEndian>(&mut out)?;
    Ok(out)
}

pub fn read_i64_vec<R: BufRead>(reader: &mut R, count: usize) -> Result<Vec<i64>> {
    let mut out = vec![0i64; count];
    reader.read_i64_into::<BigEndian>(&mut out)?;
    Ok(out)
}

pub fn skip_bytes<R: BufRead>(reader: &mut R, count: usize) -> Result<()> {
    let skipped = io::copy(&mut reader.by_ref().take(count as u64), &mut io::sink())?;
    ensure!(skipped == count as u64, EOF);
    Ok(())
}

/// Reads a NUL-terminated string into `buf` (without the NUL).
pub fn read_cstring_into<R: BufRead>(reader: &mut R, buf: &mut Vec<u8>) -> Result<()> {
    buf.clear();
    reader.read_until(0u8, buf)?;
    ensure!(buf.pop() == Some(0), EOF);
    Ok(())
}
