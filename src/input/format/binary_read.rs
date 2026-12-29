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

/// Values a vector grows by per read. Counts come from the file, so they never size an
/// allocation by themselves: a vector grows with the data actually read, and a count
/// larger than the file fails at its end having allocated about what the file held (plus
/// one step). Any input, plain or gzipped, whatever its size; normal graphs fit in the
/// first step.
const READ_STEP: usize = 1 << 16;

/// Reads `count` values into `out` (cleared first, its capacity kept) with `read`, growing
/// `out` by at most [`READ_STEP`] values at a time.
fn read_into<R, T: Copy + Default>(
    reader: &mut R,
    count: usize,
    out: &mut Vec<T>,
    mut read: impl FnMut(&mut R, &mut [T]) -> io::Result<()>,
) -> Result<()> {
    out.clear();
    while out.len() < count {
        let start = out.len();
        out.resize(start + (count - start).min(READ_STEP), T::default());
        read(reader, &mut out[start..])?;
    }
    Ok(())
}

pub fn read_bytes_into<R: BufRead>(reader: &mut R, count: usize, out: &mut Vec<u8>) -> Result<()> {
    read_into(reader, count, out, |r, buf| r.read_exact(buf))
}

pub fn read_u16s_into<R: BufRead>(reader: &mut R, count: usize, out: &mut Vec<u16>) -> Result<()> {
    read_into(reader, count, out, |r, buf| {
        r.read_u16_into::<BigEndian>(buf)
    })
}

pub fn read_u32s_into<R: BufRead>(reader: &mut R, count: usize, out: &mut Vec<u32>) -> Result<()> {
    read_into(reader, count, out, |r, buf| {
        r.read_u32_into::<BigEndian>(buf)
    })
}

pub fn read_i64s_into<R: BufRead>(reader: &mut R, count: usize, out: &mut Vec<i64>) -> Result<()> {
    read_into(reader, count, out, |r, buf| {
        r.read_i64_into::<BigEndian>(buf)
    })
}

pub fn read_bytes<R: BufRead>(reader: &mut R, count: usize) -> Result<Vec<u8>> {
    let mut out = Vec::new();
    read_bytes_into(reader, count, &mut out)?;
    Ok(out)
}

pub fn read_u16_vec<R: BufRead>(reader: &mut R, count: usize) -> Result<Vec<u16>> {
    let mut out = Vec::new();
    read_u16s_into(reader, count, &mut out)?;
    Ok(out)
}

pub fn read_i64_vec<R: BufRead>(reader: &mut R, count: usize) -> Result<Vec<i64>> {
    let mut out = Vec::new();
    read_i64s_into(reader, count, &mut out)?;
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
