//! gzip of the output files with `--zip`: every buffer becomes a complete gzip member of
//! its own, so senders compress in parallel and the file is their concatenation.

use std::io::Write;

use anyhow::Result;
use flate2::{Compression, write::GzEncoder};

/// `bytes` as they go into the file: plain, or one complete gzip member at level `zip`.
pub fn encode(bytes: Vec<u8>, zip: Option<u32>) -> Result<Vec<u8>> {
    match zip {
        Some(level) => gzip_member(&bytes, level),
        None => Ok(bytes),
    }
}

fn gzip_member(bytes: &[u8], level: u32) -> Result<Vec<u8>> {
    let mut enc = GzEncoder::new(
        Vec::with_capacity(bytes.len() / 3 + 64),
        Compression::new(level),
    );
    enc.write_all(bytes)?;
    Ok(enc.finish()?)
}
