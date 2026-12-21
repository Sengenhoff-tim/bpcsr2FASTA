//! Splitting a spill file that is too large to merge in memory: its records go to parts by
//! a salted hash of their sequence, so all copies of a sequence stay in one part, and the
//! parts are merged like any spill file.

use std::{fs, io::BufReader, path::Path};

use anyhow::{Context, Result, anyhow};
use xxhash_rust::xxh64::xxh64;

use super::CorruptSpill;
use crate::{
    config::defaults::SEED,
    dedup::{ShardFile, ShardSet, read_record},
};

/// Part of `parts` for a sequence hash, at split depth `depth`. Each depth re-mixes the
/// hash with its own salt (splitmix64 finalizer): the records of a part of the previous
/// depth share that depth's choice, and the table and passes use the raw hash's bits.
pub(super) fn part_of(hash: u64, depth: u32, parts: usize) -> usize {
    let mut x = hash ^ (u64::from(depth) + 1).wrapping_mul(0x9e37_79b9_7f4a_7c15);
    x = (x ^ (x >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    x = (x ^ (x >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    x ^= x >> 31;
    ((x as u128 * parts as u128) >> 64) as usize
}

/// Splits `file` into `parts` files beside it (`{name}_{part}.zst`) and removes it.
/// Returns the parts written.
pub fn split_file(file: &ShardFile, parts: usize, depth: u32) -> Result<Vec<ShardFile>> {
    let path = &file.path;
    let dir = path.parent().unwrap_or(Path::new("."));
    let stem = path
        .file_stem()
        .and_then(|s| s.to_str())
        .with_context(|| format!("spill file name {}", path.display()))?;
    let mut set = ShardSet::new(dir.to_path_buf(), format!("{stem}_"), parts, false);

    let reader = fs::File::open(path).with_context(|| format!("opening {}", path.display()))?;
    let mut decoder = zstd::stream::read::Decoder::with_buffer(BufReader::new(reader))?;
    let mut scratch = Vec::new();
    let mut records = 0u64;
    loop {
        let corrupt = || CorruptSpill(path.clone());
        let Some(record) = read_record(&mut decoder, &mut scratch).with_context(corrupt)? else {
            break;
        };
        let part = part_of(xxh64(record.seq, SEED), depth, parts);
        set.write(part, record.seq, record.accs)?;
        records += 1;
    }
    if records != file.records {
        return Err(anyhow!(
            "it holds {records} records, its writer wrote {}",
            file.records
        ))
        .with_context(|| CorruptSpill(path.clone()));
    }
    let written = set.finish()?;
    fs::remove_file(path).with_context(|| format!("removing {}", path.display()))?;
    Ok(written)
}
