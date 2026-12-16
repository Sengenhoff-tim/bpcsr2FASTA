//! Deduplicating one shard file. Every copy of a sequence within a pass is in the same
//! shard, so merging the accession lists per sequence (without repeats) gives the final
//! result.

use std::{collections::HashMap, fs, mem, path::Path};

use anyhow::{Context, Result};

use crate::{
    config::defaults::OUTPUT_BATCH_BYTES, dedup::ShardBuffer, model::dedup_accs,
    output::OutputBatch,
};

/// Reads the shard file at `path` into `buffer` and emits its sequences, each once with
/// all of its accessions, in batches.
pub fn group_shard(
    path: &Path,
    buffer: &mut ShardBuffer,
    mut emit: impl FnMut(OutputBatch) -> Result<()>,
) -> Result<()> {
    let file = fs::File::open(path).with_context(|| format!("opening {}", path.display()))?;
    let mut decoder = zstd::stream::read::Decoder::new(file)?;
    buffer
        .read_from(&mut decoder)
        .with_context(|| format!("reading {}", path.display()))?;

    let mut groups: HashMap<&[u8], Vec<u8>> = HashMap::new();
    for record in buffer.iter() {
        let record = record.with_context(|| format!("parsing {}", path.display()))?;
        groups
            .entry(record.seq)
            .or_default()
            .extend_from_slice(record.accs);
    }

    let mut out = OutputBatch::default();
    for (seq, mut accs) in groups {
        // an evicted entry and a later copy of the sequence can share accessions
        dedup_accs(&mut accs);
        out.push(seq, &accs);
        if out.byte_len() >= OUTPUT_BATCH_BYTES {
            emit(mem::take(&mut out))?;
        }
    }
    if !out.is_empty() {
        emit(out)?;
    }
    Ok(())
}
