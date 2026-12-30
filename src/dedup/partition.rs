//! One partition of the hash space: its dedup table and spill files. No threads: the writer
//! thread of a pass (`traversal/writer.rs`) drives it.
//!
//! Records are deduplicated in memory; entries evicted from the table go to the
//! [`Spiller`]. At the end of a pass, entries of buckets that never evicted are
//! complete and go to the output; entries of evicting buckets are spilled as well, so the
//! final shard dedup can merge them with their evicted copies.

use std::{mem, path::Path};

use anyhow::Result;

use super::{DedupTable, ShardFile, Spiller, TableConfig, TableStats};
use crate::{config::defaults::OUTPUT_BATCH_BYTES, output::OutputBatch};

#[derive(Debug, Default, Clone)]
pub struct PartitionReport {
    /// shard files written in this pass
    pub spilled: Vec<ShardFile>,
    /// peptides emitted to the output
    pub direct: u64,
    pub stats: TableStats,
}

/// State of one partition, kept between passes.
pub struct Partition {
    table: DedupTable,
    spiller: Spiller,
    /// table stats at the end of the previous pass
    stats_before: TableStats,
}

impl Partition {
    pub fn new(idx: usize, table: TableConfig, tmp_dir: &Path, n_shards: usize) -> Self {
        Self {
            spiller: Spiller::new(tmp_dir, idx, n_shards),
            table: DedupTable::new(table),
            stats_before: TableStats::default(),
        }
    }

    /// Bytes of the table's entries stored outside their slots (long sequences, many
    /// accessions), within its heap budget.
    pub fn heap_bytes(&self) -> usize {
        self.table.heap_bytes()
    }

    /// Inserts one record (packed sequence with its hash, accession id).
    pub fn insert(&mut self, hash: u64, seq: &[u8], acc: u32) -> Result<()> {
        let spiller = &mut self.spiller;
        self.table.insert(hash, seq, acc, &mut |bucket, entry| {
            spiller.write(bucket, &entry)
        })
    }

    /// Drains the table at the end of a pass: complete entries in batches to `emit`, the
    /// rest to the spill files.
    pub fn finish_pass(
        &mut self,
        mut emit: impl FnMut(OutputBatch) -> Result<()>,
    ) -> Result<PartitionReport> {
        let spiller = &mut self.spiller;
        let mut out = OutputBatch::default();
        let mut direct = 0u64;
        self.table.drain(|bucket, entry, evicted| {
            if evicted {
                return spiller.write(bucket, &entry);
            }
            out.push(&entry.seq, &entry.accs);
            direct += 1;
            if out.byte_len() >= OUTPUT_BATCH_BYTES {
                emit(mem::take(&mut out))?;
            }
            Ok(())
        })?;
        if !out.is_empty() {
            emit(out)?;
        }
        let spilled = self.spiller.finish_pass()?;
        Ok(PartitionReport {
            spilled,
            direct,
            stats: self.pass_stats(),
        })
    }

    /// Table stats since the previous pass.
    fn pass_stats(&mut self) -> TableStats {
        let total = self.table.stats();
        let before = mem::replace(&mut self.stats_before, total);
        total.since(before)
    }
}
