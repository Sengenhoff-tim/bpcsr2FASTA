//! Spill files of one writer: entries evicted from its dedup table, sharded by bucket, one
//! set of files per pass (`tmp/p{pass}/w{writer}/shard_{s}.zst`, see [`ShardSet`]).

use std::path::{Path, PathBuf};

use anyhow::Result;

use crate::dedup::Entry;

use super::{ShardFile, ShardSet};

/// Spill files of one writer for the current pass, created on first use.
pub struct Spiller {
    tmp_dir: PathBuf,
    writer_idx: usize,
    n_shards: usize,
    /// index of the current pass
    pass: usize,
    shards: Option<ShardSet>,
}

impl Spiller {
    pub fn new(tmp_dir: &Path, writer_idx: usize, n_shards: usize) -> Self {
        Self {
            tmp_dir: tmp_dir.to_path_buf(),
            writer_idx,
            n_shards: n_shards.max(1),
            pass: 0,
            shards: None,
        }
    }

    /// Directory of the spill files of pass `pass` (all writers).
    pub fn pass_dir(tmp_dir: &Path, pass: usize) -> PathBuf {
        tmp_dir.join(format!("p{pass}"))
    }

    /// Writes an entry of dedup table bucket `bucket` to that bucket's shard. All copies
    /// of a sequence share a bucket, so they end up in the same shard file.
    pub fn write(&mut self, bucket: usize, entry: &Entry) -> Result<()> {
        let shards = self.shards.get_or_insert_with(|| {
            let dir =
                Self::pass_dir(&self.tmp_dir, self.pass).join(format!("w{}", self.writer_idx));
            ShardSet::new(dir, "shard_".into(), self.n_shards, true)
        });
        shards.write(bucket % shards.len(), &entry.seq, &entry.accs)
    }

    /// Writes the remaining records and closes the shard files of the current pass.
    /// Returns the files written, with their counts (none if nothing was spilled).
    pub fn finish_pass(&mut self) -> Result<Vec<ShardFile>> {
        self.pass += 1;
        match self.shards.take() {
            Some(shards) => shards.finish(),
            None => Ok(Vec::new()),
        }
    }
}
