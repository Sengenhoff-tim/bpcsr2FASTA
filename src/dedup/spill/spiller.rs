//! Spill files of one writer: entries evicted from its dedup table, sharded by bucket, one
//! set of files per pass (`tmp/p{pass}/w{writer}/shard_{s}.zst`).

use std::{
    fs::{File, OpenOptions, create_dir_all},
    io::{BufWriter, Write},
    path::{Path, PathBuf},
};

use anyhow::{Context, Result};
use zstd::stream::write::Encoder;

use crate::{config::defaults::SPILL_ZSTD_LEVEL, dedup::Entry};

use super::write_record;

/// A shard file. Records go straight into the zstd encoder, which buffers its input
/// and compresses in blocks; the file below is buffered as well.
type Shard = Encoder<'static, BufWriter<File>>;

/// Spill files of one writer for the current pass, opened on first use.
pub struct Spiller {
    tmp_dir: PathBuf,
    writer_idx: usize,
    n_shards: usize,
    /// index of the current pass
    pass: usize,
    shards: Option<Vec<Shard>>,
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

    fn open(&mut self) -> Result<&mut Vec<Shard>> {
        if self.shards.is_none() {
            let dir =
                Self::pass_dir(&self.tmp_dir, self.pass).join(format!("w{}", self.writer_idx));
            create_dir_all(&dir).with_context(|| format!("creating {}", dir.display()))?;
            let shards = (0..self.n_shards)
                .map(|s| {
                    let file = OpenOptions::new()
                        .create(true)
                        .append(true)
                        .open(dir.join(format!("shard_{s:x}.zst")))?;
                    Ok(Encoder::new(BufWriter::new(file), SPILL_ZSTD_LEVEL)?)
                })
                .collect::<Result<Vec<_>>>()?;
            self.shards = Some(shards);
        }
        Ok(self.shards.as_mut().expect("just opened"))
    }

    /// Writes an entry of dedup table bucket `bucket` to that bucket's shard. All copies
    /// of a sequence share a bucket, so they end up in the same shard file.
    pub fn write(&mut self, bucket: usize, entry: &Entry) -> Result<()> {
        let n_shards = self.n_shards;
        let shard = &mut self.open()?[bucket % n_shards];
        write_record(shard, &entry.seq, &entry.accs)
    }

    /// Closes the shard files of the current pass. Returns whether any were written.
    pub fn finish_pass(&mut self) -> Result<bool> {
        self.pass += 1;
        let Some(shards) = self.shards.take() else {
            return Ok(false);
        };
        for shard in shards {
            shard.finish()?.flush()?;
        }
        Ok(true)
    }
}
