//! The output directory of a run. A run holds an exclusive lock on `outdir/.lock` and
//! writes its files into `outdir/.incomplete/`; only [`OutputDir::commit`] moves them to
//! their final names. So a run that stops early (an error, a kill) never leaves truncated
//! files under final names, and a failed rerun keeps the previous complete output.
//!
//! A failed run removes its staging directory (the spill can be tens of GB), unless a spill
//! file was corrupt: then it is kept for inspection ([`OutputDir::keep`]). A pass thread
//! that ends the process applies the same rule on its way out ([`StagingCleanup`]); only a
//! killed run (or an abort on a panic) leaves the directory, and the next run removes it.
//!
//! Invariant: `run_params.txt` present ⇒ every output file beside it belongs to that run.
//! The commit removes the old `run_params.txt` first and renames the new one last.
//!
//! The files are not synced to disk (fsync): that would make the run wait for the kernel
//! to write the output that is still in memory, ~8 s on 2.9 GB and an estimated 20-60 s on
//! the full production output. Errors, kills and process crashes lose nothing written, so
//! the invariant holds for them; only a power loss or kernel crash shortly after a run
//! (before the kernel wrote the data, ~30 s) can leave final names with short or empty
//! files. Nextflow reruns a task after such a crash in any case.

use std::{
    fs::{self, File, TryLockError},
    io::ErrorKind,
    path::{Path, PathBuf},
};

use anyhow::{Context, Result, bail};
use tracing::{info, warn};

use crate::input::GRAPH_INDEX_FILE;

use super::{ACCESSIONS_FILE, METADATA_FILE, PEPTIDES_FILE, RUN_RECORD_FILE, output_path};

/// The run's files until the commit, inside the output directory (same filesystem, so the
/// commit only renames).
pub const STAGING_DIR: &str = ".incomplete";
/// Locked by the running run; the lock dies with the process, so a killed run leaves no
/// stale lock.
pub const LOCK_FILE: &str = ".lock";

/// The output files a commit replaces, in both formats: a file of these the run did not
/// write is removed, so no stale file of an older run stays beside the new
/// `run_params.txt`. `run_params.txt` itself is handled apart.
fn data_files() -> Vec<String> {
    let mut names = vec![GRAPH_INDEX_FILE.to_string()];
    for name in [PEPTIDES_FILE, METADATA_FILE, ACCESSIONS_FILE] {
        for zip in [false, true] {
            let path = output_path(Path::new(""), name, zip);
            names.push(path.to_string_lossy().into_owned());
        }
    }
    names
}

/// A locked output directory with the staging directory of the running run.
pub struct OutputDir {
    outdir: PathBuf,
    staging: PathBuf,
    /// committed, or kept for inspection: `Drop` leaves the staging directory alone
    done: bool,
    /// held until the run ends; dropped after the staging cleanup in `Drop`
    _lock: File,
}

impl OutputDir {
    /// Creates `outdir` if needed, locks it and creates a fresh staging directory, removing
    /// one left by a killed run. Fails at once if another run holds the lock. The files of
    /// the previous run in `outdir` are not touched.
    pub fn open(outdir: &Path) -> Result<Self> {
        fs::create_dir_all(outdir)
            .with_context(|| format!("creating the output directory {}", outdir.display()))?;
        let lock_path = outdir.join(LOCK_FILE);
        let lock = File::options()
            .create(true)
            .truncate(false)
            .write(true)
            .open(&lock_path)
            .with_context(|| format!("opening {}", lock_path.display()))?;
        match lock.try_lock() {
            Ok(()) => {}
            Err(TryLockError::WouldBlock) => bail!(
                "another run is using the output directory {}",
                outdir.display()
            ),
            // some network filesystems (NFS without a lock service) have no locks: run
            // unprotected rather than not at all
            Err(TryLockError::Error(e)) if locks_unsupported(&e) => warn!(
                "OUTPUT: the filesystem of {} does not support file locks ({e}); runs into \
                 this directory are not kept from each other",
                outdir.display()
            ),
            Err(TryLockError::Error(e)) => {
                return Err(e).with_context(|| format!("locking {}", lock_path.display()));
            }
        }
        let staging = outdir.join(STAGING_DIR);
        if staging.exists() {
            info!(
                "OUTPUT: removing {}, left by a run that did not finish",
                staging.display()
            );
            fs::remove_dir_all(&staging)
                .with_context(|| format!("removing {}", staging.display()))?;
        }
        fs::create_dir(&staging).with_context(|| format!("creating {}", staging.display()))?;
        Ok(Self {
            outdir: outdir.to_path_buf(),
            staging,
            done: false,
            _lock: lock,
        })
    }

    /// Where the run writes its files.
    pub fn staging(&self) -> &Path {
        &self.staging
    }

    /// Moves the staged files to their final names: removes the old `run_params.txt`,
    /// then the old outputs this run did not write, renames the data files and
    /// `run_params.txt` last, and removes the staging directory. Call once the run's files
    /// are complete and closed. Renames only: no copy, no sync to disk (see the module).
    pub fn commit(mut self) -> Result<()> {
        let data = data_files();
        // run_params.txt last
        let all: Vec<&str> = data
            .iter()
            .map(String::as_str)
            .chain([RUN_RECORD_FILE])
            .collect();
        let staged = |name: &str| self.staging.join(name);
        remove_if_exists(&self.outdir.join(RUN_RECORD_FILE))?;
        for name in &data {
            if !staged(name).exists() {
                remove_if_exists(&self.outdir.join(name))?;
            }
        }
        for name in all {
            let from = staged(name);
            if from.exists() {
                let to = self.outdir.join(name);
                fs::rename(&from, &to)
                    .with_context(|| format!("moving {} to {}", from.display(), to.display()))?;
            }
        }
        fs::remove_dir_all(&self.staging)
            .with_context(|| format!("removing {}", self.staging.display()))?;
        self.done = true;
        Ok(())
    }

    /// Leaves the staging directory of a failed run for inspection instead of removing it;
    /// the next run into this output directory removes it.
    pub fn keep(mut self) {
        self.done = true;
        self.cleanup().after_failure(true);
    }

    /// The cleanup of the staging directory after a failure, for a path that doesn't
    /// return to the owner of this `OutputDir` (a pass thread ending the process).
    pub fn cleanup(&self) -> StagingCleanup {
        StagingCleanup {
            outdir: self.outdir.clone(),
            staging: self.staging.clone(),
        }
    }
}

impl Drop for OutputDir {
    /// A run that neither committed nor kept its files (an error returned) removes them,
    /// freeing the spill at once. Best effort: a killed run leaves them to the next.
    fn drop(&mut self) {
        if !self.done {
            self.cleanup().after_failure(false);
        }
    }
}

/// What happens to the staging directory of a failed run: removed, or kept if a spill file
/// was corrupt (the evidence). Used by [`OutputDir`] and by the exit of a pass thread.
#[derive(Debug, Clone)]
pub struct StagingCleanup {
    outdir: PathBuf,
    staging: PathBuf,
}

impl StagingCleanup {
    /// Keeps the staging directory if `corrupt_spill`, else removes it.
    pub fn after_failure(&self, corrupt_spill: bool) {
        if corrupt_spill {
            warn!(
                "OUTPUT: kept {} ({} MiB) for inspection; the next run into {} removes it",
                self.staging.display(),
                dir_size(&self.staging) >> 20,
                self.outdir.display()
            );
        } else {
            self.remove();
        }
    }

    /// Removes the staging directory, freeing the spill at once. A run ending from a pass
    /// thread still has threads writing into it, which may create a file meanwhile: retried.
    fn remove(&self) {
        let size = dir_size(&self.staging);
        let mut result = fs::remove_dir_all(&self.staging);
        for _ in 0..2 {
            match &result {
                Err(e) if e.kind() == ErrorKind::DirectoryNotEmpty => {
                    result = fs::remove_dir_all(&self.staging);
                }
                _ => break,
            }
        }
        match result {
            Ok(()) => info!(
                "OUTPUT: removed {} ({} MiB) of the failed run; the previous output is untouched",
                self.staging.display(),
                size >> 20
            ),
            Err(e) if e.kind() == ErrorKind::NotFound => {}
            Err(e) => warn!("OUTPUT: could not remove {}: {e}", self.staging.display()),
        }
    }
}

/// Bytes of the files below `dir`, for the log; unreadable parts count as 0.
fn dir_size(dir: &Path) -> u64 {
    let Ok(entries) = fs::read_dir(dir) else {
        return 0;
    };
    entries
        .flatten()
        .map(|entry| match entry.file_type() {
            Ok(t) if t.is_dir() => dir_size(&entry.path()),
            Ok(_) => entry.metadata().map_or(0, |m| m.len()),
            Err(_) => 0,
        })
        .sum()
}

/// Whether locking failed because the filesystem has no locks (`EOPNOTSUPP`, or `ENOLCK`
/// from an NFS mount without a lock service), not because of the lock file.
pub(super) fn locks_unsupported(e: &std::io::Error) -> bool {
    /// `ENOLCK` on Linux
    const NO_LOCKS: i32 = 37;
    e.kind() == ErrorKind::Unsupported
        || (cfg!(target_os = "linux") && e.raw_os_error() == Some(NO_LOCKS))
}

fn remove_if_exists(path: &Path) -> Result<()> {
    match fs::remove_file(path) {
        Ok(()) => Ok(()),
        Err(e) if e.kind() == ErrorKind::NotFound => Ok(()),
        Err(e) => Err(e).with_context(|| format!("removing {}", path.display())),
    }
}
