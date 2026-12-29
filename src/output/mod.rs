//! The output files. `sink.rs` is the orchestrator: it numbers, formats and reorders the
//! batches and owns the output thread. `format/` holds the file names and formats,
//! `file_stream.rs` the file writer threads, `staging.rs` the locked output directory whose
//! files get their final names only when the run completes.
mod file_stream;
mod format;
mod sink;
mod staging;

pub(crate) use file_stream::FileStream;
#[cfg(test)]
pub(crate) use format::push_decimal;
pub use format::{
    ACCESSIONS_FILE, METADATA_FILE, PEPTIDES_FILE, RUN_RECORD_FILE, RunRecord, output_path,
};
pub(crate) use format::{OutputBatch, encode, push_fasta, write_accessions};
#[cfg(test)]
pub(crate) use sink::FormattedBatch;
pub(crate) use sink::{OutputSender, OutputSink, OutputStats};
pub use staging::{LOCK_FILE, OutputDir, STAGING_DIR, StagingCleanup};

#[cfg(test)]
mod tests;
