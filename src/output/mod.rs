//! The output files. `sink.rs` is the orchestrator: it numbers, formats and reorders the
//! batches and owns the output thread. [`format`] holds the file names and formats,
//! `threads/` the file writer threads.
mod format;
mod sink;
mod threads;

pub use format::{
    ACCESSIONS_FILE, METADATA_FILE, PEPTIDES_FILE, RUN_PARAMS_FILE, RunRecord, output_path,
};
pub(crate) use format::{OutputBatch, encode, write_accessions};
#[cfg(test)]
pub(crate) use sink::FormattedBatch;
#[cfg(test)]
pub(crate) use sink::push_decimal;
pub(crate) use sink::{OutputSender, OutputSink, OutputStats};
pub(crate) use threads::FileStream;

#[cfg(test)]
mod tests;
