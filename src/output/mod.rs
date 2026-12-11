//! The output files. `sink.rs` is the orchestrator: it numbers, formats and reorders the
//! batches and owns the output thread. [`format`] holds the file names and formats,
//! `threads/` the file writer threads.
mod format;
mod sink;
mod threads;

pub use format::{
    ACCESSIONS_FILE, METADATA_FILE, OutputBatch, PEPTIDES_FILE, RUN_PARAMS_FILE, RunRecord,
    WriterWrapper, output_path, write_accessions,
};
#[cfg(test)]
pub(crate) use sink::push_decimal;
pub use sink::{FASTA_LINE_LEN, FormattedBatch, OutputSender, OutputSink, OutputStats};
pub use threads::FileStream;

#[cfg(test)]
mod tests;
