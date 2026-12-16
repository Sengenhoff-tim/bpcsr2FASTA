//! The output files. `sink.rs` is the orchestrator: it numbers, formats and reorders the
//! batches and owns the output thread. `format/` holds the file names and formats,
//! `file_stream.rs` the file writer threads.
mod file_stream;
mod format;
mod sink;

pub(crate) use file_stream::FileStream;
#[cfg(test)]
pub(crate) use format::push_decimal;
pub use format::{
    ACCESSIONS_FILE, METADATA_FILE, PEPTIDES_FILE, RUN_PARAMS_FILE, RunRecord, output_path,
};
pub(crate) use format::{OutputBatch, encode, push_fasta, write_accessions};
#[cfg(test)]
pub(crate) use sink::FormattedBatch;
pub(crate) use sink::{OutputSender, OutputSink, OutputStats};

#[cfg(test)]
mod tests;
