//! Output stage: the output files and the final dedup of spilled shard files.
mod file_stream;
mod io;
mod output_files;
mod output_sink;
mod shard_dedup;
mod threading;

pub use output_files::{
    ACCESSIONS_FILE, METADATA_FILE, OUTPUT_GZIP_LEVEL, PEPTIDES_FILE, output_path, write_accessions,
};
#[cfg(test)]
pub(crate) use output_sink::push_decimal;
pub use output_sink::{FASTA_LINE_LEN, FormattedBatch, OutputSender, OutputSink, OutputStats};
pub use shard_dedup::{dedup_spilled, spill_need};
