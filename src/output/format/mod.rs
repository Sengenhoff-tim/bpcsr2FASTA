//! Output file names and formats: the files and their gzip members (`files.rs`), the
//! batches they are written from (`batch.rs`), the fasta records (`fasta.rs`) and the run
//! record for recovery (`run_record.rs`).
mod batch;
mod fasta;
mod files;
mod run_record;

pub use batch::OutputBatch;
#[cfg(test)]
pub use fasta::push_decimal;
pub use fasta::push_fasta;
pub use files::{
    ACCESSIONS_FILE, METADATA_FILE, PEPTIDES_FILE, encode, output_path, write_accessions,
};
pub use run_record::{RUN_PARAMS_FILE, RunRecord};
