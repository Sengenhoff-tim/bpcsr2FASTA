//! Output file names and formats: the files and their gzip members (`files.rs`), the
//! batches they are written from (`batch.rs`) and the run record for recovery
//! (`run_record.rs`).
mod batch;
mod files;
mod run_record;

pub use batch::OutputBatch;
pub use files::{
    ACCESSIONS_FILE, METADATA_FILE, PEPTIDES_FILE, encode, output_path, write_accessions,
};
pub use run_record::{RUN_PARAMS_FILE, RunRecord};
