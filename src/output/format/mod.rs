//! Output file names and formats: the files (`files.rs`), the batches they are written
//! from (`batch.rs`), their gzip members (`gzip.rs`) and the run record for recovery
//! (`run_record.rs`).
mod batch;
mod files;
mod gzip;
mod run_record;

pub use batch::OutputBatch;
pub use files::{ACCESSIONS_FILE, METADATA_FILE, PEPTIDES_FILE, output_path, write_accessions};
pub use gzip::encode;
pub use run_record::{RUN_PARAMS_FILE, RunRecord};
