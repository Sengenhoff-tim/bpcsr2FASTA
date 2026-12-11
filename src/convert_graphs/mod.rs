//! Reads the .bpcsr produced by protgraph and lays each graph out as arena on the fly.
//! Every pass parses the file again.
mod accession_table;
pub(crate) mod binary_read;
mod bpcsr_file;
pub(crate) mod bpcsr_reader;
mod bpcsr_sections;
pub(crate) mod counting_reader;

pub use accession_table::AccessionTable;
pub use bpcsr_file::{BpcsrFile, is_gzip, open_bpcsr, open_graphs};
