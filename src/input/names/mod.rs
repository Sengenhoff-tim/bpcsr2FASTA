//! Accession names: interned to ids while parsing (`accession_table.rs`), and the names of
//! the ids shared with the rest of the run (`accession_names.rs`).
mod accession_names;
mod accession_table;

pub use accession_names::AccessionNames;
pub use accession_table::AccessionTable;
