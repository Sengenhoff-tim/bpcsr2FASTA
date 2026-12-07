//! Conversion stage: reads the .bpcsr produced by protgraph and lays the graphs out as
//! arenas. With several passes the arenas are written once to a `.pgarena` file together
//! with the global accession table, and every pass reads them with a bulk copy per graph;
//! with a single pass the .bpcsr is converted on the fly instead.
mod accession_table;
mod binary_read;
mod bpcsr_file;
pub(crate) mod bpcsr_reader;
mod bpcsr_sections;
mod graph_conversion;

pub use accession_table::AccessionTable;
pub use bpcsr_file::BpcsrFile;
pub use graph_conversion::{convert_graphs, open_graphs, prepare_graphs};
