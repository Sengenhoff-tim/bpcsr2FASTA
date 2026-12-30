//! The binary `.bpcsr` format: graphs for the traversal (`bpcsr_reader.rs`) or complete
//! with qualifiers for recovery (`full_graph.rs`, `indexed_reader.rs`), qualifier parsing,
//! and the graph index the run writes for recovery.
mod binary_read;
mod bpcsr_reader;
mod counting_reader;
mod full_graph;
mod graph_index;
mod indexed_reader;
mod qualifiers;
mod sections;

pub use binary_read::skip_bytes;
pub use bpcsr_reader::BpcsrGraphs;
#[cfg(test)]
pub use bpcsr_reader::read_single_graph;
#[cfg(test)]
pub(crate) use bpcsr_reader::{GraphScratch, read_single_graph_with};
pub use counting_reader::CountingReader;
pub use full_graph::{FullGraph, NO_POSITION, read_full_graph};
pub use graph_index::{GRAPH_INDEX_FILE, GraphIndex, GraphLocation};
pub use indexed_reader::GraphReader;
pub use qualifiers::{count_varmods, first_location};
