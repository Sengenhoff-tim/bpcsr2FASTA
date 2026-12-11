//! The `.bpcsr` input. `source.rs` is the orchestrator: it opens the file and hands out a
//! stream of graphs per pass. [`format`] parses the binary format, [`names`] interns the
//! accessions, `threads/` reads ahead of the parser.
mod format;
mod names;
mod source;
mod threads;

pub(crate) use format::{
    BpcsrGraphs, FullGraph, GraphReader, NO_POSITION, count_varmods, first_location,
};
pub use format::{GRAPH_INDEX_FILE, GraphIndex, GraphLocation};
#[cfg(test)]
pub(crate) use format::{read_full_graph, read_single_graph};
pub use names::AccessionNames;
pub(crate) use names::AccessionTable;
pub use source::{BpcsrFile, BpcsrStream, open_graphs};
pub(crate) use source::{is_gzip, open_bpcsr};
pub(crate) use threads::ReadAhead;

#[cfg(test)]
mod tests;
