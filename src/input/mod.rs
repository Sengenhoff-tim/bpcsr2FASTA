//! The `.bpcsr` input. `source.rs` is the orchestrator: it opens the file and hands out a
//! stream of graphs per pass. `format/` parses the binary format, `accessions.rs` interns
//! the accession names, and `read_ahead.rs` reads ahead of the parser in a thread.
mod accessions;
mod format;
mod read_ahead;
mod source;

pub use accessions::AccessionNames;
pub(crate) use accessions::AccessionTable;
pub(crate) use format::{
    BpcsrGraphs, FullGraph, GraphReader, NO_POSITION, count_varmods, first_location, skip_bytes,
};
pub use format::{GRAPH_INDEX_FILE, GraphIndex, GraphLocation};
#[cfg(test)]
pub(crate) use format::{read_full_graph, read_single_graph};
pub(crate) use read_ahead::ReadAhead;
pub use source::{BpcsrFile, BpcsrStream, open_graphs};
pub(crate) use source::{is_gzip, open_bpcsr};

#[cfg(test)]
mod tests;
