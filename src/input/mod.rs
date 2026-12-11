//! The `.bpcsr` input. `source.rs` is the orchestrator: it opens the file and hands out a
//! stream of graphs per pass. [`format`] parses the binary format, [`names`] interns the
//! accessions, `threads/` reads ahead of the parser.
mod format;
mod graph_source;
mod names;
mod source;
mod threads;

pub use format::{
    BpcsrGraphs, CountingReader, FullGraph, GRAPH_INDEX_FILE, GraphIndex, GraphLocation,
    GraphReader, NO_POSITION, VARMOD, count_varmods, first_location, read_full_graph,
    read_single_graph,
};
pub use graph_source::{AccessionNames, GraphSource, GraphStream};
pub use names::AccessionTable;
pub use source::{BpcsrFile, is_gzip, open_bpcsr, open_graphs};
pub use threads::ReadAhead;
