//! Thread bodies of a pass: the reader turns graphs into jobs, workers search them and
//! route the peptides to the writers.
mod reader;
mod worker;

pub use reader::read_graphs;
pub use worker::worker_loop;
