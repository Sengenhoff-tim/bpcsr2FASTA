//! Threads of one traversal pass:
//! reader (coordinator) → workers → writers (see `process_graphs::orchestrator`).
mod reader;
mod spiller;
mod worker;
mod writer;

pub use reader::read_graphs;
pub use spiller::Spiller;
pub use worker::worker_loop;
pub use writer::{Writer, WriterReport};
