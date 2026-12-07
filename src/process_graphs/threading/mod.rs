//! Threads of one traversal pass:
//! reader (coordinator) → dispatchers → workers → writers (see `process_graphs::orchestrator`).
mod dispatcher;
mod reader;
mod spiller;
mod worker;
mod writer;

pub use dispatcher::dispatcher_loop;
pub use reader::read_graphs;
pub use spiller::Spiller;
pub use worker::worker_loop;
pub use writer::{Writer, WriterReport};
