//! Cross-cutting plumbing (no orchestrator): `logging.rs` sets up `exceptions.log`,
//! `threads.rs` spawns and joins threads with a common failure policy, `huge_pages.rs`
//! allocates the dedup tables on transparent huge pages.
mod huge_pages;
mod logging;
mod threads;

pub use huge_pages::huge_page_slice;
pub use logging::{BUG, LOG_FILE, count, flush_log, init_logging, report_error};
pub(crate) use threads::{
    Failure, Handle, StoppedEarly, join, join_all, on_pass_exit, spawn, spawn_scoped,
};

#[cfg(test)]
mod tests;
