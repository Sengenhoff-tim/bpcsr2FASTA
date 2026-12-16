//! Cross-cutting plumbing (no orchestrator): `logging.rs` sets up `exceptions.log`,
//! `threads.rs` spawns and joins threads with a common failure policy.
mod logging;
mod threads;

pub use logging::{LOG_FILE, count, init_logging, report_error};
pub(crate) use threads::{Handle, join, join_all, spawn, spawn_scoped};

#[cfg(test)]
mod tests;
