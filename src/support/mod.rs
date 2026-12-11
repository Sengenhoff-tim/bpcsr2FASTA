//! Cross-cutting plumbing (no orchestrator): `logging.rs` sets up `exceptions.log`.
mod logging;

pub use logging::{LoggingConfig, init_logging};
