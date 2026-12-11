//! The depth-first search over a graph (`traversal.rs`), its per-path state and the
//! limits it checks.
mod context;
#[cfg(test)]
mod output;
mod path_state;
mod traversal;

pub use context::TraversalContext;
pub use path_state::PathState;
