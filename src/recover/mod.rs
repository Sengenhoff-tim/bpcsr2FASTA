//! `recover_metadata`'s library side: how an output peptide was built. `recovery.rs` is
//! the orchestrator; `run_output.rs` reads the run's output files, `paths.rs` finds and
//! describes the paths that spell a peptide.
mod paths;
mod recovery;
mod run_output;

pub use paths::{Construction, EmitRules};
pub(crate) use paths::{describe, find_paths};
pub use recovery::{Recovered, Recovery, recover};
pub(crate) use run_output::RunOutput;

#[cfg(test)]
mod tests;
