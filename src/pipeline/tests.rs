use crate::config::tuning::GIB;
use std::path::PathBuf;

use super::{EndOfTraversal, RunParams};
use crate::process_graphs::ProcessParams;

/// 100 GiB, 80 GiB of it for the tables.
fn params(exit_after_run: bool) -> RunParams {
    RunParams {
        outdir: PathBuf::new(),
        zip: None,
        passes: 1,
        process: ProcessParams {
            threads: 1,
            max_vars: 3,
            max_ptms: 3,
            max_cleavages: 3,
            bucket_size: 16,
            table_budget: (80 * GIB) as usize,
            batch_budget: 0,
            max_handles: None,
        },
        memory: 100 * GIB,
        dedup_budget: 70 * GIB,
        exit_after_run,
    }
}

#[test]
fn tables_are_freed_only_for_a_spill_that_does_not_fit_beside_them() {
    let p = params(true);
    let keep = |budget| EndOfTraversal {
        free_tables: false,
        dedup_budget: budget,
    };
    let free = EndOfTraversal {
        free_tables: true,
        dedup_budget: 70 * GIB,
    };
    assert_eq!(p.end_of_traversal(None), keep(0));
    // production: a small spill fits into the 20 GiB beside the tables
    assert_eq!(p.end_of_traversal(Some(GIB)), keep(20 * GIB));
    assert_eq!(p.end_of_traversal(Some(20 * GIB)), keep(20 * GIB));
    assert_eq!(p.end_of_traversal(Some(20 * GIB + 1)), free);
    // runs in one process (tests) always free them
    let p = params(false);
    for need in [None, Some(0), Some(GIB), Some(50 * GIB)] {
        assert_eq!(p.end_of_traversal(need), free);
    }
}
