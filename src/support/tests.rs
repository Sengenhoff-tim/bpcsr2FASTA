//! Log wording helpers and the thread helpers' results.

use anyhow::bail;

use super::{Failure, StoppedEarly, count, join, join_all, spawn, spawn_scoped};

#[test]
fn count_pluralizes_unless_one() {
    assert_eq!(count(0u64, "graph"), "0 graphs");
    assert_eq!(count(1usize, "graph"), "1 graph");
    assert_eq!(count(2u32, "graph"), "2 graphs");
    assert_eq!(count(u64::MAX, "peptide"), format!("{} peptides", u64::MAX));
    // values that don't fit a u64 count as the largest one
    assert_eq!(count(u128::MAX, "graph"), format!("{} graphs", u64::MAX));
    // words ending in a hissing sound take "es"
    assert_eq!(count(2usize, "pass"), "2 passes");
    assert_eq!(count(1usize, "pass"), "1 pass");
    assert_eq!(count(3usize, "batch"), "3 batches");
    assert_eq!(count(2usize, "accession id"), "2 accession ids");
}

#[test]
fn join_returns_the_thread_result() {
    let ok = spawn("adder", || Ok(2 + 3)).unwrap();
    assert_eq!(join(ok).unwrap(), 5);

    let failed = spawn("reader", || -> anyhow::Result<()> { bail!("input gone") }).unwrap();
    assert_eq!(join(failed).unwrap_err().to_string(), "input gone");
}

#[test]
fn join_names_a_panicked_thread() {
    let handle = spawn("output", || -> anyhow::Result<()> { panic!("boom") }).unwrap();
    assert_eq!(join(handle).unwrap_err().to_string(), "output panicked");
}

#[test]
fn join_all_keeps_the_spawn_order() {
    let results = std::thread::scope(|s| {
        let handles = (0..8)
            .map(|i| spawn_scoped(s, format!("worker {i}"), move || Ok(i * 10)).unwrap())
            .collect();
        join_all(handles)
    });
    assert_eq!(results.unwrap(), (0..8).map(|i| i * 10).collect::<Vec<_>>());
}

#[test]
fn join_all_reports_a_panicked_pass_thread() {
    let result = std::thread::scope(|s| {
        let handles = vec![
            spawn_scoped(s, "worker 0".into(), || Ok(1)).unwrap(),
            spawn_scoped(s, "worker 1".into(), || -> anyhow::Result<i32> {
                panic!("boom")
            })
            .unwrap(),
        ];
        join_all(handles)
    });
    assert_eq!(result.unwrap_err().to_string(), "pipeline thread panicked");
}

/// A sender to a thread that failed reports that thread's error; to one that ended without
/// recording an error, a [`StoppedEarly`].
#[test]
fn closed_channels_report_the_cause() {
    let failure = Failure::default();
    let err = failure.closed("output");
    assert!(err.downcast_ref::<StoppedEarly>().is_some(), "{err:#}");
    assert_eq!(err.to_string(), "output thread stopped early");

    let _ = failure.record::<()>(Err(anyhow::anyhow!("disk full").context("writing f")));
    let err = failure.closed("output");
    assert!(err.downcast_ref::<StoppedEarly>().is_none());
    assert_eq!(
        format!("{err:#}"),
        "output thread failed: writing f: disk full"
    );
}

/// Set in the child process of `a_pass_thread_that_stopped_early_lets_the_cause_report`.
const CHILD: &str = "SUPPORT_TEST_CHILD";

/// Two pass threads fail: one with the cause, a moment later, and one at once because the
/// first stopped. The process must report the cause and exit. The failures exit the
/// process, so they run in a child: this test binary, started again for this test only.
#[test]
fn a_pass_thread_that_stopped_early_lets_the_cause_report() {
    use std::{process::Command, thread, time::Duration};

    if std::env::var(CHILD).is_ok() {
        thread::scope(|s| {
            spawn_scoped(s, "writer 0".into(), || -> anyhow::Result<()> {
                thread::sleep(Duration::from_millis(100));
                bail!("writing spill file w0: disk full")
            })
            .unwrap();
            spawn_scoped(s, "worker 0".into(), || -> anyhow::Result<()> {
                Err(StoppedEarly::error("writer 0 thread"))
            })
            .unwrap();
        });
        panic!("the threads returned instead of exiting");
    }

    let child = Command::new(std::env::current_exe().unwrap())
        .args([
            "support::tests::a_pass_thread_that_stopped_early_lets_the_cause_report",
            "--exact",
            "--nocapture",
        ])
        .env(CHILD, "1")
        .output()
        .unwrap();
    let stderr = String::from_utf8_lossy(&child.stderr);
    assert_eq!(child.status.code(), Some(1), "stderr: {stderr}");
    assert!(
        stderr.contains("error: writer 0 thread failed: writing spill file w0: disk full"),
        "stderr: {stderr}"
    );
    assert!(!stderr.contains("stopped early"), "stderr: {stderr}");
}
