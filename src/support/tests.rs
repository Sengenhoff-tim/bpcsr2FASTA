//! Log wording helpers and the thread helpers' results.

use anyhow::bail;

use super::{
    Failure, LOG_FILE, StoppedEarly, count, init_logging, join, join_all, on_pass_exit, spawn,
    spawn_scoped,
};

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

/// Set in the child process of `a_pass_thread_exit_runs_the_hook_of_the_run`: the file the
/// hook writes; `HOOK_DROPPED` set too drops the hook's guard before the thread fails.
const HOOK_MARKER: &str = "SUPPORT_TEST_HOOK_MARKER";
const HOOK_DROPPED: &str = "SUPPORT_TEST_HOOK_DROPPED";

/// A pass thread that ends the process runs the run's exit hook with its error, after
/// reporting it (the staging cleanup of `run()`), and none once the run dropped the guard.
/// The failure exits the process, so it runs in a child.
#[test]
fn a_pass_thread_exit_runs_the_hook_of_the_run() {
    use std::{fs, process::Command, thread};

    if let Ok(marker) = std::env::var(HOOK_MARKER) {
        let guard = on_pass_exit(move |e| fs::write(marker, format!("{e:#}")).unwrap());
        if std::env::var(HOOK_DROPPED).is_ok() {
            drop(guard);
        }
        thread::scope(|s| {
            spawn_scoped(s, "writer 0".into(), || -> anyhow::Result<()> {
                bail!("writing spill file w0: disk full")
            })
            .unwrap();
        });
        panic!("the thread returned instead of exiting");
    }

    let dir = tempfile::tempdir().unwrap();
    for dropped in [false, true] {
        let marker = dir.path().join(format!("hook_{dropped}"));
        let mut child = Command::new(std::env::current_exe().unwrap());
        child
            .args([
                "support::tests::a_pass_thread_exit_runs_the_hook_of_the_run",
                "--exact",
                "--nocapture",
            ])
            .env(HOOK_MARKER, &marker);
        if dropped {
            child.env(HOOK_DROPPED, "1");
        }
        let out = child.output().unwrap();
        let stderr = String::from_utf8_lossy(&out.stderr);
        assert_eq!(out.status.code(), Some(1), "stderr: {stderr}");
        assert!(
            stderr.contains("error: writer 0 thread failed: writing spill file w0: disk full"),
            "stderr: {stderr}"
        );
        if dropped {
            assert!(!marker.exists(), "a dropped guard removes the hook");
        } else {
            assert_eq!(
                fs::read_to_string(&marker).unwrap(),
                "writing spill file w0: disk full"
            );
        }
    }
}

/// Set in the child process of `a_pass_thread_exit_flushes_the_log`.
const LOG_CHILD: &str = "SUPPORT_TEST_LOG_CHILD";

/// A pass thread that ends the process writes its error to the log file before the exit:
/// the log file's writer thread queues lines, and `process::exit` runs no destructors. Runs
/// in a child, in a directory of its own (the log file is written to the working directory).
#[test]
fn a_pass_thread_exit_flushes_the_log() {
    use std::{fs, process::Command, thread};

    if std::env::var(LOG_CHILD).is_ok() {
        init_logging(tracing::level_filters::LevelFilter::INFO).unwrap();
        thread::scope(|s| {
            spawn_scoped(s, "writer 0".into(), || -> anyhow::Result<()> {
                bail!("writing spill file w0: disk full")
            })
            .unwrap();
        });
        panic!("the thread returned instead of exiting");
    }

    let dir = tempfile::tempdir().unwrap();
    let out = Command::new(std::env::current_exe().unwrap())
        .args([
            "support::tests::a_pass_thread_exit_flushes_the_log",
            "--exact",
            "--nocapture",
        ])
        .current_dir(dir.path())
        .env(LOG_CHILD, "1")
        .output()
        .unwrap();
    assert_eq!(
        out.status.code(),
        Some(1),
        "stderr: {}",
        String::from_utf8_lossy(&out.stderr)
    );
    let log = fs::read_to_string(dir.path().join(LOG_FILE)).unwrap();
    assert!(
        log.contains("writer 0 thread failed: writing spill file w0: disk full"),
        "log: {log}"
    );
}

/// A thread the system refuses at its limit on threads (`EAGAIN`) gets a hint how to stay
/// below it; other refusals don't.
#[test]
fn a_thread_refused_at_the_system_limit_gets_a_hint() {
    use std::io::{Error, ErrorKind};

    use super::threads::spawn_error;

    let at_limit = format!(
        "{:#}",
        spawn_error("worker 3", &Error::from(ErrorKind::WouldBlock))
    );
    assert!(
        at_limit.contains("failed to start thread worker 3")
            && at_limit.contains("ulimit -u")
            && at_limit.contains("lower --threads"),
        "{at_limit}"
    );
    let other = format!(
        "{:#}",
        spawn_error("worker 3", &Error::from(ErrorKind::OutOfMemory))
    );
    assert!(
        other.contains("failed to start thread worker 3") && !other.contains("ulimit"),
        "{other}"
    );
}
