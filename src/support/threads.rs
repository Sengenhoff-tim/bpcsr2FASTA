//! Spawning and joining threads, with one of two failure policies:
//!
//! - **Pass threads** ([`spawn_scoped`]): a failure ends the process. The failures that occur
//!   there (a full disk while spilling, a closed output) can't be recovered within the run,
//!   and unwinding the pass instead could deadlock (batch buffers queued for a failed writer
//!   are lost while the other writers keep the pool open). Builds abort on panic (tests
//!   unwind) for the same reason. What the run would do with a returned error (remove its
//!   staging directory) is done on the way out instead: [`on_pass_exit`].
//! - **Other threads** ([`spawn`]: output, file writers, shard workers): their error is
//!   returned by [`join`], since their callers wait for them without holding anything they
//!   need.
//!
//! A failing thread closes its channels, so others fail next with a mere consequence ("the
//! writer stopped"). The cause must be what the user sees: a thread of [`spawn`] leaves its
//! error in a [`Failure`] before its channel closes, for its senders to report; a pass
//! thread failing with a [`StoppedEarly`] waits for the failing thread to report first.

use std::{
    fmt,
    sync::{Arc, Mutex, MutexGuard, OnceLock, PoisonError},
    thread::{self, JoinHandle, Scope, ScopedJoinHandle},
};

use anyhow::{Error, Result, anyhow};

use super::{flush_log, report_error};
use crate::config::defaults::STOPPED_EARLY_GRACE;

/// An error that only follows from another thread's failure: the channel to `0` closed.
/// That thread reports the cause.
#[derive(Debug)]
pub struct StoppedEarly(pub String);

impl fmt::Display for StoppedEarly {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{} stopped early", self.0)
    }
}

impl std::error::Error for StoppedEarly {}

impl StoppedEarly {
    /// The error for a closed channel to `what` ("writer 3 thread").
    pub fn error(what: impl Into<String>) -> Error {
        Error::new(Self(what.into()))
    }
}

/// The error of a thread that failed, kept for the threads that find its channel closed.
#[derive(Debug, Clone, Default)]
pub struct Failure(Arc<OnceLock<String>>);

impl Failure {
    /// Keeps the error of `result`, if any. Call before the thread's receiver is dropped,
    /// so a sender that sees the channel closed finds the error here.
    pub fn record<T>(&self, result: Result<T>) -> Result<T> {
        if let Err(e) = &result {
            let _ = self.0.set(format!("{e:#}"));
        }
        result
    }

    /// The error for a sender whose channel to thread `name` closed: that thread's error,
    /// or [`StoppedEarly`] if it recorded none.
    pub fn closed(&self, name: &str) -> Error {
        match self.0.get() {
            Some(cause) => anyhow!("{name} thread failed: {cause}"),
            None => StoppedEarly::error(format!("{name} thread")),
        }
    }
}

pub type Handle<'s, T> = ScopedJoinHandle<'s, T>;

/// What a pass thread that ends the process does first, with its error.
type ExitHook = Box<dyn FnOnce(&Error) + Send>;

/// The hook of the running run, if it set one ([`on_pass_exit`]). Its lock also lets one
/// failing pass thread at a time report and exit.
static EXIT_HOOK: Mutex<Option<ExitHook>> = Mutex::new(None);

fn exit_hook() -> MutexGuard<'static, Option<ExitHook>> {
    EXIT_HOOK.lock().unwrap_or_else(PoisonError::into_inner)
}

/// Runs `hook` with the error of a pass thread that ends the process, after the error is
/// reported and before the process exits; until the returned guard is dropped (the end of
/// the run that set it). A later hook replaces an earlier one.
pub fn on_pass_exit(hook: impl FnOnce(&Error) + Send + 'static) -> PassExitGuard {
    *exit_hook() = Some(Box::new(hook));
    PassExitGuard(())
}

/// Removes the hook of [`on_pass_exit`] when dropped.
#[must_use = "the hook is removed when the guard is dropped"]
pub struct PassExitGuard(());

impl Drop for PassExitGuard {
    fn drop(&mut self) {
        exit_hook().take();
    }
}

/// Spawns `f` as a named thread of the pass. If `f` fails, the process exits.
pub fn spawn_scoped<'s, T: Send + 's>(
    s: &'s Scope<'s, '_>,
    name: String,
    f: impl FnOnce() -> Result<T> + Send + 's,
) -> Result<Handle<'s, T>> {
    let thread_name = name.clone();
    thread::Builder::new()
        .name(name.clone())
        .spawn_scoped(s, move || f().unwrap_or_else(|e| exit_on(&thread_name, &e)))
        .map_err(|e| spawn_error(&name, &e))
}

/// The error for a thread `name` the system refused to start; at its thread limit, with a
/// hint how to stay below it.
pub(super) fn spawn_error(name: &str, e: &std::io::Error) -> Error {
    let hint = if e.kind() == std::io::ErrorKind::WouldBlock {
        " (the system's limit on threads or processes, see `ulimit -u`; lower --threads)"
    } else {
        ""
    };
    anyhow!("failed to start thread {name}: {e}{hint}")
}

/// Reports the failure of thread `name`, runs the hook of [`on_pass_exit`], flushes the
/// log and exits. A [`StoppedEarly`] waits first, so the thread whose failure caused it
/// reports its error and ends the process; only if that does not happen is the consequence
/// reported. One thread at a time: another failing meanwhile waits for the lock (and the
/// process ends first), so it neither reports a consequence nor exits while the hook is
/// removing files.
fn exit_on(name: &str, e: &Error) -> ! {
    if e.downcast_ref::<StoppedEarly>().is_some() {
        thread::sleep(STOPPED_EARLY_GRACE);
    }
    let mut hook = exit_hook();
    report_error(&anyhow!("{name} thread failed: {e:#}"));
    if let Some(hook) = hook.take() {
        hook(e);
    }
    // the error and the hook's lines are queued for the log file's writer thread
    flush_log();
    std::process::exit(1)
}

/// Joins every pass thread; returns the results, or the first error.
pub fn join_all<T>(handles: Vec<Handle<'_, T>>) -> Result<Vec<T>> {
    let mut results = Vec::with_capacity(handles.len());
    let mut first_err = None;
    for handle in handles {
        match handle.join() {
            Ok(v) => results.push(v),
            // only with unwinding panics (tests); release builds abort
            Err(_) => {
                first_err.get_or_insert(anyhow!("pipeline thread panicked"));
            }
        }
    }
    first_err.map_or(Ok(results), Err)
}

/// Spawns `f` as a named thread whose result [`join`] returns.
pub fn spawn<T: Send + 'static>(
    name: &str,
    f: impl FnOnce() -> Result<T> + Send + 'static,
) -> Result<JoinHandle<Result<T>>> {
    thread::Builder::new()
        .name(name.into())
        .spawn(f)
        .map_err(|e| spawn_error(name, &e))
}

/// Waits for a thread from [`spawn`] and returns its result.
pub fn join<T>(handle: JoinHandle<Result<T>>) -> Result<T> {
    let name = handle.thread().name().unwrap_or("thread").to_owned();
    handle.join().map_err(|_| anyhow!("{name} panicked"))?
}
