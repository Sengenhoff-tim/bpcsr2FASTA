//! Spawning and joining threads, with one of two failure policies:
//!
//! - **Pass threads** ([`spawn_scoped`]): a failure ends the process. The failures that occur
//!   there (a full disk while spilling, a closed output) can't be recovered within the run,
//!   and unwinding the pass instead could deadlock (batch buffers queued for a failed writer
//!   are lost while the other writers keep the pool open). Builds abort on panic (tests
//!   unwind) for the same reason.
//! - **Other threads** ([`spawn`]: output, file writers, shard workers): their error is
//!   returned by [`join`], since their callers wait for them without holding anything they
//!   need.

use std::thread::{self, JoinHandle, Scope, ScopedJoinHandle};

use anyhow::{Error, Result, anyhow};

pub type Handle<'s, T> = ScopedJoinHandle<'s, T>;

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
        .map_err(|e| anyhow!("failed to spawn thread {name}: {e}"))
}

/// Reports the failure of thread `name` and exits. The log is written by a background
/// thread that `exit` doesn't wait for, so the reason goes to stderr first.
fn exit_on(name: &str, e: &Error) -> ! {
    eprintln!("error: {name}: {e:#}");
    tracing::error!("{name}: {e:#}");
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
        .map_err(|e| anyhow!("failed to spawn thread {name}: {e}"))
}

/// Waits for a thread from [`spawn`] and returns its result.
pub fn join<T>(handle: JoinHandle<Result<T>>) -> Result<T> {
    let name = handle.thread().name().unwrap_or("thread").to_owned();
    handle.join().map_err(|_| anyhow!("{name} panicked"))?
}
