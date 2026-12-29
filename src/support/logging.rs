use anyhow::{Context, Result};
use std::{
    fs::File,
    sync::{Mutex, PoisonError},
};
use tracing::level_filters::LevelFilter;
use tracing_appender::non_blocking::WorkerGuard;
use tracing_subscriber::Layer;
use tracing_subscriber::filter::Targets;
use tracing_subscriber::{layer::SubscriberExt, util::SubscriberInitExt};

/// The log file, in the working directory.
pub const LOG_FILE: &str = "exceptions.log";

/// Appended to errors that only a bug can cause, so nobody looks for them in the input.
pub const BUG: &str = "a bug in bpcsr_to_fasta: please report it with exceptions.log";

/// `n` and `word`, plural unless `n` is 1: "1 graph", "2 graphs", "2 passes".
pub fn count(n: impl TryInto<u64>, word: &str) -> String {
    match n.try_into().unwrap_or(u64::MAX) {
        1 => format!("1 {word}"),
        n => {
            let sibilant = ["s", "x", "z", "ch", "sh"]
                .iter()
                .any(|e| word.ends_with(e));
            format!("{n} {word}{}", if sibilant { "es" } else { "s" })
        }
    }
}

/// Reports a fatal error: `error: <what failed>: <cause>: …` on stderr, and the same in the
/// log file if logging is set up. stderr is written directly (the log file is written by a
/// background thread that `exit` does not wait for); the log's stderr layer shows warnings
/// only, so the error appears there once.
pub fn report_error(e: &anyhow::Error) {
    eprintln!("error: {e:#}");
    tracing::error!("{e:#}");
}

/// The log file's background writer: dropping it writes what is still queued. Kept here
/// rather than in `main`, so a pass thread that ends the process (`process::exit` runs no
/// destructors) can flush the log too ([`flush_log`]).
static LOG_WRITER: Mutex<Option<WorkerGuard>> = Mutex::new(None);

/// Writes the queued log lines to [`LOG_FILE`] and ends logging to it; later events reach
/// stderr only (warnings). Call once, at the end of the process.
pub fn flush_log() {
    let writer = LOG_WRITER
        .lock()
        .unwrap_or_else(PoisonError::into_inner)
        .take();
    drop(writer);
}

/// Logs to [`LOG_FILE`] (this crate at `level`, dependencies at warn) and shows warnings
/// on stderr. [`flush_log`] at the end writes what is still queued.
pub fn init_logging(level: LevelFilter) -> Result<()> {
    let log_file = File::create(LOG_FILE).with_context(|| {
        let dir = std::env::current_dir().map_or_else(|_| ".".into(), |d| d.display().to_string());
        format!("creating the log file {LOG_FILE} in the working directory {dir}")
    })?;
    let (non_blocking, guard) = tracing_appender::non_blocking(log_file);

    let file_layer = tracing_subscriber::fmt::layer()
        .with_writer(non_blocking)
        .with_ansi(false)
        .with_target(false)
        .with_filter(
            Targets::new()
                .with_default(LevelFilter::WARN)
                .with_target(env!("CARGO_CRATE_NAME"), level),
        );

    let stderr_layer = tracing_subscriber::fmt::layer()
        .with_writer(std::io::stderr)
        .with_ansi(true)
        .with_target(false)
        // errors reach stderr through `report_error`
        .with_filter(tracing_subscriber::filter::filter_fn(|m| {
            *m.level() == tracing::Level::WARN
        }));

    tracing_subscriber::registry()
        .with(file_layer)
        .with(stderr_layer)
        .try_init()
        .context("setting up logging")?;

    *LOG_WRITER.lock().unwrap_or_else(PoisonError::into_inner) = Some(guard);
    Ok(())
}
