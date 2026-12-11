use anyhow::{Context, Result};
use std::fs::File;
use tracing::level_filters::LevelFilter;
use tracing_subscriber::Layer;
use tracing_subscriber::filter::Targets;
use tracing_subscriber::{layer::SubscriberExt, util::SubscriberInitExt};

#[derive(Debug, Clone)]
pub struct LoggingConfig {
    pub file_path: String,
    pub show_target: bool,
    /// level of this crate's events in the log file; dependencies log warnings only
    pub level: LevelFilter,
}

impl Default for LoggingConfig {
    fn default() -> Self {
        Self {
            file_path: "exceptions.log".to_string(),
            show_target: false,
            level: LevelFilter::INFO,
        }
    }
}

/// `n` and `word`, plural unless `n` is 1: "1 graph", "2 graphs".
pub fn count(n: impl TryInto<u64>, word: &str) -> String {
    match n.try_into().unwrap_or(u64::MAX) {
        1 => format!("1 {word}"),
        n => format!("{n} {word}s"),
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

/// Logs to `exceptions.log` (this crate at `config.level`, dependencies at warn) and shows
/// warnings on stderr.
pub fn init_logging(config: LoggingConfig) -> Result<tracing_appender::non_blocking::WorkerGuard> {
    let log_file = File::create(&config.file_path)
        .with_context(|| format!("creating log file {}", config.file_path))?;
    let (non_blocking, guard) = tracing_appender::non_blocking(log_file);

    let file_layer = tracing_subscriber::fmt::layer()
        .with_writer(non_blocking)
        .with_ansi(false)
        .with_target(config.show_target)
        .with_filter(
            Targets::new()
                .with_default(LevelFilter::WARN)
                .with_target(env!("CARGO_CRATE_NAME"), config.level),
        );

    let stderr_layer = tracing_subscriber::fmt::layer()
        .with_writer(std::io::stderr)
        .with_ansi(true)
        .with_target(config.show_target)
        // errors reach stderr through `report_error`
        .with_filter(tracing_subscriber::filter::filter_fn(|m| {
            *m.level() == tracing::Level::WARN
        }));

    tracing_subscriber::registry()
        .with(file_layer)
        .with(stderr_layer)
        .try_init()
        .context("setting up logging")?;

    Ok(guard)
}
