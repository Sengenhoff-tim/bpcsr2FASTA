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

pub fn init_logging(config: LoggingConfig) -> Result<tracing_appender::non_blocking::WorkerGuard> {
    let log_file = File::create(&config.file_path)
        .with_context(|| format!("failed to create log file '{}'", config.file_path))?;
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
        .with_filter(tracing_subscriber::filter::LevelFilter::WARN);

    tracing_subscriber::registry()
        .with(file_layer)
        .with(stderr_layer)
        .try_init()
        .context("failed to initialize tracing subscriber")?;

    Ok(guard)
}
