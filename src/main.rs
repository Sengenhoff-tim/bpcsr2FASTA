use std::process::ExitCode;

use anyhow::Result;
use mimalloc::MiMalloc;
use tracing::{info, level_filters::LevelFilter};
use tracing_appender::non_blocking::WorkerGuard;

use bpcsr_to_fasta::{
    config::{Config, LogLevel, RunParams},
    input::open_graphs,
    run,
    support::{LoggingConfig, count, init_logging, report_error},
};

#[global_allocator]
static GLOBAL: MiMalloc = MiMalloc;

/// Reads BPCSR files produced by ProtGraph and generates:
/// - a deduplicated `peptides.fasta`
/// - `metadata.bin`, the accession ids of each peptide
/// - `accessions.csv`, mapping accession ids to accessions
fn main() -> ExitCode {
    // outlives the run, so that an error is still written to the log file
    let mut log_guard = None;
    let result = try_main(&mut log_guard);
    if let Err(e) = &result {
        report_error(e);
    }
    drop(log_guard);
    if result.is_ok() {
        ExitCode::SUCCESS
    } else {
        ExitCode::FAILURE
    }
}

fn try_main(log_guard: &mut Option<WorkerGuard>) -> Result<()> {
    let config = Config::new()?;
    *log_guard = Some(init_logging(LoggingConfig {
        level: match config.cli.log_level {
            LogLevel::Info => LevelFilter::INFO,
            LogLevel::Debug => LevelFilter::DEBUG,
        },
        ..LoggingConfig::default()
    })?);
    let params = RunParams::from_cli(&config.cli);
    let p = &params.traversal;
    info!(
        "CONFIG: {} GiB memory, max {} variants, {} modifications, {} missed cleavages; \
         output to {}{}",
        config.cli.avail_memory,
        p.max_vars,
        p.max_ptms,
        p.max_cleavages,
        params.outdir.display(),
        match params.zip {
            Some(level) => format!(" (gzip level {level})"),
            None => String::new(),
        }
    );

    let graphs = open_graphs(&config.cli.graph_input_path)?;

    info!(
        "QUERIES: {} after merging, in up to {}",
        count(config.intervals.len(), "interval"),
        count(params.passes, "pass")
    );
    let report = run(&params, &config.intervals, graphs)?;
    info!(
        "DONE: {} with {} ({}, {}, {})",
        count(report.output.peptides, "peptide"),
        count(report.output.accessions, "accession id"),
        count(report.intervals, "interval"),
        count(report.passes, "pass"),
        if report.spilled {
            "partly spilled to disk"
        } else {
            "deduplicated in memory"
        },
    );

    Ok(())
}
