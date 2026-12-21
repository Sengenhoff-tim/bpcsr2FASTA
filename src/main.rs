use std::process::ExitCode;

use anyhow::Result;
use clap::Parser;
use mimalloc::MiMalloc;
use tracing::{info, warn};
use tracing_appender::non_blocking::WorkerGuard;

use bpcsr_to_fasta::{
    config::{Cli, Config, RunParams},
    input::open_graphs,
    run,
    support::{count, init_logging, report_error},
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
    // bad command lines end here with exit code 2, before a log file exists
    let cli = Cli::parse();
    *log_guard = Some(init_logging(cli.log_level.filter())?);
    let config = Config::load(cli)?;
    let params = RunParams::from_cli(&config.cli)?;
    let limits = &params.traversal.limits;
    info!(
        "CONFIG: {} GiB memory, max {} variants, {} modifications, {} missed cleavages; \
         output to {}{}",
        config.cli.memory,
        limits.variants,
        limits.ptms,
        limits.missed_cleavages,
        params.outdir.display(),
        match params.zip {
            Some(level) => format!(" (gzip level {level})"),
            None => String::new(),
        }
    );

    if config.outside_bounds > 0 {
        warn!(
            "QUERIES: {} wholly outside the global bounds {}..{} Da, left out",
            count(config.outside_bounds, "range"),
            config.cli.lower_bound,
            config.cli.upper_bound
        );
    }

    let graphs = open_graphs(&config.cli.graphs)?;

    info!(
        "QUERIES: {} after merging, in {}",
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
    if report.output.peptides == 0 {
        warn!("DONE: no peptide of the input falls into the query ranges; the output is empty");
    }

    Ok(())
}
