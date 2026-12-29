use std::process::ExitCode;

use anyhow::Result;
use clap::Parser;
use mimalloc::MiMalloc;
use tracing::{info, warn};

use bpcsr_to_fasta::{
    config::{Cli, Config, RunParams},
    input::open_graphs,
    run,
    support::{count, flush_log, init_logging, report_error},
};

#[global_allocator]
static GLOBAL: MiMalloc = MiMalloc;

/// Reads BPCSR files produced by ProtGraph and generates:
/// - a deduplicated `peptides.fasta`
/// - `metadata.bin`, the accession ids of each peptide
/// - `accessions.csv`, mapping accession ids to accessions
fn main() -> ExitCode {
    let result = try_main();
    if let Err(e) = &result {
        report_error(e);
    }
    // after the error, so it is written to the log file too
    flush_log();
    if result.is_ok() {
        ExitCode::SUCCESS
    } else {
        ExitCode::FAILURE
    }
}

fn try_main() -> Result<()> {
    // bad command lines end here with exit code 2, before a log file exists
    let cli = Cli::parse();
    init_logging(cli.log_level.filter())?;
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
