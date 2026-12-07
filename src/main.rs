use anyhow::Result;
use mimalloc::MiMalloc;
use tracing::{info, level_filters::LevelFilter};

use bpcsr_to_fasta::{
    convert_graphs::open_graphs,
    parameters::{Config, LogLevel},
    pipeline::{RunParams, run},
    shared::{LoggingConfig, init_logging},
};

#[global_allocator]
static GLOBAL: MiMalloc = MiMalloc;

/// Reads BPCSR files produced by ProtGraph and generates:
/// - a deduplicated `peptides.fasta`
/// - `metadata.bin`, the accession ids of each peptide
/// - `accessions.csv`, mapping accession ids to accessions
fn main() -> Result<()> {
    let config = Config::new()?;
    let _guard = init_logging(LoggingConfig {
        level: match config.cli.log_level {
            LogLevel::Info => LevelFilter::INFO,
            LogLevel::Debug => LevelFilter::DEBUG,
        },
        ..LoggingConfig::default()
    })?;
    let params = RunParams::from_cli(&config.cli);

    // several passes read the graphs several times: convert a .bpcsr once into arena
    // layout; a single pass parses it on the fly (an arena input is always used as-is)
    let graphs = open_graphs(
        &config.cli.graph_input_path,
        &params.outdir,
        params.passes > 1,
    )?;

    info!(
        "PROCESSING {} intervals in up to {} passes",
        config.intervals.len(),
        params.passes
    );
    let report = run(&params, &config.intervals, graphs)?;
    info!(
        "DONE: {} intervals in {} passes ({}), {} peptides with {} accession entries",
        report.intervals,
        report.passes,
        if report.spilled {
            "spilled"
        } else {
            "in memory"
        },
        report.output.peptides,
        report.output.accessions
    );

    Ok(())
}
