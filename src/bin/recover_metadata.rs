//! Recovers how selected output peptides were built, from a run's output directory and the
//! input `.bpcsr` it indexed (`graphs.idx`). Writes one CSV row per path that spells the
//! peptide in one of its graphs:
//!
//! `ID,ACC,SPOS,EPOS,MSSCLVG,VARS,PTMS,MASS,EMITTED,QUALIFIERS`
//!
//! - `ID`: header id `s` of `>pg|s:c`
//! - `ACC`: accession of the isoform the path runs through
//! - `SPOS`, `EPOS`: first and last residue position (isoform position if set; a variant
//!   node takes the location of the feature on its in-edge; `?` unknown)
//! - `MSSCLVG`, `VARS`: missed cleavages and variant count, as the run counts them
//! - `PTMS`: variable modifications (`VARMOD` qualifiers, protgraph `-vm`)
//! - `MASS`: Da
//! - `EMITTED`: whether the run would emit this path (within its `--max_variants`, `--max_ptms`
//!   and `--max_missed_cleavages`, mass in a query). The run's limits and merged queries
//!   come from its `run_params.txt`; the flags below override them. Empty for older runs
//!   without that file unless `--queries` is given.
//! - `QUALIFIERS`: the path's non-empty edge qualifiers, `|`-separated, in path order

use std::{
    collections::BTreeSet,
    fs,
    io::{self, Write},
    path::PathBuf,
};

use anyhow::{Context, Result, bail};
use clap::Parser;

use bpcsr2fasta::{
    config::{
        defaults::{DEFAULT_LIMIT, DEFAULT_LOWER_BOUND, DEFAULT_UPPER_BOUND},
        read_query_csv,
    },
    graph::PathLimits,
    model::{Interval, MAX_DA, merge_intervals},
    output::RunRecord,
    recover::{EmitRules, recover},
    support::count,
};

#[derive(Parser)]
#[command(
    name = "recover_metadata",
    version = bpcsr2fasta::VERSION,
    about = "Recovers how output peptides of bpcsr2fasta were built"
)]
struct Args {
    /// Output directory of the run (peptides.fasta, metadata.bin, accessions.csv, graphs.idx,
    /// plain or gzipped).
    #[arg(long = "outdir", value_name = "PATH")]
    outdir: PathBuf,

    /// Peptide ids, comma separated: the s of the FASTA header >pg|s:c.
    #[arg(long = "ids", value_delimiter = ',', value_name = "ID,...")]
    ids: Vec<u64>,

    /// File with more peptide ids, one per line.
    #[arg(long = "ids_file", value_name = "PATH")]
    ids_file: Option<PathBuf>,

    /// The run's .bpcsr, if it moved since the run (default: the path in graphs.idx). It
    /// must be the same file: a changed one is refused.
    #[arg(long = "graphs", value_name = "PATH")]
    graphs: Option<PathBuf>,

    /// Query CSV for EMITTED instead of the run's merged queries (run_params.txt), in the
    /// format of bpcsr2fasta --queries.
    #[arg(long = "queries", value_name = "PATH")]
    queries: Option<PathBuf>,

    #[arg(
        long = "max_variants", value_name = "N",
        help = format!("--max_variants for EMITTED (default: the run's, else {DEFAULT_LIMIT}).")
    )]
    max_variants: Option<u16>,

    #[arg(
        long = "max_ptms", value_name = "N",
        help = format!("--max_ptms for EMITTED (default: the run's, else {DEFAULT_LIMIT}).")
    )]
    max_ptms: Option<u16>,

    #[arg(
        long = "max_missed_cleavages", value_name = "N",
        help = format!("--max_missed_cleavages for EMITTED (default: the run's, else {DEFAULT_LIMIT}).")
    )]
    max_missed_cleavages: Option<u16>,

    /// Global minimum mass in Da for the --queries CSV, as in bpcsr2fasta.
    #[arg(
        long = "lower_bound",
        value_name = "DA",
        default_value_t = DEFAULT_LOWER_BOUND,
        value_parser = clap::value_parser!(i64).range(0..=MAX_DA)
    )]
    lower_bound: i64,

    /// Global maximum mass in Da for the --queries CSV, as in bpcsr2fasta.
    #[arg(
        long = "upper_bound",
        value_name = "DA",
        default_value_t = DEFAULT_UPPER_BOUND,
        value_parser = clap::value_parser!(i64).range(0..=MAX_DA)
    )]
    upper_bound: i64,

    /// Write the CSV here instead of stdout.
    #[arg(long = "output", value_name = "PATH")]
    output: Option<PathBuf>,
}

fn main() -> std::process::ExitCode {
    match try_main() {
        Ok(()) => std::process::ExitCode::SUCCESS,
        Err(e) => {
            eprintln!("error: {e:#}");
            std::process::ExitCode::FAILURE
        }
    }
}

fn try_main() -> Result<()> {
    let args = Args::parse();

    let mut ids: BTreeSet<u64> = args.ids.iter().copied().collect();
    if let Some(path) = &args.ids_file {
        let text =
            fs::read_to_string(path).with_context(|| format!("reading {}", path.display()))?;
        for line in text.lines().map(str::trim).filter(|l| !l.is_empty()) {
            ids.insert(
                line.parse()
                    .with_context(|| format!("{}: {line:?} is not a peptide id", path.display()))?,
            );
        }
    }
    if ids.is_empty() {
        bail!("no peptide ids given (--ids or --ids_file)");
    }

    let record = RunRecord::read(&args.outdir)?;
    let intervals: Option<Box<[Interval]>> = match (&args.queries, &record) {
        (Some(q), _) => {
            let queries = read_query_csv(q, args.lower_bound, args.upper_bound)?;
            if queries.outside > 0 {
                eprintln!(
                    "warning: {} of {} wholly outside the global bounds {}..{} Da, left out",
                    count(queries.outside, "query range"),
                    q.display(),
                    args.lower_bound,
                    args.upper_bound
                );
            }
            Some(merge_intervals(queries.intervals))
        }
        (None, Some(r)) => Some(r.intervals.clone().into_boxed_slice()),
        (None, None) => None,
    };
    // a flag, else the run's value, else the run default
    let run_limits = record.as_ref().map(|r| r.limits);
    let limit = |flag: Option<u16>, of_run: fn(PathLimits) -> u16| {
        flag.or(run_limits.map(of_run)).unwrap_or(DEFAULT_LIMIT)
    };
    let rules = intervals.as_deref().map(|intervals| EmitRules {
        limits: PathLimits {
            variants: limit(args.max_variants, |l| l.variants),
            ptms: limit(args.max_ptms, |l| l.ptms),
            missed_cleavages: limit(args.max_missed_cleavages, |l| l.missed_cleavages),
        },
        intervals,
    });

    let recovery = recover(&args.outdir, &ids, args.graphs.as_deref())?;

    let sink: Box<dyn Write> = match &args.output {
        Some(path) => Box::new(
            fs::File::create(path).with_context(|| format!("creating {}", path.display()))?,
        ),
        None => Box::new(io::stdout().lock()),
    };
    recovery.write_csv(sink, rules.as_ref())?;

    if !recovery.unexplained.is_empty() {
        bail!(
            "no path spells the peptides {:?} in their graphs",
            recovery.unexplained
        );
    }
    Ok(())
}
