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
//! - `EMITTED`: whether the run would emit this path (within its `--max_vars`, `--max_ptms`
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

use bpcsr_to_fasta::{
    config::read_query_csv,
    model::{Interval, IntervalVecExt, WEIGHT_FACTOR},
    output::RunRecord,
    recover::{Limits, recover},
};

#[derive(Parser)]
#[command(about = "Recovers how output peptides of bpcsr_to_fasta were built")]
struct Args {
    /// Output directory of the run (peptides.fasta, metadata.bin, accessions.csv, graphs.idx)
    #[arg(short = 'o', long = "outdir", value_name = "PATH")]
    outdir: PathBuf,

    /// Peptide ids: the s of the fasta header >pg|s:c, comma separated
    #[arg(long = "ids", value_delimiter = ',', value_name = "ID,...")]
    ids: Vec<u64>,

    /// File with more peptide ids, one per line
    #[arg(long = "ids_file", value_name = "PATH")]
    ids_file: Option<PathBuf>,

    /// The run's .bpcsr, if it moved since the run (default: the path in graphs.idx)
    #[arg(short = 'g', long = "graphs", value_name = "PATH")]
    graphs: Option<PathBuf>,

    /// Query CSV for EMITTED, instead of the run's merged queries (run_params.txt)
    #[arg(short = 'q', long = "queries", value_name = "PATH")]
    queries: Option<PathBuf>,

    /// --max_vars for EMITTED (default: the run's, else 3)
    #[arg(short = 'v', long = "max_vars")]
    max_vars: Option<u32>,

    /// --max_ptms for EMITTED (default: the run's, else 3)
    #[arg(long = "max_ptms")]
    max_ptms: Option<u32>,

    /// --max_missed_cleavages for EMITTED (default: the run's, else 3)
    #[arg(short = 'c', long = "max_missed_cleavages")]
    max_missed_cleavages: Option<u32>,

    /// --lower_bound in Da for the --queries CSV
    #[arg(short = 'l', long = "lower_bound", default_value_t = 100)]
    lower_bound: i64,

    /// --upper_bound in Da for the --queries CSV
    #[arg(short = 'u', long = "upper_bound", default_value_t = 10000)]
    upper_bound: i64,

    /// Write the CSV here instead of stdout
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
            Some(read_query_csv(q, args.lower_bound, args.upper_bound)?.merge_and_sort()?)
        }
        (None, Some(r)) => Some(r.intervals.clone().into_boxed_slice()),
        (None, None) => None,
    };
    // a flag, else the run's value, else the run default
    let limit = |flag: Option<u32>, of_run: fn(&RunRecord) -> u32| {
        flag.or(record.as_ref().map(of_run)).unwrap_or(3)
    };
    let limits = intervals.as_deref().map(|intervals| Limits {
        max_vars: limit(args.max_vars, |r| r.max_vars),
        max_ptms: limit(args.max_ptms, |r| r.max_ptms),
        max_missed_cleavages: limit(args.max_missed_cleavages, |r| r.max_missed_cleavages),
        intervals,
    });

    let recovery = recover(&args.outdir, &ids, args.graphs.as_deref())?;

    let sink: Box<dyn Write> = match &args.output {
        Some(path) => Box::new(
            fs::File::create(path).with_context(|| format!("creating {}", path.display()))?,
        ),
        None => Box::new(io::stdout().lock()),
    };
    let mut csv = csv::Writer::from_writer(sink);
    csv.write_record([
        "ID",
        "ACC",
        "SPOS",
        "EPOS",
        "MSSCLVG",
        "VARS",
        "PTMS",
        "MASS",
        "EMITTED",
        "QUALIFIERS",
    ])?;
    let pos = |p: Option<u32>| p.map_or("?".to_string(), |p| p.to_string());
    for row in &recovery.rows {
        let c = &row.construction;
        csv.write_record([
            row.peptide.to_string(),
            c.accession.clone(),
            pos(c.start),
            pos(c.end),
            c.missed_cleavages.to_string(),
            c.variants.to_string(),
            c.ptms.to_string(),
            format!("{}.{:09}", c.mass / WEIGHT_FACTOR, c.mass % WEIGHT_FACTOR),
            limits
                .as_ref()
                .map_or(String::new(), |l| c.emitted(l).to_string()),
            c.qualifiers.join("|"),
        ])?;
    }
    csv.flush()?;

    if !recovery.unexplained.is_empty() {
        bail!(
            "no path spells the peptides {:?} in their graphs",
            recovery.unexplained
        );
    }
    Ok(())
}
