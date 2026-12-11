use std::path::PathBuf;

use clap::{Parser, ValueEnum};

use crate::{
    config::tuning::{
        FILE_HANDLE_PERCENT, MAX_FILE_HANDLES, MIN_FILE_HANDLES, SHARD_DEDUP_MEMORY_PERCENT,
        TABLE_MEMORY_PERCENT, WINDOWS_FILE_HANDLES,
    },
    graph::{MAX_PTMS, MAX_VARIANTS},
};

// Defaults of the arguments. clap shows them in the help as `[default: …]`, so the help
// texts don't repeat them.

/// Default of `--max_vars`, `--max_ptms` and `--max_missed_cleavages`, also used by
/// `recover_metadata` for runs without a run record.
pub const DEFAULT_LIMIT: u16 = 3;
/// gzip level with `--zip`: shrinks the output 3–4×; higher levels gain little and take
/// longer at the end of each pass.
const DEFAULT_ZIP_LEVEL: u32 = 3;
/// Peptide weight bounds in Da, also the bounds `recover_metadata` reads a `--queries` CSV
/// with.
pub const DEFAULT_LOWER_BOUND: i64 = 100;
pub const DEFAULT_UPPER_BOUND: i64 = 10000;
/// Entries per dedup bucket.
const DEFAULT_BUCKET_SIZE: u8 = 16;
/// One pass over the input unless memory forces more.
const DEFAULT_PASSES: u32 = 1;

/// Detail of `exceptions.log`.
#[derive(ValueEnum, Clone, Copy, Debug, PartialEq, Eq)]
pub enum LogLevel {
    /// What the run did: input, passes, progress, output, warnings and errors.
    Info,
    /// Also internals for tuning and debugging: sizing, table and writer stats, one line
    /// per graph.
    Debug,
}

#[derive(Parser, Debug)]
pub struct Cli {
    // i/o args
    #[arg(
        short = 'g',
        long = "graphs",
        value_name = "PATH",
        help = "Path to protein graph file (.bpcsr from ProtGraph)"
    )]
    pub graph_input_path: PathBuf,

    #[arg(
        short = 'q',
        long = "queries",
        value_name = "PATH",
        help = "Path to query CSV file. Format: 'lower,upper\\n600,700\\n...' (inclusive ranges in Da)"
    )]
    pub query_input_path: PathBuf,

    #[arg(
        short = 'o',
        long = "outdir",
        value_name = "PATH",
        help = "Output directory"
    )]
    pub outdir_path: PathBuf,

    #[arg(
        short = 'z',
        long = "zip",
        help = "Gzip the output files (as concatenated gzip members, readable by any gzip tool)"
    )]
    pub zip: bool,

    #[arg(
        long = "zip_level",
        value_name = "0-9",
        default_value_t = DEFAULT_ZIP_LEVEL,
        value_parser = clap::value_parser!(u32).range(0..=9),
        help = "gzip level with --zip. The default shrinks the output 3-4x; higher levels compress more but take longer at the end of each pass."
    )]
    pub zip_level: u32,

    // functional arguments
    #[arg(
        short = 'v',
        long = "max_vars",
        value_name = "U16",
        default_value_t = DEFAULT_LIMIT,
        value_parser = clap::value_parser!(u16).range(0..=MAX_VARIANTS as i64),
        help = format!("Maximum variants per peptide (protgraph VC), at most {MAX_VARIANTS}.")
    )]
    pub max_vars: u16,

    #[arg(
        long = "max_ptms",
        value_name = "U16",
        default_value_t = DEFAULT_LIMIT,
        value_parser = clap::value_parser!(u16).range(0..=MAX_PTMS as i64),
        help = format!("Maximum variable modifications per peptide (VARMOD qualifiers of graphs built with protgraph -vm), at most {MAX_PTMS}. Set it to the search engine's maximum of variable modifications.")
    )]
    pub max_ptms: u16,

    #[arg(
        short = 'c',
        long = "max_missed_cleavages",
        value_name = "U16",
        default_value_t = DEFAULT_LIMIT,
        help = "Maximum missed cleavages per peptide."
    )]
    pub max_cleavages: u16,

    #[arg(
        short = 'l',
        long = "lower_bound",
        value_name = "I64",
        default_value_t = DEFAULT_LOWER_BOUND,
        help = "Global minimum peptide weight in Da."
    )]
    pub lower_bound: i64,

    #[arg(
        short = 'u',
        long = "upper_bound",
        value_name = "I64",
        default_value_t = DEFAULT_UPPER_BOUND,
        help = "Global maximum peptide weight in Da."
    )]
    pub upper_bound: i64,

    #[arg(
        long = "bucket_size",
        value_name = "U8",
        default_value_t = DEFAULT_BUCKET_SIZE,
        value_parser = clap::value_parser!(u8).range(1..),
        help = "Entries per bucket of the in-memory dedup tables. Larger buckets evict less once the tables fill up; a lookup scans the bucket's 16-bit tags."
    )]
    pub bucket_size: u8,

    #[arg(
        short = 'p',
        long = "passes",
        value_name = "U32",
        default_value_t = DEFAULT_PASSES,
        value_parser = clap::value_parser!(u32).range(1..),
        help = "Split the query intervals into this many groups of roughly equal total width and traverse all graphs once per group. Less memory per pass, but the .bpcsr is read and parsed once per pass."
    )]
    pub passes: u32,

    #[arg(
        long = "log_level",
        value_enum,
        default_value_t = LogLevel::Info,
        help = "Detail of exceptions.log: 'info' logs what the run did (input, passes, progress, output, warnings); 'debug' adds internals (table sizing, per-writer stats, one line per graph)."
    )]
    pub log_level: LogLevel,

    // memory/processing constraints
    #[arg(
        long = "avail_processors",
        value_name = "U64",
        value_parser = clap::value_parser!(u64).range(1..),
        help = "Number of worker threads. Defaults to the processors this process may use (CPU affinity and cgroup quota respected)."
    )]
    pub avail_processors: Option<u64>,

    #[arg(
        long = "avail_memory",
        value_name = "U64",
        help = format!("Available memory in GB. During traversal {TABLE_MEMORY_PERCENT}% is used for the in-memory dedup tables (results that do not fit are spilled to disk), {SHARD_DEDUP_MEMORY_PERCENT}% for the final dedup of spilled files.")
    )]
    pub avail_memory: usize,

    #[arg(
        long = "max_file_handles",
        value_name = "U32",
        help = format!("Maximum number of spill files open at once during traversal, over all writers. Defaults to {FILE_HANDLE_PERCENT}% of RLIMIT_NOFILE, clamped between {MIN_FILE_HANDLES} and {MAX_FILE_HANDLES} (Windows: {WINDOWS_FILE_HANDLES}).")
    )]
    pub max_handles: Option<u32>,
}
