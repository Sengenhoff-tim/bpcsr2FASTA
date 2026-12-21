//! The command line.

use std::path::PathBuf;

use clap::{Parser, ValueEnum};
use tracing::level_filters::LevelFilter;

use crate::{
    config::defaults::{
        DEFAULT_BATCH_KIB, DEFAULT_BUCKET_SIZE, DEFAULT_LIMIT, DEFAULT_LOWER_BOUND, DEFAULT_PASSES,
        DEFAULT_UPPER_BOUND, DEFAULT_ZIP_LEVEL, FILE_HANDLE_PERCENT, MAX_BATCH_KIB,
        MAX_FILE_HANDLES, MIN_BATCH_KIB, MIN_FILE_HANDLES, SHARD_DEDUP_MEMORY_PERCENT,
        SHARDS_PER_WRITER, SPILL_BUFFER_BYTES, WINDOWS_FILE_HANDLES, WRITERS_PER_THREAD,
    },
    graph::{MAX_PTMS, MAX_VARIANTS},
    model::MAX_DA,
};

/// Detail of `exceptions.log`.
#[derive(ValueEnum, Clone, Copy, Debug, PartialEq, Eq)]
pub enum LogLevel {
    /// What the run did: input, passes, progress, output, warnings and errors.
    Info,
    /// Also internals for tuning and debugging: sizing, table and writer stats, one line
    /// per graph.
    Debug,
}

impl LogLevel {
    /// The level of this crate's events in the log file.
    pub fn filter(self) -> LevelFilter {
        match self {
            LogLevel::Info => LevelFilter::INFO,
            LogLevel::Debug => LevelFilter::DEBUG,
        }
    }
}

// Help texts are doc comments; `help = format!(…)` only where they show a constant.
// clap takes the struct's own doc comment as the about text, so it is set explicitly.
#[derive(Parser, Debug)]
#[command(
    about = "Finds the peptides of ProtGraph protein graphs (.bpcsr) in given mass ranges, \
             deduplicates them and writes them as FASTA"
)]
pub struct Cli {
    // ---- input and output ----
    /// Path to protein graph file (.bpcsr from ProtGraph), plain or gzipped
    #[arg(short = 'g', long = "graphs", value_name = "PATH")]
    pub graphs: PathBuf,

    /// Path to query CSV file, strict: the header 'lower,upper', then one inclusive range in
    /// Da per line ('600,700'), both masses finite and not negative
    #[arg(short = 'q', long = "queries", value_name = "PATH")]
    pub queries: PathBuf,

    /// Output directory
    #[arg(short = 'o', long = "outdir", value_name = "PATH")]
    pub outdir: PathBuf,

    /// Write the output files plain instead of gzipped (concatenated gzip members, readable
    /// by any gzip tool): 3-4x larger, and on a slow disk the writers wait for it at the end
    /// of each pass (gzip was 75 s faster on 42 GB of output).
    #[arg(long = "no_zip")]
    pub no_zip: bool,

    /// gzip level of the output files (without --no_zip). The default shrinks the output
    /// 3-4x; higher levels compress more but take longer at the end of each pass.
    #[arg(
        long = "zip_level",
        value_name = "0-9",
        default_value_t = DEFAULT_ZIP_LEVEL,
        value_parser = clap::value_parser!(u32).range(0..=9)
    )]
    pub zip_level: u32,

    // ---- which peptides ----
    #[arg(
        short = 'v',
        long = "max_variants",
        value_name = "N",
        default_value_t = DEFAULT_LIMIT,
        value_parser = clap::value_parser!(u16).range(0..=MAX_VARIANTS as i64),
        help = format!("Maximum variants per peptide (protgraph VC), at most {MAX_VARIANTS}.")
    )]
    pub max_variants: u16,

    #[arg(
        long = "max_ptms",
        value_name = "N",
        default_value_t = DEFAULT_LIMIT,
        value_parser = clap::value_parser!(u16).range(0..=MAX_PTMS as i64),
        help = format!("Maximum variable modifications per peptide (VARMOD qualifiers of graphs built with protgraph -vm), at most {MAX_PTMS}. Set it to the search engine's maximum of variable modifications.")
    )]
    pub max_ptms: u16,

    /// Maximum missed cleavages per peptide.
    #[arg(
        short = 'c',
        long = "max_missed_cleavages",
        value_name = "N",
        default_value_t = DEFAULT_LIMIT
    )]
    pub max_missed_cleavages: u16,

    /// Global minimum peptide mass in Da (inclusive), at least 0. Query ranges are cut to
    /// the global bounds; ranges wholly outside them are left out with a warning, and a
    /// run with none left fails.
    #[arg(
        short = 'l',
        long = "lower_bound",
        value_name = "DA",
        default_value_t = DEFAULT_LOWER_BOUND,
        value_parser = clap::value_parser!(i64).range(0..=MAX_DA)
    )]
    pub lower_bound: i64,

    /// Global maximum peptide mass in Da (inclusive); see --lower_bound.
    #[arg(
        short = 'u',
        long = "upper_bound",
        value_name = "DA",
        default_value_t = DEFAULT_UPPER_BOUND,
        value_parser = clap::value_parser!(i64).range(0..=MAX_DA)
    )]
    pub upper_bound: i64,

    // ---- how the run works ----
    /// Entries per bucket of the in-memory dedup tables. Larger buckets evict less once the
    /// tables fill up; a lookup scans the bucket's 16-bit tags.
    #[arg(
        long = "bucket_size",
        value_name = "1-255",
        default_value_t = DEFAULT_BUCKET_SIZE,
        value_parser = clap::value_parser!(u8).range(1..)
    )]
    pub bucket_size: u8,

    /// Size of a worker → writer batch buffer, in KiB. A tuning knob, hidden from --help:
    /// smaller batches cost traversal time (16 KiB was ~17% slower than 256 KiB), and the
    /// batch pool holds 2·threads² + 2·threads of them.
    #[arg(
        long = "batch_kib",
        value_name = "KiB",
        default_value_t = DEFAULT_BATCH_KIB,
        value_parser = clap::value_parser!(u32).range(MIN_BATCH_KIB as i64..=MAX_BATCH_KIB as i64),
        hide = true
    )]
    pub batch_kib: u32,

    /// Divide the sequences into this many passes over all graphs (by sequence hash, so
    /// dedup stays exact). Each pass repeats the whole search and keeps its share, so less
    /// is spilled to disk. Only useful for runs that spill a lot: 2-4 passes cut the
    /// temporary disk space and can be slightly faster; more only add searches.
    #[arg(
        short = 'p',
        long = "passes",
        value_name = "N",
        default_value_t = DEFAULT_PASSES,
        value_parser = clap::value_parser!(u32).range(1..)
    )]
    pub passes: u32,

    /// With --passes > 1, the graphs parsed in the first pass are kept in memory, so later
    /// passes don't read and parse the .bpcsr again. Their memory (about the size of the
    /// decompressed input) is taken from the dedup tables' share of --memory; this flag
    /// leaves it to the tables, and every pass reads the input.
    #[arg(long = "no_keep_graphs")]
    pub no_keep_graphs: bool,

    /// Detail of exceptions.log: 'info' logs what the run did (input, passes, progress,
    /// output, warnings); 'debug' adds internals (table sizing, per-writer stats, one line
    /// per graph).
    #[arg(long = "log_level", value_enum, default_value_t = LogLevel::Info)]
    pub log_level: LogLevel,

    // ---- resources ----
    /// Number of worker threads. Defaults to the processors this process may use (CPU
    /// affinity and cgroup quota respected).
    #[arg(
        long = "threads",
        value_name = "N",
        value_parser = clap::value_parser!(u64).range(1..)
    )]
    pub threads: Option<u64>,

    #[arg(
        long = "memory",
        value_name = "GIB",
        value_parser = clap::builder::RangedU64ValueParser::<usize>::new().range(1..),
        help = format!("Memory the run may use, in GiB. During traversal the in-memory dedup tables get what the batch buffers between the threads (growing with threads²), the spill and output buffers and a headroom leave, typically ~95% (results that do not fit are spilled to disk); the final dedup of spilled files uses {SHARD_DEDUP_MEMORY_PERCENT}%. The log's MEMORY line shows the split. Too many --threads for it is an error (detected threads are lowered).")
    )]
    pub memory: usize,

    #[arg(
        long = "max_file_handles",
        value_name = "N",
        help = format!("Spill files open at once during traversal, over all writers ({WRITERS_PER_THREAD} per thread). Defaults to {SHARDS_PER_WRITER} per writer, fewer if {FILE_HANDLE_PERCENT}% of RLIMIT_NOFILE (clamped between {MIN_FILE_HANDLES} and {MAX_FILE_HANDLES}; Windows: {WINDOWS_FILE_HANDLES}) is lower ({} KiB buffer per file). Spill files too large to merge in memory are split at the end, so more files only save that step.", SPILL_BUFFER_BYTES >> 10)
    )]
    pub max_file_handles: Option<u32>,
}
