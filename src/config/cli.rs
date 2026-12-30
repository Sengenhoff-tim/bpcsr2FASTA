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

// Help texts: what the value is (with its unit and range), then what changing it does.
// They are doc comments, `help = format!(…)` only where they show a constant; clap adds the
// default. clap takes the struct's own doc comment as the about text, so it is set
// explicitly. Long flags only: they say what they set, in scripts too.
#[derive(Parser, Debug)]
#[command(
    version = crate::VERSION,
    about = "Finds the peptides of ProtGraph protein graphs (.bpcsr) in given mass ranges, \
             deduplicates them and writes them as FASTA"
)]
pub struct Cli {
    // ---- input and output ----
    /// Protein graph file from ProtGraph (.bpcsr), plain or gzipped (detected by content).
    #[arg(long = "graphs", value_name = "PATH")]
    pub graphs: PathBuf,

    /// Query mass ranges, as CSV: the header 'lower,upper', then one inclusive range in Da
    /// per line (e.g. '600,700'), both masses finite and not negative. Anything else is an
    /// error.
    #[arg(long = "queries", value_name = "PATH")]
    pub queries: PathBuf,

    /// Output directory: peptides.fasta, metadata.bin and accessions.csv (gzipped unless
    /// --no_zip), graphs.idx and run_params.txt. The run works in .incomplete/ inside it and
    /// moves its files in only when it succeeds; a second run into the same directory is
    /// refused while one is running.
    #[arg(long = "outdir", value_name = "PATH")]
    pub outdir: PathBuf,

    /// Write the output files plain instead of gzipped. Plain files are 3-4x larger, and on
    /// a slow disk writing them takes longer than compressing them (gzip was 75 s faster on
    /// 42 GB of output).
    #[arg(long = "no_zip")]
    pub no_zip: bool,

    /// gzip level of the output files, 0-9 (ignored with --no_zip). Higher levels compress
    /// a little more and take longer at the end of each pass.
    #[arg(
        long = "zip_level",
        value_name = "0-9",
        default_value_t = DEFAULT_ZIP_LEVEL,
        value_parser = clap::value_parser!(u32).range(0..=9)
    )]
    pub zip_level: u32,

    // ---- peptide filters ----
    #[arg(
        long = "max_variants",
        value_name = "N",
        default_value_t = DEFAULT_LIMIT,
        value_parser = clap::value_parser!(u16).range(0..=MAX_VARIANTS as i64),
        help = format!("Maximum sequence variants per peptide (protgraph VC), 0-{MAX_VARIANTS}. Raising it multiplies the peptides found.")
    )]
    pub max_variants: u16,

    #[arg(
        long = "max_ptms",
        value_name = "N",
        default_value_t = DEFAULT_LIMIT,
        value_parser = clap::value_parser!(u16).range(0..=MAX_PTMS as i64),
        help = format!("Maximum variable modifications per peptide (VARMOD qualifiers of graphs built with protgraph -vm), 0-{MAX_PTMS}. Raising it multiplies the peptides found.")
    )]
    pub max_ptms: u16,

    /// Maximum missed cleavages per peptide: cleavage sites inside it that the enzyme
    /// skipped. With full digestion it limits the peptide length.
    #[arg(
        long = "max_missed_cleavages",
        value_name = "N",
        default_value_t = DEFAULT_LIMIT
    )]
    pub max_missed_cleavages: u16,

    #[arg(
        long = "lower_bound",
        value_name = "DA",
        default_value_t = DEFAULT_LOWER_BOUND,
        value_parser = clap::value_parser!(i64).range(0..=MAX_DA),
        help = format!("Global minimum peptide mass in Da, inclusive, 0-{MAX_DA}. Query ranges are cut to the global bounds; ranges wholly outside them are left out with a warning, and a run with none left fails.")
    )]
    pub lower_bound: i64,

    #[arg(
        long = "upper_bound",
        value_name = "DA",
        default_value_t = DEFAULT_UPPER_BOUND,
        value_parser = clap::value_parser!(i64).range(0..=MAX_DA),
        help = format!("Global maximum peptide mass in Da, inclusive, 0-{MAX_DA}; see --lower_bound.")
    )]
    pub upper_bound: i64,

    // ---- how the run works ----
    /// Entries per bucket of the in-memory dedup tables, 1-255. A tuning knob, hidden from
    /// --help: larger buckets evict less to disk once the tables are full; each lookup scans
    /// more of the bucket's 16-bit tags. Larger tables gained nothing on the production input.
    #[arg(
        long = "bucket_size",
        value_name = "1-255",
        default_value_t = DEFAULT_BUCKET_SIZE,
        value_parser = clap::value_parser!(u8).range(1..),
        hide = true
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

    /// Passes over all graphs, at least 1. The sequences are split between the passes by
    /// hash (so the dedup stays exact); each pass repeats the whole search and keeps only
    /// its share, so less is spilled to disk. Only worth it for runs that spill a lot: 2-4
    /// passes cut the temporary disk space and can be slightly faster; more only add
    /// searches.
    #[arg(
        long = "passes",
        value_name = "N",
        default_value_t = DEFAULT_PASSES,
        value_parser = clap::value_parser!(u32).range(1..)
    )]
    pub passes: u32,

    /// With --passes > 1, read and parse the input again in every pass instead of keeping
    /// the graphs of the first pass in memory. Keeping them costs about the size of the
    /// decompressed input, taken from the dedup tables.
    #[arg(long = "no_keep_graphs")]
    pub no_keep_graphs: bool,

    /// Detail of exceptions.log (in the working directory): 'info' logs what the run did
    /// (input, passes, progress, output, warnings); 'debug' adds internals (memory and table
    /// sizing, per-writer stats, one line per graph).
    #[arg(long = "log_level", value_enum, default_value_t = LogLevel::Info)]
    pub log_level: LogLevel,

    // ---- resources ----
    #[arg(
        long = "threads",
        value_name = "N",
        value_parser = clap::value_parser!(u64).range(1..),
        help = format!("Worker threads, at least 1; each comes with {WRITERS_PER_THREAD} writer threads. Defaults to the processors this process may use (CPU affinity and cgroup quota respected). The batch buffers between workers and writers grow with threads², so --memory limits how many fit.")
    )]
    pub threads: Option<u64>,

    #[arg(
        long = "memory",
        value_name = "GIB",
        value_parser = clap::builder::RangedU64ValueParser::<usize>::new().range(1..),
        help = format!("Memory the run may use, in GiB, at least 1. The in-memory dedup tables get what the batch buffers (growing with threads²), the spill and output buffers and a headroom leave, typically ~95%; peptides that do not fit are spilled to disk and deduplicated at the end with {SHARD_DEDUP_MEMORY_PERCENT}% of it. The log's MEMORY line shows the split. Too many --threads for it is an error; a detected thread count is lowered.")
    )]
    pub memory: usize,

    #[arg(
        long = "max_file_handles",
        value_name = "N",
        help = format!("Spill files open at once during traversal, over all writers ({WRITERS_PER_THREAD} per thread), each with a {} KiB buffer. Defaults to {SHARDS_PER_WRITER} per writer, or fewer if {FILE_HANDLE_PERCENT}% of the open-file limit (RLIMIT_NOFILE, clamped to {MIN_FILE_HANDLES}-{MAX_FILE_HANDLES}; Windows: {WINDOWS_FILE_HANDLES}) is lower. Spill files too large to merge in memory are split at the end, so more files only save that step.", SPILL_BUFFER_BYTES >> 10)
    )]
    pub max_file_handles: Option<u32>,
}
