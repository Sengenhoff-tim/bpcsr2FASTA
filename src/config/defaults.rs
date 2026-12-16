//! Every built-in value of a run, in two groups:
//!
//! 1. **Argument defaults**: what a run uses unless a flag says otherwise. clap prints them
//!    in the help as `[default: …]`.
//! 2. **Internal values**: the pipeline's plumbing that a user cannot reasonably choose from
//!    outside. Each says what it controls and why it has this value; "chosen, not measured"
//!    marks the candidates for tuning, with what would justify a change.
//!
//! Not here:
//! - system-dependent values are detected at runtime (processors, file handles);
//! - file formats and names live in their format module, encodings next to the code that
//!   encodes and decodes them.

use std::time::Duration;

// ==== argument defaults ====

/// Default of `--max_variants`, `--max_ptms` and `--max_missed_cleavages`, also used by
/// `recover_metadata` for runs without a run record.
pub const DEFAULT_LIMIT: u16 = 3;
/// gzip level with `--zip`: shrinks the output 3–4×; higher levels gain little and take
/// longer at the end of each pass.
pub const DEFAULT_ZIP_LEVEL: u32 = 3;
/// Peptide weight bounds in Da, also the bounds `recover_metadata` reads a `--queries` CSV
/// with.
pub const DEFAULT_LOWER_BOUND: i64 = 100;
pub const DEFAULT_UPPER_BOUND: i64 = 10000;
/// Entries per dedup bucket.
pub const DEFAULT_BUCKET_SIZE: u8 = 16;
/// One pass over the input unless memory forces more.
pub const DEFAULT_PASSES: u32 = 1;

// ==== internal values ====

/// Bytes per GiB, the unit of `--memory`.
pub const GIB: u64 = 1 << 30;

// ---- memory shares of `--memory` ----

/// Share for the dedup tables during traversal. The rest is headroom for the worker
/// batches, graphs in flight, spill encoders and allocator overhead. Production runs at
/// 110 GB stayed below the limit with it; chosen, not measured further.
pub const TABLE_MEMORY_PERCENT: u64 = 80;
/// Upper bound for the worker batch buffers during traversal. The pool grows with
/// threads², so this only caps it on many threads (see `MIN/MAX_BATCH_BYTES`).
pub const BATCH_MEMORY_PERCENT: u64 = 5;
/// Share for the final dedup of the spilled shards once the tables are freed. Chosen, not
/// measured: leaves room for the output buffers and allocator overhead.
pub const SHARD_DEDUP_MEMORY_PERCENT: u64 = 70;
/// Memory of the graphs kept between passes (`--no_keep_graphs` off) per byte of plain
/// input, in percent. Measured 101–110% (laid-out arenas vs file size); the margin keeps
/// the reservation from running out on ordinary inputs (if it does, the graphs are dropped
/// and every pass reads the input).
pub const KEPT_GRAPHS_PERCENT: u64 = 115;
/// Assumed ratio of decompressed to compressed size of a gzipped `.bpcsr`, to reserve
/// memory for its kept graphs before reading it. Chosen, not measured; the run-time cap
/// covers a wrong guess.
pub const GZIP_RATIO_ESTIMATE: u64 = 4;
/// Share of a table's budget used for its fixed slot array; the rest is the heap for
/// entries that outgrow their slot. Few do: 1.3% of the test6 sequences (> 38 residues, or
/// lists of > 8 accessions), and production had 0 heap-budget evictions.
pub const FIXED_SHARE_PERCENT: usize = 95;
/// Rough ratio of the shard dedup's peak memory (decompressed shard plus grouping) to the
/// compressed shard file size. Chosen, not measured: a measured peak per compressed byte
/// would replace it. Decides whether the tables can stay allocated beside the shard dedup.
pub const EXPANSION_ESTIMATE: u64 = 4;

// ---- threads and queues ----

/// Writers (dedup partitions) per worker thread. Chosen, not measured: writers are ~5% busy
/// on production, so fewer would do for inserting; but the end-of-pass drain (format and
/// gzip) runs one thread per writer, so it should stay ≥ 1.
pub const WRITERS_PER_THREAD: usize = 2;
/// Jobs queued per worker thread between the reader and the workers. Chosen, not measured:
/// enough that no worker waits while the reader parses the next graph.
pub const JOBS_PER_THREAD: usize = 2;
/// Root edges per traversal job. The only reason to split a graph is the end of a pass,
/// where every worker would otherwise wait for one last big graph. Big graphs are big
/// mostly because they have many starts (the root links to every peptide start): a
/// 35k-residue graph gives ~550 jobs, a small graph one. Chosen, not measured: smaller
/// means more jobs (an `Arc` clone and a channel send each), larger a longer tail.
pub const ROOT_EDGES_PER_JOB: usize = 64;
/// Graphs with at least this many root edges are also cut below the root: one job per
/// out-edge of each branching start, so a single heavy start (variant-dense, high
/// `--max_variants`/`--max_missed_cleavages`) does not run on one core while the others wait at the
/// end of the pass. Small graphs stay cut at the root only, to keep the job count low.
/// Chosen, not measured: ~the longest 1–2% of proteins.
pub const DEEP_SPLIT_MIN_ROOT_EDGES: usize = 4096;
/// Shard file paths queued per shard dedup worker. Chosen, not measured: the paths are
/// cheap, a worker only needs the next one ready.
pub const SHARD_PATHS_PER_WORKER: usize = 2;
/// Formatted batches queued for the output thread, which only reorders them by id. Chosen,
/// not measured: deep enough that senders rarely wait (≤ 3.1 s of 28.5 s drain on
/// production with `--zip`).
pub const OUTPUT_QUEUE_DEPTH: usize = 64;
/// Buffers queued for each output file thread. Chosen, not measured: keeps one file's
/// writeback stall off the other.
pub const FILE_QUEUE_DEPTH: usize = 8;

// ---- batches ----

/// Largest worker batch buffer: larger batches no longer reduce channel traffic noticeably.
pub const MAX_BATCH_BYTES: usize = 256 * 1024;
/// Smallest worker batch buffer, the floor for many threads under a small memory cap.
pub const MIN_BATCH_BYTES: usize = 16 * 1024;
/// Bytes (packed sequences and accession ids) per output batch at the end of a pass and in the shard dedup. Chosen, not
/// measured: large enough that a gzip member per batch costs little in size, small enough
/// that many batches spread the formatting over the senders.
pub const OUTPUT_BATCH_BYTES: usize = 1 << 20;

// ---- reading the input ----

/// Bytes per read from the input. 4 MiB matches the kernel read-ahead set on the
/// production VM; together they cut reading from 154 s to 86 s. Device detection would be
/// fragile and matters only for cold reads.
pub const READ_AHEAD_BLOCK_BYTES: usize = 4 << 20;
/// Blocks read ahead of the parser. Chosen, not measured.
pub const READ_AHEAD_DEPTH: usize = 4;

// ---- spilling and file handles ----

/// zstd level of the temporary spill files: written once and read once, so speed beats
/// size.
pub const SPILL_ZSTD_LEVEL: i32 = 1;
/// Share of the process' file handle limit (`RLIMIT_NOFILE`) used for spill shards, when
/// `--max_file_handles` is not given; the rest stays for the input, output and logs.
pub const FILE_HANDLE_PERCENT: u64 = 80;
/// Bounds of the detected handle count: at least a few shards per writer, and not more
/// than any run needs.
pub const MIN_FILE_HANDLES: u64 = 64;
pub const MAX_FILE_HANDLES: u64 = 8192;
/// File handles assumed when the limit cannot be queried: below the common default soft
/// limit of 1024.
pub const FALLBACK_FILE_HANDLES: u32 = 512;
/// File handles on Windows, which has no comparable per-process limit for the handles Rust
/// opens. Chosen, not measured.
pub const WINDOWS_FILE_HANDLES: u32 = 2048;

// ---- logging and hashing ----

/// Time between two progress lines in the log.
pub const PROGRESS_INTERVAL: Duration = Duration::from_secs(60);
/// Seed of the sequence hash that routes a peptide to its writer and picks its bucket.
/// Must be the same for all workers and passes, or one sequence lands in two writers and is
/// not deduplicated. Any value works.
pub const SEED: u64 = 0x1203012301203;
