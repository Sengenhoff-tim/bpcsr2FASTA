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
/// gzip level of the output files: shrinks the output 3–4×; higher levels gain little and
/// take longer at the end of each pass.
pub const DEFAULT_ZIP_LEVEL: u32 = 3;
/// Peptide weight bounds in Da, also the bounds `recover_metadata` reads a `--queries` CSV
/// with.
pub const DEFAULT_LOWER_BOUND: i64 = 100;
pub const DEFAULT_UPPER_BOUND: i64 = 10000;
/// Entries per dedup bucket.
pub const DEFAULT_BUCKET_SIZE: u8 = 16;
/// One pass over the input unless memory forces more.
pub const DEFAULT_PASSES: u32 = 1;
/// Size of a worker → writer batch buffer (`--batch_kib`): one channel message for one
/// writer, so smaller batches mean more sends and wake-ups. Measured 21 Dec on the full
/// 18 Dec input (production flags, 32 threads, 2 runs each), traversal time: 16 KiB
/// 108.9–110.5 s, 32 KiB 104.8–106.0 s, 64 KiB 98.6–98.8 s, 128 KiB 95.5–96.9 s, 256 KiB
/// 93.2–95.0 s (4 runs), 512 KiB 90.3–93.0 s, 1 MiB 92.2–92.5 s; system time halves from
/// 16 to 256 KiB. Flat from 256 KiB on (the 512 KiB gain is within the run-to-run spread),
/// so the smallest size on the plateau: the pool holds `2·t² + 2·t` of them (t threads),
/// 528 MiB at 32 threads (`bench_batch/sweep.txt`).
pub const DEFAULT_BATCH_KIB: u32 = 256;
/// Range of `--batch_kib`: below 16 KiB the sends dominate, above 4 MiB the pool grows
/// large (2112 buffers at 32 threads: 8.3 GiB) for no measured gain.
pub const MIN_BATCH_KIB: u32 = 16;
pub const MAX_BATCH_KIB: u32 = 4096;

// ==== internal values ====

/// Bytes per GiB, the unit of `--memory`.
pub const GIB: u64 = 1 << 30;

// ---- memory shares of `--memory` ----

// The dedup tables get what `--memory` leaves after the counted uses (batch pool, spill
// buffers, read-ahead, output queues) and the headroom below; see `config/memory.rs`.
// Production at 110 GiB peaked at 86.8 GiB with the tables at a fixed 80% (88 GiB): besides
// the table slots (83.6 GiB) the run used ~3 GiB, while 22 GiB were held back.

/// Headroom for what isn't counted (graphs in flight, allocator overhead, the writers'
/// formatting buffers, small structures): this much, plus [`HEADROOM_PER_THREAD_BYTES`] per
/// worker thread, plus [`HEADROOM_PERCENT`] of `--memory`. Measured (29 Dec, 32 threads,
/// RSS sampled through the run: the production input at 110 and 10 GiB, the 200 dense
/// graphs at 16 GiB, a cut of the production input at 10 GiB): the uncounted use peaked at
/// ~1 GiB, usually less, and at least 1.6 GiB of `--memory` stayed unused at every peak
/// (93.2% at 110 GiB, in the drain; 89.8% for the dense graphs, in the merge). The first two
/// parts (1.28 GiB at 32 threads) cover the use; the percentage is the margin. Shrinking
/// it would only grow the tables, which gains nothing on the production input. Many threads
/// at a small `--memory` leave more unused (64 threads at 10 GiB: peaks 68–73%), as the
/// headroom grows per thread.
pub const HEADROOM_BYTES: u64 = 256 << 20;
/// Headroom per worker thread: up to ~3 graphs in flight per thread (queued jobs, the one
/// being traversed), its stack and path state, its writers' formatting buffers (see
/// [`HEADROOM_BYTES`]).
pub const HEADROOM_PER_THREAD_BYTES: u64 = 32 << 20;
/// Headroom in percent of `--memory`: the margin, and allocator overhead that grows with the
/// heap (see [`HEADROOM_BYTES`]).
pub const HEADROOM_PERCENT: u64 = 3;
/// The least the dedup tables must get per writer; fewer would evict nearly everything to
/// disk. Below it too many threads were asked for the memory (an explicit `--threads` is an
/// error, a detected count is lowered). Chosen, not measured.
pub const MIN_TABLE_BYTES_PER_WRITER: u64 = 16 << 20;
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
/// Share of a table's budget used for its buckets (slots and per-bucket state); the rest is
/// the heap for entries that outgrow their slot. Few do: 1.3% of the test6 sequences (> 38
/// residues, or lists of > 8 accessions), and production had 0 heap-budget evictions.
pub const FIXED_SHARE_PERCENT: usize = 95;
/// Bytes per spilled record of the merge's sort index (sequence hash and offset). A spill
/// file needs its decompressed size plus this per record (`merge::group`), both counted
/// when it is written.
pub const MERGE_INDEX_BYTES: usize = 16;
/// Spill files whose merge needs more than a merge thread's share of the memory are split
/// into parts of at most this share, in percent: hash shares vary a little.
pub const SPLIT_FILL_PERCENT: u64 = 80;
/// Most parts per split. More parts per round mean fewer rounds, but each part holds a
/// [`SPILL_BUFFER_BYTES`] buffer while the file is split.
pub const MAX_SPLIT_PARTS: usize = 256;

// ---- threads and queues ----

/// Writers (dedup partitions) per worker thread. Chosen, not measured: writers are ~5% busy
/// on production, so fewer would do for inserting; but the end-of-pass drain (format and
/// gzip) runs one thread per writer, so it should stay ≥ 1.
pub const WRITERS_PER_THREAD: usize = 2;
/// Jobs queued per worker thread between the reader and the workers. Chosen, not measured:
/// enough that no worker waits while the reader parses the next graph.
pub const JOBS_PER_THREAD: usize = 2;
/// Units (root edges, or out-edges below them, see [`TraversalJob::split`]) per traversal
/// job. Jobs only exist for the end of a pass, where every worker would otherwise wait for
/// one last big graph; each costs a channel send by the single reader thread and a receive.
/// One job per unit (as the deep split used to be) made 15.7M jobs on the 18 Dec input and
/// left the reader as the limit for ~105 s of a 5 min run. Chosen, not measured.
///
/// [`TraversalJob::split`]: crate::traversal::TraversalJob::split
pub const UNITS_PER_JOB: usize = 64;
/// Graphs with at least this many root edges are also cut below the root: one unit per
/// out-edge of each branching start, so a single heavy start (variant-dense, high
/// `--max_variants`/`--max_missed_cleavages`) does not run on one core while the others wait at the
/// end of the pass. Small graphs stay cut at the root only. Chosen, not measured: ~the
/// longest 1–2% of proteins on the old input; 1,012 graphs (2%) on the 18 Dec input.
pub const DEEP_SPLIT_MIN_ROOT_EDGES: usize = 4096;
/// Shard file paths queued per shard dedup worker. Chosen, not measured: the paths are
/// cheap, a worker only needs the next one ready.
pub const SHARD_PATHS_PER_WORKER: usize = 2;
/// Formatted batches queued for the output thread, which only reorders them by id. Chosen,
/// not measured: deep enough that senders rarely wait (≤ 3.1 s of 28.5 s drain on
/// production with gzipped output).
pub const OUTPUT_QUEUE_DEPTH: usize = 64;
/// How long a pass thread that failed only because another thread stopped (a closed
/// channel) waits before reporting, so the thread with the cause reports and exits first.
/// That takes microseconds; the wait only matters if it never comes.
pub const STOPPED_EARLY_GRACE: Duration = Duration::from_secs(2);
/// Formatted batches the output thread may hold per worker thread while it waits for an
/// earlier one (its reorder map in `sink_loop`, which no channel bounds). Measured 21 Dec
/// on A: at most 114–121 at 32 threads, 190 at 64 (`bench_memory/memory.txt`); counted
/// in `MemoryPlan`'s output reservation with this margin.
pub const REORDER_BATCHES_PER_THREAD: usize = 4;
/// Buffers queued for each output file thread. Chosen, not measured: keeps one file's
/// writeback stall off the other.
pub const FILE_QUEUE_DEPTH: usize = 8;

// ---- batches ----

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
/// Records a spill shard collects before they are compressed into a frame of their own.
/// Measured on production peptides: 32 KiB frames compress 1.49x, a streaming encoder
/// (512 KiB window) 1.55x, 8 KiB frames 1.45x.
pub const SPILL_BUFFER_BYTES: usize = 32 * 1024;
/// Spill files per writer and pass when `--max_file_handles` is not given (fewer if the
/// handle limit is lower; their buffers are counted in the memory plan). Enough files for a parallel merge on
/// any thread count (2 writers per thread); fewer, larger files mean fewer, larger writes.
/// A file too large to merge in memory is split at the end, which costs one more read and
/// write of it: on A at `--memory 32` that starts beyond ~200 GB to merge (A: 39 GB).
/// Chosen, not measured further.
pub const SHARDS_PER_WRITER: usize = 16;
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
