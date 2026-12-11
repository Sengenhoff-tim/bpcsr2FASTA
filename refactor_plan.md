# Apply the open todos, then restructure by pipeline stage

## Part 0: execution rules while the 20k pdb benchmark runs

- `nice -n 19 cargo … -j 2`; tests with `RUST_TEST_THREADS=2` (unit + small integration
  only); no release builds, no timing runs, no large-file experiments until it is done.
- One commit per step on `dev-dfs`; build, clippy and tests green after each.
- First: copy this plan into the repo (`refactor_plan.md`, linked from `todo.md`). The
  temporary probe stays deleted.

## Part 1: todos, in the current layout (before the moves, so nothing deleted gets moved)

1. **B: root-edge chunks.** `TraversalJob { graph: Arc<ProteinGraph>, roots: Range<usize> }`,
   a fixed 64 root edges per job (`job_ranges`). `read_graphs` sends jobs straight to the job
   queue and logs jobs per graph at debug. `ProteinGraph::traverse_root_edges(ctx, range,
   path, codes, on_complete)` steps over each root edge with `process_edge`, then runs the
   existing DFS. Deletes `frontier.rs`, `dispatcher.rs`, `spawn_dispatchers`, the graph
   channel and `jobs_per_graph` (`ProcessParams`, `RunParams`, tests). Test: traversal via
   random chunk sizes = reference (replaces `arena_peptides_via_frontier`).
2. **Freeing the tables at the end:** leak them whenever the spill fits next to them. Sum the
   spilled shard file sizes × `EXPANSION_ESTIMATE`; if that fits into memory minus the table
   budget, skip the drop and give the shard dedup that remainder as its budget. Otherwise drop
   as now. Unit test of the decision.
3. **Run parameters in the outdir** (`run.txt`: `key=value` for max_vars, max_ptms,
   max_missed_cleavages, lower and upper bound; plus `queries.csv` with the merged intervals
   in Da). `recover_metadata` uses them by default; CLI flags override. Pipeline test:
   recovery `EMITTED` without passing limits.
4. **SPOS/EPOS for nodes without a position:** fall back to the location of the first
   located feature (`VARIANT`/`MUTAGEN`/`CONFLICT`, top level) of the edge entering that node
   in the path. Unit test on `hand_graph`.
5. **Empty-sequence nodes (`NPEPTERM`/`CPEPTERM`):** a traversal test with a residue-less
   node in the path (reference = fixture). Close the todo.
6. **Gzipped `.bpcsr` input:** detect the gzip magic; decompress (`MultiGzDecoder`) inside
   the read-ahead thread. `graphs.idx` offsets refer to the decompressed stream; `recover`
   reads gz input forward-only (its graph offsets are already sorted). Tests: the pipeline
   and recovery on a gzipped fixture file.
7. **todo.md:** mark these done. Leave open, with the reason "needs measurement" or "other
   repo": sparse queries, cold reads, variant-rich/trypsin, the pipeline's pdb setting, the
   read-ahead split, writer count, file threads, the drain profile, `sp_embl_builder` sorting,
   the protgraph fixes.

## Part 2: code clarity refactor (below), steps 1–5 in order

## Context

The crate grew by stages and its layout no longer reflects its structure:

- **Logic in mod.rs:** `recover/mod.rs` holds the whole recovery flow (108 lines).
- **Orchestrators:** `pipeline/run.rs` and `process_graphs/orchestrator/` are orchestrators;
  `deduplicate_output`, `convert_graphs` and `shared` have none.
- **`shared/` is a grab bag:** dedup table, spill records, batches, `.bpcsr` qualifiers,
  read-ahead, graph index, logging, accession ids.
- **`process_graphs/utilities/` holds domain types used everywhere:** `Interval` is imported
  by parameters, recover and the bins.
- **Dedup is spread over 4 places:** `process_graphs/threading/{writer,spiller}.rs`,
  `shared/dedup_table`, `shared/disk_buffer.rs`,
  `deduplicate_output/{shard_dedup.rs,threading/}`.
- **Thread loops and business logic are mixed:**
  - `Writer::finish_pass` drains the table *and* sends on the output channel.
  - `shard_worker` reads files, groups records *and* sends.
- **Names are stale:** `convert_graphs` no longer converts (the arena is gone); `GraphSource`
  and `GraphStream` are traits with exactly one implementation.

**Goal:** each directory has a logic-free `mod.rs`, plus one domain-named orchestrator that
reads top-down. Business logic sits in subdirectories grouped by purpose, and thread bodies
sit in a `threads/` subdirectory, apart from the logic they drive.

**Timing:** do this after the open todos have settled, so it reshuffles the final code.
Prerequisites:

- root-edge chunks (B), which deletes `dispatcher.rs`, `frontier.rs` and `TraversalJob`'s path;
- the writer count decision;
- the file-thread decision;
- the temporary probe removed.

## Conventions (apply to every directory)

1. **`mod.rs`** holds only doc comments, `mod` lines, `pub use` lines and
   `#[cfg(test)] mod tests;`. Its first doc paragraph says what the directory does and names
   its orchestrator file.
2. **The orchestrator** is named after what it runs (`pass.rs`, `sink.rs`, `run.rs`,
   `source.rs`, …). It shows the flow as a short sequence of calls into the subdirectories:
   spawn, wire, join, report. It holds no parsing, hashing, formatting or table code.
3. **Business logic** lives in subdirectories, single-threaded and channel-free: it takes
   data and returns data, or calls a closure (`emit: impl FnMut(OutputBatch) -> Result<()>`)
   instead of a `Sender`, so it can be unit-tested without threads.
4. **`threads/`** holds only thread bodies: receive from a channel, call the logic, send.
   Spawning and failure handling go through one helper (see `support/`).
5. **Tests** go in `tests.rs` per directory, next to the code they test. All fixtures live in
   one central file, `tests/common/fixture.rs`, included via `#[path]`.
6. **Exceptions:** pure type libraries (`model/`, `support/`) have no orchestrator; their
   `mod.rs` doc lists the contents instead.

## Target layout (old → new)

```text
src/
  lib.rs                 mods only (+ crate doc with the stage diagram)
  run.rs                 ORCHESTRATOR of a run: passes → finish → accessions.csv, graphs.idx →
                         merge spilled → close output            (pipeline/run.rs)
  main.rs, bin/recover_metadata.rs

  config/                CLI and run parameters
    mod.rs
    load.rs              ORCHESTRATOR: parse CLI, read queries, derive RunParams
                         (parameters/config.rs + RunParams::from_cli)
    params/              cli.rs, run_params.rs, run_report.rs, queries.rs (read_query_csv)

  model/                 domain types, no I/O, no threads (exception: no orchestrator)
    mod.rs
    interval.rs          Interval, WEIGHT_FACTOR, merge_and_sort, split_intervals
    residues.rs          aa_pack (encode, pack, unpack)
    accession.rs         acc_id (encode/decode/dedup, ACC_BYTES)

  support/               cross-cutting plumbing (exception: no orchestrator)
    mod.rs
    logging.rs           (shared/logging.rs)
    threads.rs           spawn named / scoped, exit_on, join_all (from orchestrator/stages.rs;
                         also used by output, merge and read-ahead, which spawn ad hoc today)

  input/                 the .bpcsr file                         (convert_graphs + parts of shared)
    mod.rs
    source.rs            ORCHESTRATOR: BpcsrFile, open, graphs() per pass, names, locations
                         (bpcsr_file.rs; GraphSource/GraphStream traits dropped: one impl)
    format/              binary_read, counting_reader, sections, graph_reader (BpcsrGraphs,
                         read_single_graph), full_graph (from recover/), qualifiers
                         (from shared/), graph_index (from shared/)
    names/               AccessionTable (interning), AccessionNames (from process_graphs/io)
    threads/             read_ahead.rs (from shared/)

  graph/                 arena graph and the single-threaded search (process_graphs/graph + utilities)
    mod.rs
    protein_graph.rs     ORCHESTRATOR: ProteinGraph (build, node, traverse entry points)
    layout/              node.rs, edge.rs (MAX_VARIANTS, MAX_PTMS), builder.rs
    search/              traversal.rs (process_edge, dfs), path_state.rs, context.rs,
                         jobs.rs (root-edge chunks from B), build_sequence (test helper,
                         moves into search/tests.rs)

  traversal/             one pass over all graphs: the threads     (process_graphs/orchestrator + threading)
    mod.rs
    pass.rs              ORCHESTRATOR: TraversalPass::new / run_pass / finish (process_pipeline.rs
                         + stages.rs wiring)
    plan/                sizing.rs, params.rs (ProcessParams), report.rs (PassReport),
                         job.rs (TraversalJob), routing.rs (hash + writer_of), batch.rs (MemBuffer)
    threads/             reader.rs, worker.rs, writer.rs (thin loop around dedup::Partition)

  dedup/                 one writer's in-memory dedup, no threads   (shared/dedup_table, writer, spiller)
    mod.rs
    partition.rs         ORCHESTRATOR: Partition { table, spiller }: insert(batch), finish_pass(emit)
    table/               DedupTable, TableConfig, Entry, TableStats (unchanged inside)
    spill/               spiller.rs, records.rs (DiskBuffer, write_record; shared/disk_buffer.rs)

  merge/                 end of run: dedup of the spilled shards  (deduplicate_output/shard_dedup + threading)
    mod.rs
    merge.rs             ORCHESTRATOR: dedup_spilled (largest first, worker count from memory)
    group/               group_shard: read a shard file → grouped, deduplicated OutputBatches
    threads/             shard_worker.rs: loop paths → group_shard → send

  output/                the output files                          (deduplicate_output rest + shared/output_batch)
    mod.rs
    sink.rs              ORCHESTRATOR: OutputSink / OutputSender (id reservation, reorder, close)
    format/              files.rs (names, output_path, layout doc), fasta.rs (format batch,
                         push_decimal), gzip.rs (gzip_member; replaces WriterWrapper),
                         accessions_csv.rs, batch.rs (OutputBatch)
    threads/             reorder.rs (sink_loop), file_stream.rs

  recover/               recover_metadata's library side
    mod.rs
    recover.rs           ORCHESTRATOR (today's recover/mod.rs body)
    read/                run_output.rs (recover/output_files.rs)
    paths/               paths.rs (find_paths, describe, Construction, Limits)
```

Dependency direction (enforced by review, not tooling), "uses":

- `input`, `graph`, `output` → `model`, `support`
- `dedup` → `output/format` (`OutputBatch`), `model`
- `merge` → `dedup/spill` (records), `output`
- `traversal` → `input`, `graph`, `dedup`, `output`
- `run.rs` → all stages
- `recover` → `input/format`, `output/format`, `model`

Nothing but `run.rs` uses `traversal` or `merge`.

## Simplifications that come with the moves

- **Drop the `GraphSource` / `GraphStream` traits:** `BpcsrFile` is the only implementation
  since `.pgarena` was removed. Pass `&BpcsrFile` directly; `open_graphs` returns it.
- **`Writer::finish_pass(tx_out)` → `Partition::finish_pass(emit)`:** the writer thread passes a
  closure that formats and sends, so `dedup/` knows nothing of `OutputSender`. The time spent
  waiting on the output queue stays in the thread body, where it is measured today.
- **Split `shard_worker`:** pure `group_shard(path) -> Vec<OutputBatch>` (or with an `emit`
  closure) plus a thin thread loop.
- **Worker:** move pack + hash + `writer_of` into `traversal/plan/routing.rs`; the thread body
  keeps the batch-full/send logic only.
- **`WriterWrapper` (accessions.csv only):** replace it with a `Box<dyn Write>` built from
  `output/format/gzip.rs`, which uses the same level constant.
- **`bin_writer::open_writer`:** inline it into `spill/spiller.rs` (its only user).
- **`graph/output.rs`** (`#[cfg(test)]` `build_sequence`): move it into `graph/search/tests.rs`.
- **One spawn helper** (`support/threads.rs`) for the scoped pass threads, the output and file
  threads, the shard workers and read-ahead. Same policy everywhere: named thread, and a failure
  ends the process with the reason on stderr (today only the pass threads do this).
- **File-format constants in one place:** output file names, the metadata layout and
  `ACC_BYTES` in `output/format/files.rs` and `model/accession.rs`; `recover/read/` imports them
  instead of re-deriving them.
- **Public surface:** only what `main.rs`, `recover_metadata` and `tests/` use stays `pub`
  (`run`, `RunParams`, `RunReport`, `config::{load, LogLevel}`, `input::open_graphs`, output
  file names and `output_path`, `recover::{recover, Limits}`, `model::{Interval, …}`,
  `MAX_VARIANTS`, `MAX_PTMS`, `ProcessParams`, `ACC_BYTES`, `decode_accs`, `GRAPH_INDEX_FILE`,
  logging). Everything else becomes `pub(crate)` or private.

## Order of work (each step its own commit; build, clippy and tests green after each)

1. **Pure moves**, one stage per commit (`git mv` keeps history; only `use` paths change), in
   dependency order: `model` + `support` → `input` → `graph` → `dedup` → `merge` → `output` →
   `traversal` → `recover` → `config` + `run.rs`. Delete `pipeline/`, `shared/`,
   `process_graphs/`, `convert_graphs/`, `deduplicate_output/` and `parameters/` as they empty.
2. **Thread/logic splits:** `Partition::finish_pass(emit)`, `group_shard`, worker routing, the
   spawn helper.
3. **Simplifications:** drop the traits, `WriterWrapper`, `bin_writer` and `graph/output.rs`;
   narrow `pub`.
4. **Tests:** move `src/tests/{graph,io,shared}` into per-directory `tests.rs`. All fixtures go
   into one central file, `tests/common/fixture.rs`: the random graph generator, the
   reference traversal, `QUALIFIERS`, and the hand-built graphs that today live inside test
   files (`hand_graph` in `test_recover.rs`, the two-route graph of `limits_prune_paths`,
   the edge/node builders of `test_arena_layout.rs`). The unit tests include it once via a
   crate-level `#[cfg(test)] pub(crate) mod fixture` (`#[path]`); the integration tests via
   `mod common`.
5. **Docs:** every `mod.rs` doc names its orchestrator and subdirectories; `lib.rs` carries the
   stage diagram (moved from `orchestrator/mod.rs`); README gets a short "Code layout" section;
   todo paths are updated.

## Critical files

- **Orchestrators to create:** `src/run.rs` (from `src/pipeline/run.rs`),
  `src/traversal/pass.rs` (from `process_graphs/orchestrator/process_pipeline.rs` +
  `stages.rs`), `src/dedup/partition.rs` (from `process_graphs/threading/writer.rs`),
  `src/recover/recover.rs` (from `src/recover/mod.rs`), `src/output/sink.rs` (from
  `deduplicate_output/output_sink.rs`), `src/input/source.rs` (from
  `convert_graphs/bpcsr_file.rs`).
- **Callers whose imports change:** `src/main.rs`, `src/bin/recover_metadata.rs`,
  `tests/pipeline.rs`, `tests/common/fixture.rs` (via the `#[path]` includes).

## Verification

- After every commit: `cargo build --all-targets`, `cargo clippy --all-targets` (no warnings),
  `cargo test`, plus the ignored real-file test (`BPCSR_TEST_FILES=…`).
- Before and after the whole series, on the 1k, 1k `-vm` and 20k builds with the production
  queries:
  - the sorted peptide set (md5) is identical;
  - `metadata.bin` and `accessions.csv` are identical (ids follow order, so compare per peptide
    as `tests/pipeline.rs::read_output` does);
  - `recover_metadata` output is identical for a sample of ids.
- Timing parity on the 20k build (3 warm runs): wall time and `PASS timing` within noise of the
  pre-refactor binary.
- Structure check: `grep -L '^\s*\(//\|mod \|pub mod \|pub use \|pub(crate) \(mod\|use\) \|#\[cfg\|$\)' src/**/mod.rs`
  (or a short script) confirms no mod.rs holds logic; each mod.rs doc names an orchestrator
  file that exists.
