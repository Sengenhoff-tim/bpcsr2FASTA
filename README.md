# bpcsr2fasta

Finds the peptides of ProtGraph protein graphs (`.bpcsr`) whose mass lies in given mass
ranges, deduplicates them and writes them as FASTA, with the accessions of every peptide.
A Rust implementation with deduplication of [ProtGraphTraverseIntSourceVarLimitter][original]
from ProGFASTAGen.

[original]: https://github.com/mpc-bioinformatics/ProGFASTAGen/tree/main/bin/ProtGraphTraverseIntSourceVarLimitter

## Quick start

Build (binaries in `target/release/`):

```
cargo build --release
```

Run with default limits on a graph file and a ranges file, using up to 8 GiB of memory:

```
bpcsr2fasta --graphs proteins.bpcsr --queries ranges.csv --outdir results/ --memory 8
```

The three required arguments plus `--memory` are all a run needs:

Flags are long only (`--graphs`, not `-g`): they say what they set, in scripts too.
`--version` prints the version from `Cargo.toml` (`0.1.0-dev` until releases are tagged), for both binaries.

| Argument | Flag | Description |
|----------|------|-------------|
| Graph file | `--graphs` | Protein graph file from ProtGraph (`.bpcsr`), plain or gzipped (detected by content, any name) |
| Query file | `--queries` | Query mass ranges in Da, as CSV (see below) |
| Output directory | `--outdir` | Where the output files go; the run works in `<outdir>/.incomplete/` and moves them in only when it succeeds |
| Memory | `--memory` | Memory the run may use, in GiB, at least 1 (see [Large runs](#large-runs-memory-and-performance)) |

### Ranges file

The header line `lower,upper`, then one mass range per line in Da, bounds inclusive:

```
lower,upper
600,700
800,900
1000,1500
```

Overlapping ranges are merged. Ranges are cut to the global bounds (`--lower_bound`,
`--upper_bound`); a range wholly outside them is left out with a warning.

The file is strict, and anything else ends the run with an error naming the line:
- the header must be exactly `lower,upper`;
- every line needs exactly two fields;
- both masses must be finite numbers from 0 to 9,223,372,036 Da (the largest mass the
  1e-9 Da units hold), the lower not above the upper.

A file without ranges, or with none within the global bounds, is an error as well.

### Output

| File | Content |
|------|---------|
| `peptides.fasta` | `>pg|{start}:{count - 1}` and the sequence, 60 residues per line |
| `metadata.bin` | the accession ids of all peptides in fasta order, u32 little endian each. Peptide ids `start .. start + count` belong to the header |
| `accessions.csv` | `id,accession` |
| `graphs.idx` | byte offset of every graph in the input `.bpcsr` (plus its path and size), for `recover_metadata`; never compressed. With gzipped input the offsets count decompressed bytes, and recovery decompresses the file up to the last graph it needs |
| `run_params.txt` | the run's `max_variants`, `max_ptms`, `max_missed_cleavages` and merged query intervals (1e-9 Da), so `recover_metadata` can tell which paths the run emitted; never compressed |

Each sequence appears once; each accession is listed at most once per peptide. A log,
`exceptions.log`, is written to the working directory (see [Log and errors](#log-and-errors)).

The files appear only when the run has completed: a run writes into
`<outdir>/.incomplete/` and at the end renames them to their final names (no copy),
`run_params.txt` last. So a present `run_params.txt` means every output file
beside it is complete and from that run. A run that fails or is killed leaves the previous
run's files as they were. A failing run removes `.incomplete/` (logging its size), except
when a spill file turned out corrupt (zstd checksum mismatch, a cut record, fewer records
than written): then it is kept for inspection, with a warning. A killed run leaves it too.
The next run into the same directory removes it. Old outputs the new run did not
write (e.g. plain files after a gzipped run, or `graphs.idx`) are removed when it
completes. While a run holds `<outdir>/.lock`, a second run into the same directory fails
at once (exit code 1); the lock ends with the process, so a killed run leaves none.

The files are not synced to disk at the end (no fsync): the run ends while the kernel may
still be writing the last of the output, as with any program that writes files. That is
safe against errors, kills and crashes of the process. A **power loss or kernel crash**
within about 30 s of a run finishing, before the kernel wrote the data, can leave the
final names with short or empty files beside a `run_params.txt`; after such a crash, run
again or run `sync` after the run when the output must be on disk at once. Syncing in the
run would make it wait for the disk: an estimated 20–60 s on the full production output.

## Choosing the peptides

| Argument | Flag | Default | Description |
|----------|------|---------|-------------|
| Max variants | `--max_variants` | 3 | Maximum sequence variants per peptide (protgraph `VC`), 0–254. Raising it multiplies the peptides found |
| Max variable modifications | `--max_ptms` | 3 | Maximum variable modifications per peptide, 0–254: `VARMOD` qualifiers of graphs built with protgraph `-vm` (an `OR` counts its smallest alternative). Raising it multiplies the peptides found. protgraph builds the modifications into the graph, so the reader adds none itself |
| Max missed cleavages | `--max_missed_cleavages` | 3 | Maximum missed cleavages per peptide: cleavage sites inside it that the enzyme skipped. With full digestion it limits the peptide length |
| Global lower bound | `--lower_bound` | 100 | Global minimum peptide mass in Da, inclusive, 0–9,223,372,036. Query ranges are cut to the global bounds; ranges wholly outside them are left out with a warning, and a run with none left fails |
| Global upper bound | `--upper_bound` | 10000 | Global maximum peptide mass in Da, inclusive, 0–9,223,372,036; see the lower bound |

A graph edge straight from a protein's start to its end (no residues in between) is a
path too: its mass is that of the start and end nodes alone. If a range covers that mass,
it is written as an empty peptide. This is expected; the default `--lower_bound 100` keeps it out.

### Compressed output

| Argument | Flag | Default | Description |
|----------|------|---------|-------------|
| Plain output | `--no_zip` | off | Write the output files plain instead of gzipped: 3–4× larger, and on a slow disk writing them takes longer than compressing them |
| Zip level | `--zip_level` | 3 | gzip level of the output files, 0–9 (ignored with `--no_zip`); higher levels compress a little more and take longer at the end of each pass |

Unless `--no_zip` is given, `peptides.fasta`, `metadata.bin` and `accessions.csv` are gzip compressed.
`peptides.fasta.gz` and `metadata.bin.gz` are compressed in parallel as one gzip member per
output batch; `gunzip`, `zcat` and multi-member decoders (Python's `gzip`, Rust's
`MultiGzDecoder`) read them whole.

### Example

5 variants per peptide, 2 missed cleavages, masses limited to 500–5000 Da (gzipped
output, the default):

```
bpcsr2fasta \
  --graphs proteins.bpcsr \
  --queries target_ranges.csv \
  --outdir ./output \
  --max_variants 5 \
  --max_missed_cleavages 2 \
  --lower_bound 500 \
  --upper_bound 5000 \
  --memory 32
```

## Recovering how peptides were built

The output keeps only sequences and accession ids. `recover_metadata` reads the graphs of
selected peptides again (via `graphs.idx`, so the input `.bpcsr` must still exist, same size)
and lists every path that spells each peptide.

Given the output directory of a run and the ids of some peptides (the `s` of their fasta
header `>pg|s:c`), it writes a CSV to stdout:

```
recover_metadata --outdir results/ --ids 26739,35918
```

Everything else is optional: more ids from a file, the CSV to a file, the input if it
moved, and other ranges or limits for the `EMITTED` column than the run's:

```
recover_metadata \
  --outdir results/ \
  --ids 26739,35918 \
  --ids_file more_ids.txt \
  --output recovered.csv \
  --graphs moved/proteins.bpcsr \
  --queries ranges.csv --lower_bound 500 --upper_bound 5000 \
  --max_variants 3 --max_ptms 3 --max_missed_cleavages 30
```

| Column | Content |
|--------|---------|
| `ID` | header id `s` of `>pg|s:c` (`--ids`, or `--ids_file` with one per line) |
| `ACC` | accession of the isoform the path runs through |
| `SPOS`, `EPOS` | first and last residue position (isoform position if set; for a variant node, which has none, the location of the `VARIANT`/`MUTAGEN`/`CONFLICT` on the edge entering it; `?` if unknown) |
| `MSSCLVG`, `VARS` | missed cleavages and variant count, counted like the run |
| `PTMS` | variable modifications (`VARMOD` qualifiers, protgraph `-vm`), counted like the run |
| `MASS` | Da |
| `EMITTED` | whether the run emits this path, from the run's limits and queries in `run_params.txt` (flags override them); empty for older runs without that file unless `--queries` is given |
| `QUALIFIERS` | non-empty qualifiers of the path's edges, `|`-separated |

A peptide can come from several paths (e.g. with and without a modification, or from the
reference and a variant); each is one row.

## Large runs: memory and performance

The defaults suit most runs; only `--memory` must be given. Most of it holds the in-memory
dedup tables: they get what the batch buffers between the threads, the spill and output
buffers and a headroom for graphs in flight and allocator overhead leave, typically ~95%
(the log's `MEMORY` line shows the split). When the tables are full, entries are spilled
to `<outdir>/.incomplete/tmp` and deduplicated from there at the end, with 70% of
`--memory` once the tables are freed, so a run with too little memory still finishes, only
slower. On Linux the tables ask for transparent huge pages (`madvise`), which most systems
grant on request; with `/sys/kernel/mm/transparent_hugepage/enabled` set to `never` they
use normal pages.

Two limits bound the threads, each checked before the run starts. An explicit `--threads`
beyond either is an error naming the most that fit; a detected thread count is lowered to
it with a warning:
- **memory**: the batch buffers grow with threads² (2112 of 256 KiB, 528 MiB, at 32
  threads), and every writer's table must keep at least 16 MiB;
- **file handles**: every writer needs at least one spill file open, so the threads are at
  most half of `--max_file_handles` (or of its default from the open-file limit).

| Argument | Default | Description |
|----------|---------|-------------|
| `--memory` | required | Memory the run may use, in GiB; the in-memory dedup tables get what the buffers and the headroom leave (~95%) |
| `--threads` | detected | Worker threads, each with 2 writer threads; by default the processors this process may use (CPU affinity and cgroup quota respected). The batch buffers grow with threads², so `--memory` limits how many fit |
| `--passes` | 1 | Passes over all graphs. The sequences are split between them by hash (so the dedup stays exact); each pass repeats the whole search and keeps only its share, so less is spilled to disk. Only worth it for runs that spill a lot: 2–4 passes cut the temporary disk space and can be slightly faster; more only add searches |
| `--no_keep_graphs` | off | With `--passes` > 1, read and parse the input again in every pass instead of keeping the graphs of the first pass in memory. Keeping them costs about the size of the decompressed input, taken from the dedup tables; the log says how much of `--memory` that is |
| `--max_file_handles` | 16 per writer (2 writers per thread), fewer if 80% of RLIMIT_NOFILE (clamped 64–8192; Windows: 2048) is lower (32 KiB buffer per file) | Spill files open at once during traversal, over all writers; at least one per writer, so it also bounds `--threads`. Spill files too large to merge in memory are split at the end, so more files only save that step |
| `--log_level` | info | Detail of `exceptions.log` (in the working directory): `info` logs what the run did (input, passes, a progress line per minute, output, warnings); `debug` adds internals (table sizing, per-writer and eviction stats, one line per graph) |

Queue depths and buffer sizes are derived from `--threads` and `--memory`; the
fixed shares and sizes behind them, with the reason for each value, are in
`src/config/defaults.rs`, together with the argument defaults.

`--batch_kib` (hidden from `--help`, default 256, 16–4096) sets the size of the batch
buffers between the workers and the writers. Each is one message for one writer, so
smaller batches cost traversal time (16 KiB was ~17% slower than 256 KiB on the
production input). The pool holds `2·t² + 2·t` buffers for `t` threads (528 MiB at 32
threads and 256 KiB), taken from the tables' share of `--memory`. A knob for
measurements; the default is the measured best.

`--bucket_size` (hidden from `--help`, default 16, 1–255) sets the entries per bucket of
the in-memory dedup tables. Larger buckets evict less to disk once the tables are full;
each lookup scans more of the bucket's 16-bit tags. Larger tables gained nothing on the
production input, so it too is a knob for measurements.

## Pipeline overview

1. **Passes**: with `--passes n`, each of the `n` passes searches all merged query
   intervals and keeps the peptides whose sequence hash falls into its share. Each
   sequence belongs to exactly one pass, also when it has several masses (e.g. with and
   without a variable modification), so deduplicating per pass is global.
2. **Reading**: every pass reads the `.bpcsr` and lays each graph out in memory (one block
   per node) while the previous graphs are traversed; accession names are learned on the
   way. With several passes, the first pass keeps the laid-out graphs (in memory taken
   from the dedup tables) and later passes take them from there; if they outgrow that
   memory they are dropped with a warning and every pass reads the input. Nothing is converted to disk: a converted copy would be about as large (the pdb
   intervals dominate) and parsing is not the limit.
3. **Traversal**: per pass, all graphs are traversed against the query intervals. Results
   are deduplicated in memory by sequence; when memory runs out, entries are spilled to
   `<outdir>/.incomplete/tmp`. Complete results are written to the output right away.
4. **Spilled entries** of all passes are deduplicated from their files at the end and appended.
   Each file is read whole and grouped by sorting; a file too large for a merge thread's
   share of the memory is first split into smaller files by sequence hash.

The spill is removed at the end of the run, or by the next run if the process was killed.

## Log and errors

`exceptions.log` (in the working directory) has one line per event, each starting with a tag:
`CONFIG`, `INPUT`, `QUERIES`, `PASS i/n`, `PROGRESS` (once a minute), `MERGE`, `OUTPUT` and
`DONE` at `info`; `SIZING`, `WRITER`, `GRAPH`, `END` and `PASS timing` add internals at
`debug`, and the `MEMORY` line (at `info`) shows how `--memory` is split. Sizes are in MiB,
times in seconds, masses in Da. Warnings also go to stderr. The log is flushed before the
process exits, also when a thread ends the run.

A failure ends the run with exit code 1 and one line on stderr (and in the log) that names
what failed, from the outside in, e.g.
`error: reading graph 3 of in.bpcsr (after accession Q9Y6K9): accession P29033: reading pdbs: unexpected end of file (truncated input?)`.
Some errors add a hint at the likely cause, e.g. `(not a ProtGraph .bpcsr file?)` when
`--graphs` is given a FASTA file, or the system's thread limit (`ulimit -u`) when a thread
can't be started. A command line that can't be parsed (unknown flag, value out of range)
ends with exit code 2 before the log is created.

The query file and the input are checked before the run creates its output directory
or allocates memory: an invalid query file, no range within the global bounds, an
empty `.bpcsr` (no bytes, also once decompressed), an input path that is not valid UTF-8
(`graphs.idx` records it), or too many threads for the memory or file handles end with
exit code 1 and leave only the log. A run whose ranges match no peptide succeeds with an empty output and a warning.

## Code layout

One directory per pipeline stage. Each `mod.rs` holds only docs, `mod` lines and
re-exports, and names the stage's orchestrator, the file that shows its flow top-down.
Business logic sits in subdirectories and is single-threaded; thread bodies are files
next to the orchestrator that spawns them. Unit tests are in a `tests.rs` per directory;
end-to-end tests are in `tests/`.

| Directory | Orchestrator | Contents |
|---|---|---|
| `src/run.rs` | `run` | a whole run: passes, accessions, graph index, merge, output |
| `config/` | `load.rs` | `cli.rs`, `queries.rs`, `run_params.rs` (threads, file handles); `memory.rs`: how `--memory` is split; `defaults.rs`: argument defaults and internal tunables with their reasons |
| `model/` | – | domain types: mass intervals, residue codes, accession ids |
| `support/` | – | logging, thread spawning and failure policy, huge pages for the dedup tables |
| `input/` | `source.rs` | the `.bpcsr`: `format/` parsing (streaming reader with reused buffers, `graphs.idx`, the indexed reader for recovery), `accessions.rs` names, `read_ahead.rs` thread |
| `graph/` | `protein_graph.rs` | one graph: `layout/` arena, `traversal.rs` depth-first search |
| `traversal/` | `pass.rs` | one pass: `sizing.rs`, `job.rs`, `batch.rs`; `stages.rs` spawns the `reader.rs`, `worker.rs` (routing, pass split) and `writer.rs` threads |
| `dedup/` | `partition.rs` | one writer's partition: `table/` dedup table, `spill/` shard files |
| `merge/` | `shards.rs` | dedup of the spilled shards at the end: shard worker threads, `group.rs` (sort and group), `split.rs` (files too large to merge in memory) |
| `output/` | `sink.rs` | output files: `format/` names, formats and gzip, batches, run record; `file_stream.rs` file writer threads; `staging.rs` the locked output directory and the rename at the end |
| `recover/` | `recovery.rs` | `recover_metadata`: `run_output.rs` reads the selected peptides back, `paths.rs` finds the paths that spell them |

## License

This project is licensed under the [Apache License 2.0](LICENSE).
