# TODO

Ranked by importance. Basis: the production release run on 7 Dec, 14:12 (`--avail_memory 110`,
T = 32, single pass, 47,715 graphs, 911.8M peptides, block device read-ahead 4 MiB), 3:11 in
total (4:36 at 12:58 the same day, before the read-ahead and parallel output changes):

| Phase | Time | Limited by |
|---|---|---|
| Startup + table init | 7 s | – |
| Reading + traversal | 86 s (45%) | still reading: reader ~50% busy, workers ~38% (32 CPU-s each, partly spinning on empty queues), ~190 MB/s |
| Drain to the output | 76 s (40%) | writing to disk: output thread 0.7 CPU-s; the fasta file thread spends its time in `write` (page cache full → disk, `dd`: 441 MB/s) |
| Freeing the tables | 7 s | dropping ~88 GB of tables |
| Shard dedup | 16 s | – |

The disk of this VM (`dd`, direct I/O: reads 61 MB/s, writes 441 MB/s) now bounds both large
phases; on faster storage the program's own limits show (see the measurements in 1 and 2).

## 1. Output size (drain is disk-bound on this VM)

- [ ] Measure parallel `--zip` (see Done) on production: the drain should no longer be
  disk-bound with ~3–4× fewer bytes.
- Without `--zip` nothing is left on this VM: 42 GB at the disk's write speed.

## 2. Reading the input

- [ ] Split the 154 s → 86 s gain between the kernel read-ahead (`blockdev --setra 8192`, most
  of it per observation) and the `ReadAhead` thread: run commit `63f25bb` (no thread) with the
  kernel setting. The kernel setting does not survive a reboot (udev rule).
- [ ] Program's own read limit: one run with the input in the page cache
  (`cat database.bpcsr > /dev/null` first).
- If the disk stays the limit, the input must get smaller: see 6 (gzipped input).

## 3. Variable modifications (most important feature)

- [ ] **Multiple weights per node.** In the recursion, loop over the possible node weights per
  edge:
  ```text
  for edge in node.edges():
      for (w, mods) in target.weights(state.mods, ctx):   // by mod count, not position
          if prune check passes with tv + w: recurse
  ```
  - `weights()` as iterator / small array, no allocation; nodes without modifiable residues
    yield exactly one weight.
  - add `mods` to `PathState`, `max_mods` to `TraversalContext`.
  - protgraph computes pdbs with the same mods, so no interval widening is needed —
    **but our mod config must match protgraph's exactly** (more mods here = wrong pruning).
    Optional debug check: warn when a completed path's exact weight is outside the root's pdbs.
  - Dedup: with a single pass, a sequence with and without a mod is deduplicated in the
    same table, so mods do not break dedup. (With several passes, the "owner interval" idea
    applies: emit a sequence only in the pass of its lowest-mod matching variant;
    context-dependent mods would need a global spill set.)

## 4. Derive weights from sequence (preparation for 3)

- [ ] Drop `mono_weight` from the node header and compute it from the residue codes (32-entry
  mass table indexed by code). Mods need per-residue masses anyway; on its own it only saves
  8 bytes per node.
  - Check first: computed weight == stored `mono_weight` for every node on real data
    (rounding per residue vs. total, H₂O on start/end node, masses of B/Z/X/U/O/J,
    fixed mods already included in the stored weight?).

## 6. Gzipped `.bpcsr` input (only where reading is disk-bound, as on this VM)

- [ ] Less to read; one decompression thread delivers several hundred MB/s.

## Low: simplifications, little effect on run time

- [ ] Fold dispatchers into workers: one stage less (dispatchers use ~200 CPU-s in total, but
  everyone waits on the reader). Workers then both produce and consume jobs, so the job
  queue must not be able to deadlock (unbounded, or keep own jobs first).
- [ ] Revisit 2T writers: writers use ~8 CPU-s each (formatting included); fewer writers
  mainly shrink the batch pool (2T² + 2T buffers). Measure together with the dispatcher
  change.
- [ ] Optional full arena validation on load (block headers and edge targets point at block
  starts), so a corrupt `.pgarena` errors instead of panicking. Matters only if arenas get
  shared.

## Unimportant (parked)

- [ ] **Binned pdbs (u16 / u32).** Speeds up traversal, which is not the limit (workers ~38%
  busy). Revisit only if reading gets fast. Design:
  - bin width `2^k` units (1e-9 Da), `k` derived from user max and bin type → quantize by shift.
  - node intervals rounded outwards (lo floor, hi ceil), shifted query bounds rounded outwards
    per step → binned check is a superset of the exact one.
  - drop intervals with `lo > max` at conversion time, clamp `hi` (also removes the
    `i64::MAX` sentinel).
  - **exact final check** at the terminal node: accumulated exact weight vs query interval.
  - generic `B: Bin` so u16/u32 are monomorphized.
  - conversion then depends on max weight → store `k` / bin type in the `.pgarena` header and
    reject mismatching runs.
- [ ] Parallel `.bpcsr` parsing / parallel conversion: the parser is not CPU-bound (reader
  ~30% busy), and production runs a single pass without conversion.
- [ ] Oversized tables on small runs: test6 takes 2.4 s with 1 GB of tables vs ~3.9 s with
  40 GB (freeing at exit). Only test-size runs pay this.

## Done

- [x] Parallel `--zip`: each sender gzips its formatted batch (fasta and metadata) as a gzip
  member of its own (`OutputSender::format`); the file threads only write. test6 with `-z`
  (32 threads, 20 GB): 3.6–3.7 s → 2.4–2.7 s, decompressed output identical, `gzip -t` ok,
  size about the same. An empty `peptides.fasta.gz` gets one empty member.
- [x] Tables are not freed at the end when nothing spilled (`ProcessPipeline::finish`,
  `RunParams::exit_after_run`, set by the binary only): test6 with `--avail_memory 100`
  (no `-z`): 16.7–18.7 s → 10.1–10.6 s.
- [x] Parallel output (`OutputSender`): each batch reserves its id range from a shared
  counter, the sender formats headers, sequence lines and metadata itself, and the output
  thread only puts batches back in id order (`BTreeMap` of early batches; the queue keeps
  draining, so no deadlock) and hands the buffers to the file threads without copying. Both
  files stay in id order. Test: `formatted_batches_keep_headers_and_metadata_in_step`.
  Steps on production: `writeln!` headers (86% of the output thread) → `push_decimal`, drain
  102 s → 81 s; then the copy (92% `memcpy`, ~520 MB/s on one core) → parallel output, drain
  76 s, output thread 0.7 CPU-s, disk-bound. Chunk pools of the file threads removed.
- [x] `ReadAhead` (`shared/read_ahead.rs`): a thread reads the input in 4 MiB blocks (4 ahead)
  while the parser works, for `.bpcsr` and `.pgarena`; replaces the 8 KiB `BufReader`.
  Together with the kernel read-ahead (4 MiB): reading 154 s → 86 s.
- [x] Pass timing at `--log_level debug`: `PASS timing` (graphs read, traversal done, writers
  done) and per writer drain time and time waiting for the output.

- [x] Accession ids are fixed u32 (4 bytes) everywhere; a single-pass `.bpcsr` run no longer
  scans the file for its accessions first (5:16 of the 11:24 production run on 7 Dec). Names
  are learned while reading (`AccessionNames`), `accessions.csv` is written after the
  traversal. `metadata.bin` keeps its width byte (now always 4); with gzip -3 it grows ~25%
  vs 2-byte ids (test6: 3.82 → 4.79 MB).
- [x] `--log_level info|debug`: info logs what the run did (input, passes, a progress line per
  minute, output); debug adds sizing, per-writer stats, pass timing and one line per graph.
- [x] Heap budget and evictions checked on production: 0 heap-budget evictions, 3.2M evicted of
  911M (0.35%). Two candidate buckets per sequence are not needed.
- [x] Profiled production with samply (release build with debug info, copied out of `target/`,
  `--unstable-presymbolicate`); results above.
- [x] Per-pass scoped pipeline (`std::thread::scope`), writers keep their tables between
  passes. test6: wall 7.3–8.1 s → 5.2–5.4 s, sys ~65 s → 11 s.
- [x] Thread failures end the process (`stages::exit_on`: reason to stderr, then log, exit
  code 1); `panic = "abort"` in dev/release. Test: `writer_failure_exits_with_the_reason`.
- [x] Buckets keep no order; only a full bucket replaces an entry (slot picked by hash bits
  8..16). Default `--bucket_size` 16. Slots initialized up front, in parallel (init 2.1–4.5 s
  → 0.26–0.46 s on test6).
- [x] Slot/heap split 95/5 (1.3% of test6 sequences outgrow their slot, ~1.05 accessions per
  peptide). Each `sequence → accession` mapping is stored once.
- [x] Overlap check: one binary search per pdb over the queries still left, `rest[0]` check
  first, early exit once no query is left (89% of checks decided by `rest[0]` on test6).
- [x] One pass over all intervals by default; `--passes N` groups them into N passes.

Notes:
- Backpressure from writers to workers comes from the bounded batch buffer pool: a worker
  needs an empty buffer to send a full one. The writer channels are unbounded; the pool
  size limits what is in flight.
