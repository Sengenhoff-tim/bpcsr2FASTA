# TODO

Follow-ups to the arena graph layout (`src/process_graphs/graph/protein_graph.rs`).

## Traversal

- [x] ~~Outer loop per query interval~~ reverted: one pass over all intervals by default;
  `--passes N` groups the intervals into N passes of roughly equal width (`split_intervals`).
- [x] Overlap check: one binary search per pdb interval over the queries still left
  (pdbs are sorted by lower), with a `rest[0]` check first and an early exit once no query
  is left. Measured on test6 (14k intervals): 89% of pdb checks are decided by `rest[0]`,
  binary searches 10.9 → 1.2 per call; no measurable wall time change (~7 s either way).

- [ ] **Derive weights from sequence.** Drop `mono_weight` from the node header and compute it
  from the residue codes (32-entry mass table indexed by code).
  - Check first: computed weight == stored `mono_weight` for every node on real data
    (rounding per residue vs. total, H₂O on start/end node, masses of B/Z/X/U/O/J,
    fixed mods already included in the stored weight?).

- [ ] **Multiple weights per node (variable mods).** In the recursion, loop over the possible
  node weights per edge:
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
    same table, so mods do not break dedup. (If intervals are ever split over several
    passes again, the "owner interval" idea applies: emit a sequence only in the pass of its
    lowest-mod matching variant; context-dependent mods would need a global spill set.)

- [ ] **Binned pdbs (u16 / u32, user-settable).** Store pdb intervals as bins in the arena:
  - bin width `2^k` units (1e-9 Da), `k` derived from user max and bin type → quantize by shift.
  - node intervals rounded outwards (lo floor, hi ceil), shifted query bounds rounded outwards
    per step → binned check is a superset of the exact one.
  - drop intervals with `lo > max` at conversion time, clamp `hi` (also removes the
    `i64::MAX` sentinel).
  - **exact final check** at the terminal node: accumulated exact weight vs query interval.
  - generic `B: Bin` so u16/u32 are monomorphized.
  - conversion then depends on max weight → store `k` / bin type in the `.pgarena` header and
    reject mismatching runs.

## Dedup

- [x] Buckets keep no order: a hit appends, a new sequence takes the next free slot, and only
  a full bucket replaces an entry (slot picked by hash bits 8..16, no state). No shifting;
  default `--bucket_size` 16 (cheap without shifting; evicted share at half load: k=4
  3.8%, k=16 0.08%). Slots stay initialized up front (fail early, no allocs at runtime);
  the init time is logged.
- [x] Slot/heap split 80/20 → 95/5: on test6 only 1.3% of the sequences outgrow their slot
  (> 38 residues) and there are ~1.05 accessions per peptide.
- [ ] Check the production logs: per writer `evicted (… for the heap budget)`. If heap
  evictions show up, the 5% is too small; if tables run past ~half load, consider two
  candidate buckets per sequence (needs shard/evicted mark from the primary bucket).
- [x] Writers' tables are built in parallel (one thread each): init 2.1–4.5 s → 0.26–0.46 s,
  test6 wall 5.6 s → 3.7–4.0 s, identical output. Irrelevant for production (~3 s of ~25 min).
- [ ] Remaining cost of oversized tables: test6 takes 2.4 s with 1 GB of tables vs ~3.9 s
  with 40 GB (sys time, freeing 33 GB at exit). Only sizing the tables to the expected data
  would remove it; not worth it unless small runs matter.
- [x] Each `sequence → accession` mapping is stored once (table and shard dedup).
- Backpressure from writers to workers comes from the bounded batch buffer pool: a worker
  needs an empty buffer to send a full one, so it blocks while the writers are behind.
  The writer channels themselves are unbounded; the pool size limits what is in flight.

## Threading

Current model: 1 reader → T dispatchers → T workers → 2T writers → output sink (+2
compressors); 4T + 4 threads (132 at T = 32), batch pool 2T² + 2T buffers.

- [x] Per-pass scoped pipeline: threads live for one pass (`std::thread::scope`), a pass
  ends by closing the channels, writers keep their tables between passes. Replaces the
  `Pass` drop guard, `done` channel, worker flush requests, `WriterMsg::EndPass` and the
  `Supervisor`. Measured on test6 (32 threads, identical output): wall 7.3–8.1 s → 5.2–5.4 s,
  user ~80 s → 47 s, sys ~65 s → 11 s; 4 passes 10.5 s → 8.7 s. Peak RSS unchanged (28 GB),
  so the old sys time was coordination, not table page faults; most likely the per-job
  `select!` over job + flush channels in the workers (not profiled).
- [ ] Profile the remaining time (`perf record`, test6 and a large graph) before the items
  below: are 11 s sys / 47 s user still dominated by channel traffic, or by traversal/dedup?
- [x] Thread failures end the process (`stages::exit_on`: reason to stderr, then log, exit
  code 1); `panic = "abort"` in dev/release. Unwinding a pass could deadlock: buffers
  queued for a failed writer are lost while the other writers keep the pool open. Test:
  `writer_failure_exits_with_the_reason` (child process, unwritable `tmp`).
- [ ] Fold dispatchers into workers: the frontier BFS is cheap; T mostly idle threads and a
  stage less. Workers then both produce and consume jobs, so the job queue must not be
  able to deadlock (unbounded, or keep own jobs first).
- [ ] Revisit 2T writers: T workers + 2T writers oversubscribe T cores, and every worker
  holds 2T partial batches (pool grows with T²). Try T writers, measure.
- [ ] Without `--zip`, drop the compressor threads and chunk pools (a `BufWriter` on the
  sink thread does the same).
- [ ] Single-pass `.bpcsr` input is parsed by one thread; watch it as a bottleneck on large
  inputs (see conversion stage below).

## Conversion stage

- [x] Accession ids are fixed u32 (4 bytes) everywhere, so a single-pass `.bpcsr` run no
  longer scans the file for its accessions first (5:16 of the 11:24 production run on
  7 Dec). Names are learned while reading (`AccessionNames`) and `accessions.csv` is
  written after the traversal. `metadata.bin` keeps its width byte (now always 4); with
  gzip -3 it grows ~25% vs 2-byte ids (test6: 3.82 → 4.79 MB).
- [ ] The production pass (5:37) reads the `.bpcsr` at ~50 MB/s, like the scan: check whether
  that is the disk (`cat database.bpcsr > /dev/null`) or the single-threaded parser before
  parallelizing the reader.

- [ ] Parallelize conversion (reader thread → converter workers → ordered writer); currently serial.
- [ ] Optional full arena validation on load (block headers and edge targets point at block starts),
  so a corrupt `.pgarena` errors instead of panicking.
- [ ] Support gzipped `.bpcsr` input.
