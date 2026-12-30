# TODO

1) graph reading: Find Vector allocs and replace them with scratches where its useful and possible
Input validation matters. The builder checks node counts and starting offsets, but arithmetic such as the total arena size and block-size calculations should also be checked for overflow, and the final arena size should be verified against the 32-bit addressing limit.

- [x] **Graph reading: reused scratch, no allocation from counts, checked sizes: committed
  29 Dec (`9a8e8ac`)** (clippy clean, 144 + 35 tests; mutation checks and timing done: cost
  0.6% of A's traversal, see 3). Principle: no
  limit from input sizes (an input can be anything); memory follows the bytes actually
  read, limits only from the format and our layout.
  - `binary_read`: `read_*_into` grow a vector by at most `READ_STEP` (64 Ki values) per
    read, never by a count from the file; a count beyond the file fails at its end having
    allocated about what it held. Plain and gzipped alike, no file size needed.
  - `GraphScratch` (one per `BpcsrGraphs`, `read_single_graph_with`): every section of a
    graph in reused vectors, the builder's offsets too (`ProteinGraph::build_with`); per
    graph only the arena and the `RawNode` slice remain. `read_first_accession`: the
    traversal no longer collects all accessions (a lying count of empty strings would
    have made 24 B of `String` per byte of input).
  - Checked: position/iso skip (`n_nodes × 5`), recover's pdb skip (`n_nodes × n_pdbs ×
    16` can exceed 64 bits), the builder's running total; the final arena size against
    32-bit addressing (before, only node starts); 64-bit `usize` asserted at compile time
    (`graph/layout/mod.rs`). `graphs.idx`'s path length no longer sizes an allocation.
  - Debug log: `INPUT: N MiB of scratch for reading a graph` at the end of the input (the
    headroom's "graphs in flight", not countable in advance).
  - `read_single_graph` (a scratch per graph) is test-only now; `ProteinGraph` has a short
    `Debug` (accession id, arena length, terminal: not the arena's words).
  Tests (all pass): `graphs_read_with_one_scratch_are_the_graphs_read_alone`,
  `counts_beyond_the_file_fail_at_its_end_without_allocating_them` (each header count
  u32::MAX: an error, < 4 MiB of scratch), `counts_one_beyond_the_file_fail_in_both_readers`
  (one more pdb slot ends at "end of file"; one more accession, node or edge shifts what
  follows and is refused by the offset/target checks first, also an error),
  `a_gzipped_input_with_a_lying_count_fails_at_its_end`, `a_fasta_file_is_refused_as_graph_input`,
  CLI `a_fasta_given_as_graphs_exits_with_1_and_a_hint`. Not testable: recover's pdb-skip
  overflow (needs `n_nodes` near u32::MAX, which hits end of file in the node sections
  first) and the 32-bit arena check (a 32 GiB graph): by review only.
  To do:
  1. [x] mutation checks (29 Dec, in a copy of the tree, `input::` tests): the step removed
     (`resize(count)`) → 16 GiB allocation aborts under `ulimit -v 8G` (without the limit
     the scratch-size assert fails); `read_into` not clearing → 6 tests fail;
     `read_sequences` / `read_pdbs` not clearing → 3 each; the last accession kept instead
     of the first → 3. All caught;
  2. (checked: io's "failed to fill whole buffer" becomes the EOF message in
     `BpcsrGraphs::next_graph` and `GraphReader::graph_at`, the only production callers;
     tests that call the section readers directly see the raw message)
  3. [x] timing (29 Dec; `/home/ubuntu/bench_scratch/`: `cut.txt`, `cut_a64.txt`,
     `bisect.txt`, `a.txt`, reader alone in the scratchpad `read_bench`):
     - **reader alone** (only `BpcsrGraphs` over the cut's 18,089 graphs, 5 rounds each):
       2.61 s vs 2.85 s at HEAD, **8.5% faster**, identical arenas (words and checksum);
     - **cut, whole run** (3 rounds): graphs read after 9.17 vs 8.80 s, wall 15.79 vs
       15.54 s: slower in every pair. Not code placement (`dfs` is the same 403
       instructions; with all functions 64-byte aligned the gap stays: 9.07 vs 8.63 s).
       Bisect: HEAD + the graph-reading files alone has it (9.07 vs 8.80 s);
     - **A** (2 rounds): graphs read after 86.0 / 86.1 vs 85.5 / 85.5 s (+0.55 s, 0.6%);
       wall 2:03.1 / 2:01.3 vs 2:02.0 / 2:04.1, within noise; same peptide counts.
     The cause is unknown: reading itself got faster, so it is how the graphs reach the
     workers (likely where the per-graph arenas land now that no section vectors are freed
     between graphs). Option if it matters: keep the read step (the safety), allocate the
     sections per graph again (drop the reuse), and time that;
  4. [x] scratch size: 6 MiB on the cut, 12 MiB on A (debug line), against a headroom of
     4.6 GiB at 110 GiB / 32 threads: negligible.
  - **The cut is no longer reader-bound**: its graphs arrive after ~9 s, but reading them
    takes 2.7 s; the traversal sets the pace (the "~75 s, reader-bound" was the old input
    and reader). Time reader changes with the reader alone; whole runs on A.

Ranked by importance. Basis: two production release runs on 7 Dec (`--avail_memory 110`,
T = 32, single pass, 47,715 graphs, 911.8M peptides, 1,149M accession entries, block device
read-ahead 4 MiB), both under samply with `--log_level debug`:

| Phase | 14:12, plain output | 15:47, `--zip` | Limited by (15:47) |
|---|---|---|---|
| Startup + table init | 7 s | 2.8 s init | – |
| Reading + traversal | 86 s | 160.7 s | reading, see 1 (cold page cache?) |
| Drain to the output | 76 s | 28.5 s | compressing in the senders: writers drained in 17.8–27.6 s, of that ≤ 3.1 s waiting for the output |
| Freeing the tables | 7 s | 7.2 s | still paid then: the run spills (3.2M of 912M entries evicted); now skipped when the spill fits next to the tables (Done) |
| Shard dedup | 16 s | 5.9 s | – |
| Total | 3:11 | 3:25 | |

Output with `--zip`: 12.36 GB `peptides.fasta.gz` + 1.18 GB `metadata.bin.gz` (42 GB plain);
peptide and accession entry counts equal to all earlier runs. The baseline outputs could not be
compared byte by byte: `output_…_mem110/peptides.fasta` was truncated by an aborted run at 15:46,
which also overwrote `profile_release.json.gz` (the 14:12 profile is lost).

The disk of this VM (`dd`, direct I/O: reads 61 MB/s, writes 441 MB/s) bounds reading; with
`--zip` the drain no longer waits for it.

**The table above and the measurements in 1 are from the old input.** Since 18 Dec the
production input builds isoforms and excludes 8 proteins (see 4, "Production input
changed"); the traversal, not reading, now dominates a run.

## 0. Production run on the new input (21 Dec)

A on the new input (same 16 Dec reader binary as before, `--threads 16 --memory 32 -p 1
-c 30`, 4 runs, from the sort/hash-map merge comparison):

| | old input (16 Dec) | new input (21 Dec) |
|---|---|---|
| graphs read / traversal done | 33 s | 242 s |
| peptide paths found | 1.16B | 6.67B (86% duplicates) |
| distinct peptides | 911.8M | 922.0M |
| evicted to disk | 0.48B | 3.99B |
| spill (compressed / to merge) | 15 GB / 39 GB | 66 GB / 186 GB |
| merge | 70–100 s | 75–92 s |
| wall | 1:50–2:19 | 5:11–5:38 |

Isoform paths mostly repeat canonical sequence, so most of the work finds peptides
already found, and the tables overflow into a 4× larger spill. "Traversal done" (the PASS
line) includes draining the tables to the output, see below.

**Production-style run, profiled** (21 Dec, HEAD `9037454` with line tables, production
flags: `--threads 32 --memory 110 -v 3 --max_ptms 3 -c 30 -l 500 -u 5000`, plain output,
`--log_level debug`, under samply; `/home/ubuntu/bench_new_input/plain`: log, `time -v`,
busy cores per second `cpu.txt`, profile). Wall 4:46.6, user 3196 s, sys 751 s, peak RSS
87.6 GiB, output 42.4 GB, written to disk 43.3 GB (the 66 GB of spill was deleted before
writeback). Busy cores averaged 13.7 of 32. The 18 Dec pipeline run of the same input
(Docker image of that morning) matches: traversal 4:55, ~11.7 cores on average, merge 5.7 s.
Small probes overlapped the last ~60 s of the tail, when the reader used 1.5–2 cores.

| Time | What runs | Busy cores | Limited by |
|---|---|---|---|
| 0–3 s | table setup (2.7 s) | – | – |
| 3–78 s | small graphs | ~11 | the reader thread |
| 80–160 s | large graphs (ids ~13k–23k) | ~30 | CPU: workers ~17, writers ~13 cores |
| 160–188 s | small graphs (20k graphs in 10 s) | ~12 | the reader thread |
| 188–277 s | writers drain the tables to the output | ~1.5 | disk writes |
| 277–282 s | spill merge | – | – |

- **Reader-bound phases (~105 s).** The reader (main thread) is on CPU 90–92% there, the
  workers wait for jobs (`worker.rs:49`, ~64% of their CPU in that phase is channel
  overhead). ~85% of the reader's time is in `send_jobs`, inside libc: most likely the
  futex wake per job (no kernel stacks in the profile: confirm with `strace -c`/`perf
  trace` on a small input); parsing is ~15%. 15.7M jobs for 47,707 graphs (most graphs 3–100
  jobs of ≤ 64 root edges), ~150k jobs/s in phase 1.
- **Drain tail (~90 s), disk-bound.** No worker runs after ~188 s. 42.4 GB in ~87 s ≈
  490 MB/s, the VM's write ceiling (`dd` 441 MB/s direct); the two output file threads are
  blocked in `write` ~80% of it; the writers' log: drained in 89.3 s on average, 86.1 s of
  it waiting for the output queue.
- **Batch pool is no bottleneck**: no worker waits for an empty batch (`worker.rs:85`) in
  any phase, at 256 KiB. The batch-size sweep (5) only picks a size for memory.
- **The largest graphs come last or in the middle of the file**: Q13936 (168,721 jobs),
  O43497 (153,657), Q99102 (118,030) are the last three graphs (ids 47704–47706).
- Analysis scripts (samply profile → per-phase on/off-CPU by function, file:line):
  `bench_new_input/prof.py`, `phases.py`, `reader.py`.

- [x] **`--zip` run on the same setup** (21 Dec, `bench_new_input/zip`, input cache warmed
  like the plain run's): wall **3:31.8 vs 4:46.6** plain (−75 s). The writers drain in
  23.5 s on average (max 26.7 s), 0.2 s of it waiting for the output queue, at ~31 busy
  cores (gzip, CPU-bound); plain: 89.3 s, **86.1 s of it waiting for the output queue**
  (the disk). Output 13.4 GB vs 42.4 GB; written to disk 14.3 vs 43.3 GB; user 3825 vs
  3196 s; peak RSS 86.8 vs 87.6 GiB; same counts (6,672,769,472 paths, 922,041,765
  peptides, 1,157,647,294 accession ids). Reader-bound phase unchanged (~11 cores, 0–70 s).
  On this VM `--zip` is the faster run; whether it is in production depends on that
  disk's write speed against 32 cores of gzip.
- [x] **Pipeline default `zip_output`: true** (decided 21 Dec), as `nextflow.config`
  already has it. Consumers of `peptides.fasta` are assumed to read gzip; at worst it is
  unzipped by hand. The crate gzips always now (21 Dec): `-z`/`--zip` is gone (an unknown
  argument), `--no_zip` writes plain. Open: the Nextflow module passes `--zip` for
  `zip_output: true`, which now fails: it must pass nothing for true and `--no_zip` for
  false; the local params (`thp1_test_run/params_files/*.yaml`) set `zip_output: false`.
  Bench scripts that need plain output (`digest`) must pass `--no_zip` with new binaries.
- [x] **Cheaper job dispatch: strided unit groups** (done 21 Dec, `1605ecf`). Measured
  (`bench_new_input/dispatch.txt`, `dispatch.sh`; production flags, `--zip`, alternating,
  no samply; `9037454` before vs `1605ecf`):

  | | before | strided |
  |---|---|---|
  | cut (first 18,089 graphs), traversal | 86.5 / 90.0 / 91.2 s | 9.4 / 9.4 / 9.4 s |
  | cut, wall | 1:40.7–1:44.0 | 0:20.8–0:22.5 |
  | full A, traversal | 195.5 / 192.1 s | 93.8 / 95.1 s |
  | full A, wall | 3:48.6 / 3:42.0 | 2:07.2 / 2:09.1 |
  | full A, user / system CPU | 3687, 3605 / 407, 383 s | 3394, 3429 / 115, 129 s |
  | full A, busy cores in the first 78 s | 7.5–7.6 | 29.1–29.2 |
  | jobs | 15,667,306 | 825,853 |

  Paths found (6,672,769,472), peptides (922,041,765) and accession ids (1,157,647,294)
  identical in every run; workers ran out of jobs within 0.0 s of each other (no
  straggler). Hot path: the same paths for ~6% less user CPU (worse locality from striding
  would have raised it); system CPU −70% (the per-job futex wakes). The traversal is now
  CPU-bound (~29 of 32 cores). Exact proof, if wanted: a profile comparison of `dfs` self
  time. Plan as it was: 96% of the 15.7M jobs come from the
  deep split: 1,012 graphs (≥ `DEEP_SPLIT_MIN_ROOT_EDGES` = 4096 root edges) give ~14,900
  jobs each, one per out-edge of every branching start (with isoforms nearly every start
  branches); phase 1 alone: 842 graphs, 11.98M of its 12.23M jobs. Jobs ≠ work: the
  CPU-bound phase ran 544 graphs from 0.5M jobs.
  - **Change:** a *unit* is a root edge, or (root edge, out-edge) in deep-split graphs.
    The units of a graph are built once (`Arc<[Unit]>`, ~8 B each, ~1.3 MB for the
    largest); job `k` of `J = ceil(units / 64)` takes units `k, k+J, k+2J, …`. Striding
    spreads the branches of one start and a variant-dense region over all jobs, so balance
    stays as today's; consecutive groups would put a heavy start's branches back into one
    job. `traverse_root_edges` loops over the job's units; `dfs`/`process_edge` unchanged.
    Shallow and deep split become one path. ~+40/−40 lines in `job.rs`,
    `graph/traversal.rs`, `reader.rs`; the channel, reader and workers stay.
    15.7M → ~0.83M jobs: the reader's ~57 s of sends in phase 1 should drop to ~3 s.
  - **Per-pass metric:** time from the first worker going idle to the last one done
    (today ~0: all workers drop out together at 180–190 s), so a straggler shows on any
    input.
  - **Tests:** rewrite the 11 `split` tests (`traversal/tests.rs`, `graph/tests.rs`);
    every unit covered exactly once, for graphs below and above the deep-split threshold.
  - **Correctness at scale:** paths found must stay exactly 6,672,769,472 on A (a missing
    or doubled unit changes it, while dedup would hide a doubled one in the output), plus
    distinct peptides and accession ids.
  - **Measure** (it schedules the hot path): a cut of A at a graph boundary (`graphs.idx`)
    with the first ~18k graphs (reader-bound, ~75 s), HEAD vs strided, alternating, 3 runs
    each: time until the workers finish (PASS minus the writers' drain), reader busy share.
    Then full A, production flags, 2 runs each: the CPU-bound phase (80–160 s) must not
    get slower (striding loses some cache locality), phases 1 and 3 should shrink.
    Optional: `strace -c` on the cut to confirm the reader's libc time is futex wakes.
  - **If not enough** (reader still limits, or the metric shows stragglers): one message
    per graph with pieces claimed through a shared atomic counter, shrinking towards the
    end of a graph (~+80/−50 lines, one concurrency primitive). Rejected: rayon work
    stealing (new dependency, per-thread batch state, backpressure and blocking
    `take_empty` inside tasks; ~200 lines rewritten).
- [x] **More passes: closed 29 Dec, no.** At 110 GiB A spills ~50k of each writer's 14.4M
  distinct peptides (~3.2M records, 0.35%), while every pass traverses all graphs again
  (~85 s on A). `--passes` stays for small-memory machines; the default stays 1.
- [x] **The drain: closed 30 Dec, no change.** Both candidates (C, drain in bucket order) are below the 5% bar in the C0 profile, and the lever, deflate, is spent: `--zip_level 1` is slower (disk-bound), a faster backend at level 3 would gain seconds at most (below). Was: **The drain (29 Dec): two candidates, both below the bar in the C0 profile (below); the lever is deflate.** On A the writers
  drain for ~28 s after the traversal, ~8 s of it waiting for the output queue, so the
  gain of either is uncertain; both need an A timing (drain time, user/sys CPU) and the
  peak RSS at the drain start.
  - **C, formatting buffers.** Per output batch (1 MiB of records) a writer allocates a
    fresh batch whose three Vecs grow from zero (`finish_pass` hands it over by value), a
    ~2.5 MiB plain FASTA buffer, a residue buffer, two gzip encoders (deflate state each)
    and the two compressed buffers; the merge's `group.rs` does the same. Plan: C0 profile
    (queued 29 Dec, `bench_scratch/queue/c0/perf.data`: allocation, page faults, encoder
    setup in the writers' drain; go on only if > ~5% of it); C1 emit batches by reference
    and clear them; C2 keep the FASTA and residue buffers per writer; C3 a gzip member from
    a reused raw deflate state + CRC, byte-identical to `GzEncoder` (test); C4 tests; C5
    timing. Without gzip the plain buffer is the output and can't be kept.
  - **Drain in bucket order.** `drain` follows `touched`, the buckets in the order they
    were first filled: random reads over each writer's 1.6 GiB of slots. Scanning the
    buckets in order reads them sequentially and makes `touched` unnecessary (4 B per
    bucket, the push on a bucket's first insert). Output order changes; check first that
    it is no contract (it already depends on thread timing across writers).
  - **C0 profile (29 Dec, cut, 110 GiB, gzip level default; `queue/c0/perf.data`).** Writers
    are 65% of all samples. In their drain (after 16.8 s): deflate 76.5% (`compress_inner`
    68.3%, `flush_block` 7.4%, Huffman 0.8%), kernel 14.5% (only a fifth with a user frame,
    mostly page faults inside `compress_inner`, ~2% of the drain), `drain` itself 3.4%,
    `push_fasta` + decimal 3.1%, insert 1.9%, allocator < 0.1%. **Both candidates are
    below the 5% bar:** C (buffers, encoder reuse) can save at most the faults and
    allocation, ~2–3%; drain in bucket order targets the 3.4% of `drain`. The lever is the
    compression: level (`--zip_level`) or a faster deflate backend (flate2 features
    `zlib-rs` / `zlib-ng`, byte output may differ from miniz), to be timed on A.
  - **`--zip_level` 1 vs 3 on A (30 Dec, `bench_scratch/prof/zip.txt`, 2 rounds alternating,
    abd binary):** level 1 saves ~400 s user CPU (2695 vs 3090 s) but is slower: wall
    2:03–2:06 vs 1:55–1:57, output 16.77 vs 13.59 GB, the writers' drain 33–36 vs 26–28 s,
    **25–27 s of it waiting for the output queue** (vs 4–7 s). The drain at level 3 is
    already near the disk's pace, so a faster deflate at the same size gains a few seconds
    at most. Level 3 stays.

## 1. Reading the input

**Fewer pdbs (protgraph `-elbpcsr_pdb`) is the biggest lever: no code change.** Every node
stores exactly `n_pdbs` slots of 16 B (unused ones as sentinels), so at 30 pdbs they are ~92% of
the `.bpcsr`. Measured 10 Dec on the first 1k / 5k entries of the production input
(production protgraph flags and queries, `--max_vars 3 -c 30 -l 500 -u 5000`, 32 threads,
warm page cache, 3 runs each):

| pdbs | 1k `.bpcsr` | 1k wall | 5k `.bpcsr` | 5k wall | 5k graphs read / traversal done |
|---|---|---|---|---|---|
| 1 | – | – | 159 MB | 6.1–6.3 s | 4.5 / 4.6 s |
| 2 | 42 MB | 1.5–2.0 s | 204 MB | 5.7–6.3 s | 3.9 / 4.0 s |
| 5 | – | – | 339 MB | 6.0–6.2 s | 4.3 / 4.5 s |
| 10 | 116 MB | 1.4–2.1 s | – | – | – |
| 30 (production) | 301 MB | 1.6–2.1 s | 1,465 MB | 5.9–6.2 s | 4.1 / 4.2 s |
| 50 | 486 MB | 2.0–2.1 s | – | – | – |

Peptide output identical for every pdb count (pdbs only prune). Even with 1 pdb the traversal
ends 0.1 s after the last graph: with full digestion and dense queries (38k ranges, ~36% of
500–5000 Da) coarse intervals prune as well as fine ones. Warm, the traversal is the limit, not
reading: "graphs read" is 3.9–4.5 s from 159 MB to 1,465 MB, while parsing grows with the pdbs
(2 `read_i64` per slot + a sort per node), so the reader just blocks on the bounded graph
channel and follows the workers; 1 pdb is slower than 2 because coarser pdbs prune less. With
fewer pdbs the threading below (writers, 3T threads on T cores) starts to matter. Cold on this disk (~100–190 MB/s) size is what counts: 16.3 GB → ~1.8–2.3 GB at 1–2
pdbs, reading ~86–160 s → ~10–23 s (estimate). Pipeline: `protgraph_elbpcsr_pdb` (production
30, pipeline default 100).

- **Measurements queued** (16 Dec, starting ~15:22 UTC, detached; `/home/ubuntu/bench_pdbs/queue.sh`,
  progress in `queue.log`). Results, one line per run: `builds.txt` (protgraph builds: time,
  size, tracebacks), `sparse.txt`, `cold.txt`, `dense.txt` (wall, peak RSS, `PASS timing`,
  `DONE`). Reader flags as production (`-v 3 -c 30 -l 500 -u 5000`, 32 threads); trypsin
  runs `-c 2`. Note: with `-u 5000`, the production ranges above 5000 Da (up to 7337 Da) are
  now left out with a warning instead of shrunk onto 5000. The production pipeline output
  of 11 Dec (`thp1_test_run/out/protgraph/...`, 2.3 GB) was already built with
  `-elbpcsr_pdb 2`.
The three measurements below finished on 16 Dec (queue done 16:06), all on the **old
input** (no isoforms built). Peptide counts are identical for every pdb count in each set.

- [x] **Sparse queries** (`sparse.txt`): 5k with 1/2/5/30 pdbs against all ranges,
  every 100th (383), and those narrowed to ±0.002 Da, warm, 3 runs each. The worry was that
  with wide gaps coarse pdbs prune too little; they don't: 1 pdb is fastest in every set.

  | queries | peptides | 1 pdb | 2 pdbs | 5 pdbs | 30 pdbs |
  |---|---|---|---|---|---|
  | all ranges | 52.2M | 3.4–3.6 s | 3.6–4.0 s | 4.2–4.6 s | 6.7–7.1 s |
  | every 100th | 1.12M | 2.6–2.8 s | 2.9–3.0 s | 3.1–3.4 s | 5.6–5.7 s |
  | narrowed ±0.002 Da | 115k | 2.6–2.8 s | 2.9–3.0 s | 3.1–3.3 s | 5.3–5.8 s |
- [x] **Cold reading on production size** (`cold.txt`): page cache dropped before each run,
  2 runs each. Size is what counts cold:

  | pdbs | `.bpcsr` | graphs read after | wall |
  |---|---|---|---|
  | 2 | ~2.3 GB | 29–32 s | 1:46–1:47 |
  | 5 | 3.77 GB | 46–52 s | 2:01–2:08 |
  | 30 | 16.3 GB | 179–228 s | 4:18–5:02 |
- [x] **Variant-rich / trypsin graphs** (`dense.txt`): the 200 most variant-dense proteins at
  1/2/5/30 pdbs all 64–75 s (757.7M peptides; traversal ~16–18 s, the rest is the spill
  merge), trypsin 5k at 2/30 pdbs 0.6–2.8 s (568,856 peptides): the pdb count makes no
  difference there.
- [x] **Closed 30 Dec: 2 pdbs stay** (production already uses 2; nothing to change). Was: set `protgraph_elbpcsr_pdb` in the pipeline (other repo). The data supports **2**,
  which the production pipeline already uses (1 pdb is ~0.3 s faster warm and ~20% smaller,
  but untested cold at production size). Recheck 2 vs 5 on the new input first (see 0):
  the traversal now dominates, so pruning quality may matter.
  **Rechecked 29 Dec on the production input** (queue step 7, `pdbs.txt`; protgraph 0.3.12
  build with `-elbpcsr_pdb 5`, 1620 s): 5.29 GB vs 3.19 GB at 2 pdbs; graphs read after
  111–119 s vs 85–86 s, wall 2:19–2:27 vs 1:52–1:54, user CPU +60 s; evictions alike.
  Finer pdbs prune no better here and the extra bytes cost ~30%: **2 stays.**

- If the disk stays the limit, the input must get smaller: fewer pdbs, or gzip it (read
  directly since 11 Dec).

## 2. Variant counts depend on the variant order in the input (correctness)

protgraph applies variants in file order, so out-of-order VARIANT entries undercount `VC`
(what `--max_vars` limits) on edges after a deletion. Fixed in the builder (`a4f38c4`,
VARIANTs sorted; 18 Dec input checked: 0 out of order). Reader side: VC 255 is the
reader's cap (8-bit field) and always pruned (`max_vars` ≤ 254); the reader can't detect
unsorted input (the missing qualifier is absent from `QU` too).

## 3. Variable modifications (most important feature)

protgraph builds the mods into the graph (`-vm` clones every modified node, `-fm` adds the
delta to `MW`; pdbs stay a valid superset), so the reader must not add mods itself (they would
count twice). The production `.bpcsr` is built without `-fm`/`-vm`.

- [x] **Verified** (10 Dec) on the first 1k / 5k entries of the production input
  (`DM_Bio1_EX01387_EBI_UniProt_merged.txt`), production protgraph flags and reader
  parameters, production queries, with vs without `-vm 'M:15.994915'`:

  | | `.bpcsr` | peptides | reader |
  |---|---|---|---|
  | 1k | 301 → 308 MB (+2.4%) | 9.17M → 10.54M (+15%) | 2.0 → 2.7 s |
  | 5k | 1,466 → 1,501 MB (+2.4%) | 52.2M → 67.0M (+29%) | 6.4 → 6.9 s |

  Every peptide of the run without `-vm` is also in the `-vm` output. With full digestion,
  `-vm` barely grows the input (trypsin + merging on old test6: +52%). Narrow windows
  (±0.002 Da) at m + k·15.994915 on old test6: a peptide appears only with `-vm`, for k = 1, 2.
  (Old test6 is stale: its input came from an old `sp_embl_builder` that broke 5% of the
  variant entries.)
- [x] **`--max_ptms`** (11 Dec, default 3, ≤ 254). M oxidation alone grows little (+15–29%
  peptides), but mods on common residues (phospho S/T/Y, deamidation N/Q) would blow up like
  `max_vars 6` (5k: 13.5× peptides, 11× time); set it to the search engine's max variable mods.
  - `VARMOD` features in `QU` are counted per edge while reading (`input/format/qualifiers.rs`:
    `&` at top level, `OR[alt|alt]` with `,` inside, min over alternatives like protgraph's
    `_count_feature`); `recover::paths` uses the same counter (it ignored `OR` before).
  - Per edge, not per node: exact whatever protgraph does to in-edges later. The edge is now one
    word (32 bit target | 8 bit variants | 8 bit ptms | cleave), so `max_vars` goes up to 254
    too (was 6).
  - Pruned in `process_edge`; `recover_metadata --max_ptms` for EMITTED.
  - Checked on the 1k `-vm` build (one wide 1–5000 Da query): `--max_ptms 0` = output of the
    build without `-vm`; 254 = previous binary; outputs at 0 ⊆ 1 ⊆ 2; the peptides dropped
    at 2 have 3 Ms.
## 4. Smaller open items (16 Dec)

- [x] **Dedup table share of `--memory`: kept at 80%** (16 Dec, `TABLE_MEMORY_PERCENT`).
  Spill memory now counts against `--memory` (32 KiB frame buffers instead of a streaming
  zstd encoder per shard, ~970 KiB each: 8192 shards had used ~7.8 GiB on top), so a
  spilling run peaks at 82%. Measured on A at `--memory 32`, one pass, alternating, 2 runs
  each (`/home/ubuntu/bench_pass_split/memshare.txt`):

  | Share | Wall | Peak RSS | Spill (compressed) |
  |---|---|---|---|
  | 80% | 1:58, 2:11 | 26.2–26.3 GiB | 15.25 GB |
  | 85% | 2:02, 2:14 | 27.8–27.9 GiB | 15.22 GB |
  | 90% | 2:05, 2:16 | 29.3 GiB | 15.18 GB |

  All within the limit, but no gain: A has far more distinct peptides than any share holds,
  so the spill barely shrinks (−0.4% at 90%) and the time does not improve (+3–7 s, within
  the noise). A larger share only helps runs that nearly fit in memory, at the cost of
  headroom on every run.
- [x] **Query file errors are logged** (16 Dec): `main` parses the command line, starts
  logging, then reads the query file (`Config::load`), so a bad `-q` file (missing,
  unparsable, inverted range) is in `exceptions.log` too. Only a command line clap refuses
  (exit code 2) ends before the log exists.
- [x] **Query ranges wholly outside the global bounds are left out** (16 Dec), not shrunk
  onto the bound (50–60 Da with `-l 100` used to become 100–100 and match peptides of
  exactly 100 Da). Ranges reaching beyond a bound are cut to it, as before; ranges touching
  it keep that point (the bounds are inclusive); inverted ranges are still an error. The
  run warns with the number left out, and once more if none is left; `recover_metadata -q`
  warns on stderr.
- [x] **Done 30 Dec:** A at 8 GiB (29 Dec queue step 5, `bench_scratch/queue/a8.txt`: today's frame spill and sort merge, ~82 GB spilled, 5.6G evictions) gives `peptides=922041765 ids=1157647294 fingerprint=f9fd275e1f60ec6f30c407c094239573 duplicate_sequences=0`, equal to the 21 Dec reference. Was: **Fingerprint the current spill + merge path at full scale** (decided 21 Dec instead of
  digesting all kept benchmark outputs). Fingerprints so far (`digest`: peptides, ids,
  fingerprint, duplicate_sequences): `small.txt` (`--memory 1` matrix, 40 spilled runs),
  `passes.txt`, `keep.txt` (`A_hash4_keep` = A baseline). They settle the pass split, but
  the small matrix ran before the frame spill format and the sort merge existed; the only
  fingerprinted run through today's spill/merge path is `P_vm_p1` (26 MiB spill in 8192 tiny
  files: no splitting, small groups). At scale the current path has counts only, which catch
  duplicates and wrongly merged sequences but not content errors (an id on the wrong
  peptide, a record read from a wrong offset in the sort merge's index).
  - **R1 done (21 Dec):** the 18 Dec pipeline output (pre-`1ca9bbe` build, new input, width
    byte) digested: `peptides=922041765 ids=1157647294
    fingerprint=f9fd275e1f60ec6f30c407c094239573 duplicate_sequences=0` (8:17,
    `bench_new_input/digests.txt`). `digest` now reads both `metadata.bin` layouts (by size:
    4n + 1 with the width byte). This is the reference on the new input.
  - **R2 done (21 Dec): R1 == R2.** `1605ecf` (strided dispatch, no width byte), plain
    output, same input and flags as the 18 Dec run: run 3:11.6, digest 3:40, identical
    counts and `fingerprint=f9fd275e1f60ec6f30c407c094239573`, `duplicate_sequences=0`. So
    the spill/merge path, the `metadata.bin` change and the new dispatch give byte-for-byte
    the same peptides and accessions at scale.
  - The A input and its query file were rewritten on 18 Dec, so the baseline fingerprint
    `927e579cb202b2059fd77acf4b6fc849` (911,771,710 peptides) is not a reference for a new
    run. Make a reference from the same input with an independent path: e.g. the same HEAD
    run without spilling (`--memory` large enough that nothing spills, if it fits), or a
    pre-`dd3e155` binary if it still reads the current input (`68dc951` changed parsing).
  - Kept for comparison with the old input: `bench_pass_split/A_merge_sort_1/out` (frames +
    sort merge on the 16 Dec A, never digested; 40 GB); digesting it against `927e579c…`
    is the cheap partial check. The other 17 kept outputs were deleted undigested (21 Dec);
    their logs and timings stay: `timings.txt` (pass split), `frames.txt` (spill frames vs
    streaming encoders), `merge.txt` (sort vs hash-map merge), `files.txt` (512 vs 8192
    spill files), `memshare.txt` (table share).
- [x] **Merge: sort vs hash map: keep the sort** (21 Dec). Same binary for both
  (`bench_pass_split/bin/bpcsr_to_fasta.merge`, 16 Dec; `BPCSR_HASHMAP_GROUP` set = hash map),
  so identical spill files, only the grouping differs; alternating, first method swapped each
  round (`bench_pass_split/merge_21dec.txt`, script `merge_21dec.sh`; merge phase =
  `MERGE: deduplicating` → `DONE:`). Output counts identical in every run.

  | | dense_pdb5 (4 rounds) | A, new input (3 rounds) |
  |---|---|---|
  | merge, sort | 55.5 / 56.6 / 50.8 / 54.6 s (54.4) | 91.8 / 75.1 / 80.7 s (82.5) |
  | merge, hash map | 54.2 / 54.1 / 49.6 / 50.0 s (52.0) | 74.6 / 78.3 / 87.8 s (80.2) |
  | user CPU, whole run | sort 520–529 s, hash map 580–590 s | traversal dominates |
  | system CPU, whole run | sort 72–74 s, hash map 116–120 s | sort 410–414, hash map 455–462 s |

  The hash map merges 2.4 s (4%) faster on dense_pdb5 (every round), A is noise (−17 / +3 /
  +7 s); it costs ~11% more user and ~60% more system CPU (an allocation per sequence). On
  the new input the merge is 75–90 s of a 5+ min run, so a few seconds don't matter. What
  decides is the sort's exact memory (file size + 16 B per record), which makes splitting and
  the `--memory` budget reliable; the hash map's memory per file has no bound. That argument
  is from the design: these runs don't exercise it (every spill file ≤ 31 MiB, far below a
  merge thread's share, peak RSS equal). A hash table over the (hash, offset) records would
  be as predictable and skip the O(n log n) sort, but could save 2–4 s at most: not worth
  it. 16 Dec A runs for reference (old input): `bench_pass_split/merge.txt`.
- [x] **Production input changed on 18 Dec: isoforms now built, 8 proteins excluded.** All
  A numbers above (911.8M peptides, fingerprint `927e579c…`, the timing table at the top)
  are from the old input. Same 16 Dec reader binary, old → new input (21 Dec):
  47,715 → 47,707 graphs, 1.16B → 6.67B peptide paths, 911.8M → 922.0M distinct peptides,
  traversal 33 s → 4:05; `.bpcsr` at 2 pdbs ~2.3 → 3.19 GB (protgraph statistics: nodes
  31.2M → 43.8M, edges 93.5M → 131.5M).
  - Cause, intended: builder `54de2a3`/`78bf1e5` let protgraph build isoforms (and apply the
    5,656 isoform-specific VARIANTs it skipped before).
  - Excluded on purpose (`thp1_test_run/exclude_accessions.txt`): titin, MUC16 and six more
    proteins, with six ENST entries; their peptides are missing from the output. Reason:
    protgraph's `-elbpcsr` export is quadratic in the nodes.
  - Closed 21 Dec: the follow-ups are the timing table and traversal profile (0) and a new
    A fingerprint baseline ("Fingerprint the current spill + merge path" above).

## 5. Input validation (planned 21 Dec)

Probed with the HEAD build on an empty `.bpcsr` (21 Dec). Today an empty query file, a
query file with no range inside `-l`..`-u` and a 0-byte `.bpcsr` each warn, write an empty
output and exit 0; negative ranges are accepted, `NaN` becomes 0 Da, `inf` ~9.2e9 Da;
`-u 10000000000` overflows (Da × `WEIGHT_FACTOR` wraps: `600,700` is reported "wholly
outside 0..10000000000"); `--memory 0` is accepted. The production query file passes all
rules below (38,284 rows, 698–7337 Da, none negative or inverted).

Done 21 Dec (steps 1–7, uncommitted at the time of writing): 120 unit + 32 integration
tests pass, clippy and fmt clean. Deviations from the plan: `plan_passes` became a
`PassPlan` (count + filter per index) without its own test (it holds one `usize`);
`tests/pipeline.rs` `intervals_without_matches…` keeps `-100..-50`: the random graphs
have pdb slots unbounded above (`(x, i64::MAX)`), so any high range overlaps one and finds
peptides; only a range below 0 is sure to match nothing (library level, below the CSV
validation; commented there). Implementation plan (agreed 21 Dec; everything but the batch
pool, which waits for its measurement). One commit per step, the suite after each: 1+2, 3, 4+5, docs. ~+150 lines
incl. tests in 8–9 files; nothing touches the traversal.

- [x] **1. Strict query CSV** (`config/queries.rs`): header exactly `lower,upper` (empty
  file: "… is empty"; otherwise "expected the header `lower,upper`, found `…`"); exactly
  two fields per row (the csv crate refuses others while `flexible` stays off: test it);
  each value finite and within `0..=MAX_DA`, lower ≤ upper. Rows read with `records()` +
  `position().line()`, so every error names its line (`line 7: NaN is not a mass in Da`).
  No ranges at all, or none left within `-l`..`-u`: an error in `read_query_csv` itself,
  so `recover_metadata -q` shares it; *some* ranges outside stays a warning (production
  drops 473). `MAX_DA = i64::MAX / WEIGHT_FACTOR` (9,223,372,036 Da) next to
  `WEIGHT_FACTOR` in `model/interval.rs`: any value up to it converts without overflow.
- [x] **2. Command line** (clap, exit 2): `-l`/`-u` `value_parser!(i64).range(0..=MAX_DA)`
  (also in `recover_metadata`); `--memory` `RangedU64ValueParser::<usize>::new().range(1..)`.
- [x] **3. Empty input stops the run**: the query checks run in `Config::load`; the
  `.bpcsr` check in `open_graphs` (`input/source.rs`) reads the first byte through
  `open_bpcsr` (decompresses gzip too): 0 bytes → "the input X is empty: no graphs". Both
  run in `main` before `run()`, whose first steps create the output directory
  (`OutputSink::spawn`) and allocate the dedup tables (`Traversal::new`, `run.rs`): a
  failed check leaves only the log, no output directory, no table memory. The
  "holds no graphs" warning in `run_passes` stays for library callers.
- [x] **4. Zero peptides found: a warning** in `main` after `DONE` ("no peptide of the
  input falls into the query ranges"); there is none today.
- [x] **5. `--passes`: no cap.** Nothing breaks at large counts: per pass, empty input,
  1000 passes 0.23 s, 100000 ~0.2 ms each plus one INFO line each; the cost is a full
  search per pass, which is the user's choice. Only `plan_passes` (`run.rs`) builds a
  `Vec` of all filters up front (~24 B each: ~100 GB at `u32::MAX`): a pass count plus the
  filter per index instead, `run_passes` iterates `0..count`.
- [x] **6. Tests.**
  - `config/tests.rs`: empty file, header only, wrong/reordered header, extra column, a
    row with 3 fields, `NaN`, `inf`, `-inf`, negative, above `MAX_DA` (errors name the
    line); none within bounds is an error, some outside fine (existing test); `-l=-1`,
    `-u 9223372037`, `--memory 0` refused, `-u 9223372036` accepted.
  - `tests/cli.rs` `run_errors_exit_with_1…`: `empty.csv`, header only, `nan.csv`,
    `negative.csv`, wrong header, all ranges outside (`-l 5`), 0-byte `.bpcsr`, empty
    gzip `.bpcsr`: exit 1, the reason on stderr and in the log, and **no `out/` at all**
    (stricter than today's "no peptides.fasta").
  - `bad_command_lines_exit_with_2`: `--memory 0`, `--lower_bound=-1`,
    `--upper_bound 9223372037`.
  - `query_ranges_outside…`: one range outside plus one inside (success, warning, right
    peptides); all outside moves to the exit-1 test.
  - New: a range matching nothing → success, empty output, the zero-peptides warning.
  - `tests/pipeline.rs` `intervals_without_matches…` uses `-100..-50` below the
    validation: a positive range that matches nothing instead.
  - `plan_passes` with a huge count allocates nothing up front.
- [x] **7. Docs**: README query file section (strict: header exactly `lower,upper`, two
  columns, finite, 0–9,223,372,036 Da) and exit codes (the empty-input errors); `-q` help
  says the format is strict.
- [x] **`--batch_kib`** (21 Dec; built and tested after the sweep): hidden flag, 16–4096 KiB, default 256 (`DEFAULT_BATCH_KIB`; sweep extension
  21 Dec, traversal: 256 KiB 93.2–95.0 s over 4 runs, 512 KiB 90.3/93.0 s, 1 MiB
  92.5/92.2 s, peak RSS +0.5/+1.5 GiB, counts identical: plateau from 256 KiB, kept);
  replaces `BATCH_MEMORY_PERCENT` and the 16/256 KiB
  clamp (`TraversalParams.batch_budget` → `batch_bytes`). Tests: the CLI range and hidden
  help, `batch_buffers_and_shards_stay_within_their_bounds`.
- [x] **Inline batch records, flush on the fit check** (21 Dec). `WorkerBatch` was two
  Vecs (sequences, 24-byte `RecRef`) split 50/50 and sent at `byte_len >= batch_bytes`:
  the record half overflowed and doubled, so a buffer held ~1.25–1.5x `batch_bytes`,
  uncounted. Now one `Vec<u8>`, each record `hash(8)|acc(4)|len(u16)|seq`; the worker
  sends the batch when the next record doesn't fit (`fits`, cold `make_room`), so a buffer
  never grows (an empty one takes any record; > 65,535 packed bytes is an error naming
  `--upper_bound`). The pool is exactly `count × batch_bytes`, and 14 instead of 24 header
  bytes put ~1.45x the records into a batch of the same size. Hot path on the cut
  (`bench_new_input/inline.txt`, `inline2.txt`, 3 rounds alternating each): traversal
  9.2–9.4 s both, output digest equal (`64ca5ffff021`); user CPU +2% with four
  `extend_from_slice` per record, gone with one header write (345.1 vs 347.2 s, within
  run-to-run spread: the old layout alone measured 338–346 s); `dfs` 470 → 403
  instructions. Open: with more records per batch, 128 KiB may now be on the plateau
  (re-measure 128 vs 256 KiB on A when the machine is free).
- [x] **Table share: use `--memory` fully** (decided 29 Dec): a run that is given memory
  uses it; a cap tuned to A would be an arbitrary, input-specific number. The +4–6 s the
  larger tables cost on A (measured below) are more than won back by huge pages.
- [x] **Huge pages for the dedup tables** (29 Dec, `support/huge_pages.rs`): `tags` and
  `entries` are allocated, `madvise(MADV_HUGEPAGE)` on their whole 2 MiB pages, then filled
  (advice only applies to untouched pages; mimalloc doesn't align large blocks, so the range
  is rounded). This VM, like Ubuntu's default, has THP `enabled=madvise`: before, the tables
  got no huge pages at all. Full A, production flags, 110 GiB, alternating
  (`bench_memory/thp.txt`, `thp.sh`), counts identical:

  | | wall | traversal | user CPU | sys CPU | allocated in | huge pages at 60 s |
  |---|---|---|---|---|---|---|
  | huge pages (2) | 1:53.2, 1:53.3 | 83.3, 84.0 s | 3021, 3026 s | 70.9, 69.5 s | 0.63, 0.83 s | 99 GiB |
  | 4 KiB pages (2) | 2:30.3*, 2:13.2 | 111.7*, 94.1 s | 3369, 3391 s | 143.9, 145.7 s | 3.60, 3.67 s | 3 GiB |

  *`plan_r1` was slow throughout (reading too); `plan_r2` matches the 21 Dec plan runs
  (2:10–2:11). So −17 to −20 s wall (−13%), traversal −10%, user CPU −10% (TLB misses on
  random table access), sys CPU halved, allocation −3 s. Faster than the old 80% tables
  (2:04–2:07). Peak RSS unchanged (104.9 vs 105.2 GiB). Systems with THP `never` get the old
  behaviour (the advice is ignored, logged once at debug).
- [x] **Reorder map counted** (29 Dec): `REORDER_BATCHES_PER_THREAD = 4` batches of 3 MiB per
  thread in the output reservation (336 MiB → 624 MiB at 32 threads); measured at most
  118–124 batches at 32 threads in the huge-page runs.
- [x] **Memory model and thread guard: closed 30 Dec** (the table accounting, its last part, staged 30 Dec; headroom constants kept). **Built and tested 21 Dec, measured 21 Dec (below)**
  (`config/memory.rs`, `MemoryPlan`; steps 3–4 below). Tables = `--memory` − batch pool −
  spill buffers (writers × 16 shards × 32 KiB) − read-ahead (5 × 4 MiB) − output queues
  (80 batches × 3 MiB) − headroom; `TABLE_MEMORY_PERCENT` and `SPILL_BUFFER_PERCENT` are
  gone. Headroom PROVISIONAL: 256 MiB + 32 MiB/thread + 3% of `--memory` (~95% tables at
  110 GiB / 32 threads; ~400 MiB of tables for the fixtures' 1 GiB / 2 threads). Guard:
  less than `MIN_TABLE_BYTES_PER_WRITER` (16 MiB) per writer → explicit `--threads` is an
  error naming `max_threads`, detected ones are lowered with a warning, < 1 thread is an
  error. `RunParams::from_cli` returns `Result` (main: before the input is opened). Log:
  one `MEMORY:` line. To do:
  1. ~~build, test, clippy~~ done 21 Dec (`the_tables_get_what_the_rest_leaves`,
     `too_many_threads_for_the_memory_are_refused_or_lowered`,
     `memory_too_small_for_one_thread_is_an_error`). Checked on the cut: `--memory 1
     --threads 64` stops before reading ("at most 6 threads fit"); 16 GiB / 8 threads
     logs tables 15080 MiB (92.0%), headroom 1003 MiB, peak RSS 14.4 GiB (the cut fills
     too little of the tables to say anything about the headroom). Read-ahead counted as
     `DEPTH + 1` blocks (the reader fills one while 4 wait); the output reservation is an
     upper bound (a file queue entry holds one of a batch's two parts);
  **Measured 21 Dec** (`bench_memory/memory.txt`, `memory.sh`, runs/*/rss.txt; plan =
  working tree, fixed80 = `d816078`; every run status 0, counts identical per input):

  | run | tables | peak RSS (of `--memory`) | peak in | evicted | spill | wall |
  |---|---|---|---|---|---|---|
  | A 110 GiB plan (2) | 95.1% | 102.8 GiB (93.4%) | drain | 3.05M | 153 MiB | 2:10.4, 2:10.9 |
  | A 110 GiB fixed80 (2) | 80% | 86.8 GiB (78.9%) | drain | 14.7M | 687 MiB | 2:04.2, 2:06.9 |
  | dense 16 GiB plan (2) | 84.2% | 14.7 GiB (92.0%) | merge | 521.5M | 11.2 GB | 0:37.4, 0:35.4 |
  | dense 16 GiB fixed80 (2) | 80% | 14.1 GiB (88.0%) | merge | 533.3M | 11.2 GB | 0:36.2, 0:37.0 |
  | A 8 GiB plan (1) | 71.4% | 6.5 GiB (80.9%) | traversal end | 5.59G | 82.3 GB | 8:01 |
  | A 8 GiB fixed80 (1) | 80% | 7.3 GiB (91.3%) | traversal end | 5.51G | 81.5 GB | 9:15 |
  | A 110 GiB plan, 64 threads (1) | 92.8% | 102.5 GiB (93.2%) | drain | 3.83M | 188 MiB | 1:56 |

  - **Safe:** every peak RSS stays below the counted sum (tables never touch all their
    heap), so the headroom (1.5–5.7 GiB) went unused in every run; the closest margin is
    dense at 16 GiB, 1.3 GiB left, in the merge (tables alive + the merge's ~1 GiB).
  - **No gain on A, a small cost:** 4.8x fewer evictions, but A spills little anyway
    (687 → 153 MiB); wall +4–6 s: allocating 18 GiB more (+1 s), sys time +10–40 s
    (page faults), drain +2 s (larger tables to scan). Dense: −2% evictions, same wall.
    Same as the 16 Dec share test (80/85/90%): larger tables only help runs that nearly
    fit. A 8 GiB: plan 74 s faster, but one run each and confounded (fixed80 had 198 KiB
    two-Vec batches); re-measure before reading anything into it.
  - **Reorder map larger than guessed:** at most 114–121 formatted batches at 32 threads,
    190 at 64 (~3–4 per thread, not ~1 per sender): up to ~360 / 570 MiB at 3 MiB each,
    uncounted. Count it (e.g. 4 × threads batches in the output reservation) or bound it.
  - **64 threads on 32 CPUs was faster** (traversal 82.6 vs 92.7 s, wall 1:56 vs 2:10,
    one run): worth a thread-count sweep (32/48/64/96) on A.
    **Swept 29 Dec with huge pages** (HEAD 70aeb24, A at 110 GiB, 2 rounds, alternating;
    `/home/ubuntu/bench_threads/sweep.txt`). Mean wall / traversal done:

    | threads, writers/thread | wall | traversal | tables |
    |---|---|---|---|
    | 32, 2 (default) | 1:54.8 | 85.3 s | 94.8% |
    | 48, 2 | 1:53.6 | 83.2 s | 93.6% |
    | 64, 2 | 1:52.7 | 82.0 s | 92.1% |
    | 96, 2 | 1:55.6 | 81.7 s | 88.6% |
    | 32, 4 | 1:57.3 | 85.0 s | 94.3% |

    All runs gave the same counts. With huge pages the gain from oversubscribing mostly
    vanished: 64 threads save ~2 s (1.8%) for 1.5 GiB more batch pool; 96 traverse no
    faster but lose it in the drain; 4 writers per thread are slower. **Closed 29 Dec:**
    defaults stay: one worker per processor (`available_parallelism`, the detected count
    when `--threads` is not given) and 2 writers per thread.
  - Step 4 (tables freed before the merge): on A the merge needs ~14 MiB, so the tables
    stay (5.5 GiB left); at 8 GiB both builds free them. Fine as is.

  2. **Headroom on A measured 29 Dec** (`bench_scratch/headroom.sh`, `headroom.txt`,
     `headroom/r*/rss.txt`: RSS every second from smaps; 2 runs, identical counts; the
     WRITER debug line now logs each table's heap). The smaps "hg" split is unusable
     (huge-page-advised mappings hold 1.2–2.5 GiB besides the tables: the allocator puts
     other blocks there), so: rest = RSS − slot arrays (64 × 1584 MiB = 101,376 MiB,
     written in full at allocation).

     | phase | RSS | rest |
     |---|---|---|
     | traversal (10–85 s) | 103,023–103,494 MiB | 1,647–2,118 MiB |
     | **peak: drain start (88–89 s)** | 104,926 / 104,967 MiB (102.5 GiB) | 3,550 / 3,591 MiB |
     | end | 102,560 MiB | 1,184 MiB |

     At the peak the rest is: table heaps 1,152 MiB (18 MiB per writer of the 83 MiB
     budget: 4.1 GiB of the tables' share unused on A), the tables' per-bucket arrays,
     NOT counted (`counts` + `evicted` 2 B per bucket = 218 MiB; `touched` grows by
     doubling to ~8 MiB per writer = ~512 MiB), the counted buffers (≤ 1,204 MiB) and
     ~0.5–1.7 GiB else (writers' formatting buffers and gzip states in the drain,
     allocator, stacks). **Headroom use ≤ ~2.4 GiB of 4.66 GiB; peak RSS 93.2% of
     `--memory`** (corrected: first written as 95.3%, MiB read as GiB). The 256 MiB + 32 MiB/thread part (1.28 GiB) alone covers the likely
     value; the 3% (3.3 GiB) is the margin.
     **Beyond A at 110 GiB, measured 29 Dec** (`bench_scratch/headroom2.sh`,
     `headroom2.txt`, `headroom2/*/rss.txt`, RSS every 0.5 s, phases from the log; all
     status 0, counts as known: A 922,041,765 / cut 197,486,955 / dense 757,707,282):

     | run | headroom | peak RSS (of `--memory`) | peak in | RSS − slots at the peak |
     |---|---|---|---|---|
     | A 110 GiB (2) | 4659 MiB | 93.2% | drain start | 3.5 GiB (heaps 1.15) |
     | dense 16 GiB (2) | 1771 MiB | 89.4–89.8% | merge (tables kept) | 1.9–2.0 GiB (merge ~1 GiB) |
     | A 10 GiB (1) | 1587 MiB | 80.8% | traversal | 1.2 GiB (heaps 0.3) |
     | cut 10 GiB (1) | 1587 MiB | 82.1% | merge (tables kept) | 1.4 GiB |

     In every run at least 1.6 GiB of `--memory` stays unused at the peak, and what the
     headroom covers (RSS − slots − heaps − per-bucket arrays − counted buffers) is at most
     ~1 GiB at 32 threads, usually less: the counted buffers are rarely all resident.
     **Decided 29 Dec: keep the constants** (comments in `defaults.rs` now cite these
     measurements instead of "PROVISIONAL") (larger tables gave no gain on A, so there is
     nothing to win by shrinking the headroom). The cut stands in for A's traversal and
     drain (same rest at 10 GiB), not for its merge (A spills 82 GB and frees the tables,
     the cut 3 GB and keeps them). **Many threads at small memory, measured 29 Dec**
     (queue step 4, `threads64.txt`, 64 threads, 10 GiB, 128 writers × 37,135 buckets):
     peak RSS cut 7391/7502 MiB (72–73%), A 7303/6926 MiB (68–71%): the 32 MiB per thread
     keeps more free than at 32 threads. **A at 8 GiB** (step 5, `a8.txt`): peak 6420/6259 MiB
     (76–78%), wall 8:09 (plain output) / 6:52; **fingerprint equals the 21 Dec reference**
     (922,041,765 peptides, 0 duplicates).
     **A, B, D of the scratch list (per-node `Vec` in `encode_seq`, `graphs.idx` growth,
     `intern(&str)`): staged 29 Dec, build passes alone (145 tests).** Reader alone on the
     cut (5 rounds each): 2.38 vs 2.60 s at `9a8e8ac`, another 8.5% faster, identical arenas.
     **Table-array fix: built and tested 29 Dec** (146 tests, clippy clean; mutations:
     repeats allowed, capacity dropped at the drain, per-bucket bytes not counted: all
     caught, the last after a literal-number assert was added). **Timed on A** (`bench_scratch/a2.txt`,
     4 rounds vs staged HEAD+A,B,D; one fix run an outlier at 2:08.8 / traversal 99 s): wall
     the same, user CPU +30 s (~1%, 3106–3122 vs 3068–3095 s) in every run: the separate
     `evicted[b]` read on a bucket's first insert (disproved below). `Bucket { count, evicted }`
     in one array (the flag in the count's cache line), timed in the 29 Dec queue (step 2,
     `bench_scratch/queue/timing.txt`, 3 rounds): user CPU still +35 s (3116–3121 vs
     3069–3090 s), wall the same. Then with abd's bucket count (per-bucket bytes not counted,
     `queue2.sh`, `timing2.txt`, 3 rounds rotating): abd 3088–3097 s, bucket layout with abd's
     count 3120–3137 s, bucket layout 3109–3126 s; traversal 85.1–85.3 / 85.8–86.6 /
     85.9–86.1 s. **Not the bucket count (nor its +6% evictions): the code change costs ~1%
     user CPU, ~0.7 s of traversal, no wall.** Not located: `insert` is smaller (0xbad vs
     0xc15 bytes) and `writer_loop` is now inlined into its thread closure; to find it, a
     perf comparison of the writers' `insert` (abd vs bucket) on A. **Profiled 30 Dec**
     (`bench_scratch/prof/`, perf -F 999, 2 runs each): the extra CPU is the writers' insert
     path (insert + the libc compare it calls: +29 s per run, +2.8%) and table setup in the
     main thread (kernel, +5.5 s: `vec![Bucket::default(); n]` writes every page, the old
     `vec![0u8; n]` was zeroed lazily); dfs/xxh64 net +6 s, noise. The `find` loop's machine
     code is identical in both; its time is the cache miss on the entry after a tag match,
     so the extra is memory stalls, likely the per-bucket state at 2 B instead of 1 B (read
     on every insert, 4 KiB pages). Candidate: the eviction flag in the count's top bit
     (one `u8` per bucket as before, zeroed lazily; bucket size then at most 127), not tried:
     the separate-array version kept the 1 B count and cost the same. **Decided 30 Dec:
     layout reverted to abd's** (`counts`, `evicted`, `touched` growing as needed), **the
     accounting kept**: `BUCKET_BYTES` = 10 (count, flag, `touched` at twice an entry, as it
     grows by doubling; repeats only after a heap eviction empties a bucket); test
     `buckets_to_drain_stay_within_their_capacity` dropped. Build, tests, mutation and A
     timing vs abd: `bench_scratch/acct/` (`log.txt`, `timing.txt`): built, clippy clean, 145
     tests, mutation caught; **A, 3 rounds alternating: a tie.** User CPU 3087–3097 (abd) vs
     3087–3094 s, wall 1:57.1–1:57.3 vs 1:54.9–1:57.3 (abd_1 an outlier at 2:07.4, traversal
     97.7 s, the first run after two overlapping aborted ones), 1,771,811 vs 1,790,904
     buckets, evictions 3.50M vs 3.17M (+10%, no cost), **peak RSS 103.9 vs 105.0 GiB**. Heaps at the drain
     start (new log): 1152 MiB over 64 writers, max 18 MiB.
     Was: written 29 Dec, NOT BUILT (`dedup_table.rs`): `BUCKET_BYTES` = 6
     (count, eviction flag, `touched` entry) per bucket inside the tables' share (~0.6%
     fewer buckets); `touched` allocated for every bucket up front, kept across drains
     (`mem::take` dropped its capacity each pass), and free of repeats (a bucket that
     evicted is listed already: `n == 0 && !evicted[b]`), so it never grows. SIZING logs
     "MiB buckets". Test `buckets_to_drain_stay_within_their_capacity` (11 inserts into a
     1-slot bucket with no heap: listed once, capacity unchanged), `config_from_budget`
     extended. Hot path: one more load (`evicted[b]`) on a bucket's first insert only;
     time on A after building. Then the same on the dense graphs at
     16 GiB (closest margin on 21 Dec), A at 4–8 GiB and 64+ threads before changing the
     constants.
     Before: **measure the headroom**: peak RSS (time -v) minus the counted uses, on A (110 GiB),
     the 200 dense graphs, a small `--memory` (e.g. 4 GiB) and many threads; set the three
     constants with a margin. Until then the 95% may be too much: an OOM kill leaves no
     message (watch RSS against `--memory` on the first production runs);
  3. measure the gain on A: spill volume, evictions and wall with ~95% vs 80% tables;
  4. the end of the traversal: `memory − table_budget` is now small, so the merge frees the
     tables (~7 s) whenever anything spilled; check that this is fine or count it.
  Also in 2.: log the largest size of the output thread's reorder map (`early` in
  `sink_loop`, unbounded; guess ≤ ~one batch per sender, ~192 MiB at 32 threads); count or
  bound it if it is large.
  Not counted (on purpose, check in 2.): the zstd compressor per writer, gzip encoder
  state per sender during the drain, kept graphs (reserved from the tables as before).
- [x] **Batch pool: measured static size, tables get the rest** (21 Dec: 1. sweep, 2.
  `--batch_kib` default 256, 3.–4. `MemoryPlan`, see the two items above; the spill-file
  half of 4., every writer needs one file within the handle limit, done 29 Dec, `3936fe7`). The batch pool has
  `2·t² + 2·t` buffers; today their size is 5% of `--memory` / buffers, clamped to
  16–256 KiB (`BATCH_MEMORY_PERCENT`, `MIN/MAX_BATCH_BYTES`). The 5% is neither a cap (the
  16 KiB floor overrides it: `--memory 1` with 1000 threads allocated 2,002,000 buffers,
  31 GiB RSS; 10000 threads 98 GiB after 10 s, still allocating) nor reserved (the tables
  take 80% regardless), and production never reaches it (32 threads: 2112 × 256 KiB =
  528 MiB of 5.5 GiB).
  1. Measure the batch size: 16, 32, 64, 128, 256 KiB on A, production flags (32 threads,
     110 GiB), alternating, 2 runs each; traversal time and busy cores. Bench-only env var
     in a separate build. Not a speed question: the profile (0) shows no worker waiting
     for an empty batch at 256 KiB; pick the smallest size that doesn't slow the
     CPU-bound phase (80–160 s).
     **128 vs 256 measured 29 Dec** (queue step 6, `batch.txt`, 2 rounds alternating, bucket
     layout): 128 KiB user CPU 3152 s vs 3106–3114 s, traversal 86.5 vs 85.2–85.7 s, wall
     +1–4 s, although it gives 0.25% more buckets and 2.4% fewer evictions. **256 stays.**
  2. Set the size statically (`BATCH_BYTES`); the pool is buffers × size, exact. Drop
     `BATCH_MEMORY_PERCENT` and the clamp.
  3. Tables = `--memory` − pool − spill buffers − headroom, instead of a fixed 80%. The
     headroom (graphs in flight, allocator) stays a chosen number: the one real guess.
     The log states the shares; `--threads` help and the README document that the pool
     grows with threads² and is taken from the tables.
  4. If the tables would get nothing (or too little to hold a bucket per writer): an
     explicit `--threads` is an error naming the most threads this `--memory` holds; a
     detected count is lowered to it with a warning. Same for spill files: every writer
     (2 per thread) needs one within the handle limit (`n_shards` is `.max(1)`, ignoring
     it). More threads than processors: a warning only.
     **Spill-file guard done 29 Dec** (`3936fe7`):
     `run_params::threads_within_file_handles`, test `threads_need_one_spill_file_per_writer`.
     Also 29 Dec (`0cae444`): the log is flushed before a pass thread's `process::exit` (`flush_log`,
     the `WorkerGuard` kept in `support/logging.rs`); child test
     `a_pass_thread_exit_flushes_the_log`.
  - Not here: the pool is quadratic because it holds one buffer per (worker, writer) pair;
    a per-writer pool would remove that, but changes the traversal's batching (hot path).
  - **Why quadratic, and why it stays (21 Dec).** A buffer is one channel message for one
    writer (a peptide's writer is fixed by its hash), so a fixed size `B` keeps the channel
    cost per record constant at any thread count: the quadratic memory buys throughput
    that scales. All buffers become resident (every pair gets traffic; 1000 threads ×
    16 KiB measured 31 GiB). Pool `(2t² + 2t) × B`:

    | threads | 16 KiB | 64 KiB | 256 KiB |
    |---|---|---|---|
    | 32 (production) | 33 MiB | 132 MiB | 528 MiB |
    | 128 (64-core, SMT) | 516 MiB | 2.0 GiB | 8.1 GiB |
    | 256 (128-core, SMT) | 2.0 GiB | 8.0 GiB | 32 GiB |
    | 512 (2 × 128-core, SMT) | 8.0 GiB | 32 GiB | 128 GiB |

    Memory grows with cores too, so the pool's *share* grows only linearly: `2t·B / g` at
    `g` GiB of `--memory` per thread. At 2 GiB/thread and 256 KiB: 0.8% (32 threads),
    3.1% (128), 6.3% (256), 12.5% (512); at 64 KiB a quarter of that, ≤ 3% on any current
    CPU. So on hardware sized as usual it balances; the case that doesn't is a small
    `--memory` with many threads (a 16 GB task seeing 256 cores, `--memory 1` with 1000
    threads): that is what the guard in step 4 is for, not the growth itself.
  - Alternatives weighed (21 Dec), none needed for current hardware:
    - **Cap the writers** (e.g. `min(2t, 64)`): pool `t × W`, linear; sizing only, messages
      stay `B`. Costs: the drain runs on ≤ 64 threads (disk-bound anyway), more traffic
      per table (writers ~5% busy at 32 threads, ~20% at 256 on 64 writers). The change
      to make if nodes with 128+ threads need 128–256 KiB batches.
    - **One buffer per worker, partitioned at send** (slices of a shared buffer): linear
      and small, but a slice is `B/2t`, the same per-record traffic as tiny buffers, plus
      a partition pass over every record and buffers held by the slowest writer. Hot path.
    - **Shared per-writer buffers** (lock or atomic append): contention on every one of the
      6.7e9 peptides of a run. Rejected.
  - Spill files grow with threads as well: 16 shards × 2t writers (8192 files at 256
    threads); the handle limit cuts the shard count (larger files, no failure). Belongs to
    the same guard (step 4).
- [x] **Partial output: stage the run in `outdir/.incomplete/`, rename at the end**
  **Done 21 Dec** as planned (`output/staging.rs`, `OutputDir`): lock, fresh staging,
  spill in `.incomplete/tmp`, commit = remove old `run_params.txt`, remove the old outputs
  not rewritten, rename, `run_params.txt` last. Tests:
  `output_files_appear_only_when_the_run_completes` (failed rerun keeps the old output,
  leftover staging removed, format switch both ways leaves no stale files),
  `an_open_output_directory_locks_out_a_second_run`; each caught its mutation (no stale
  removal, no `Drop` cleanup, no lock, no leftover removal). **fsync dropped** (21 Dec):
  it cost +8.2 s on the cut (2.9 GB gzipped; wall 21 → 30 s), estimated +20–35 s on full
  A gzipped and +45–60 s plain (most output is written in the run's last 30 s, so still
  dirty: `dirty_expire` 30 s, background flush at ~12 GB). It only protected against a
  power loss / kernel crash within ~30 s of the end (README documents it; Nextflow reruns
  after such crashes anyway). `writer_failure_exits_with_the_reason` moved to
  `traversal::tests::a_writer_that_cannot_spill_exits_with_the_reason`: `run()` recreates
  the staging, so an integration test can no longer make the spill directory unwritable.
  The plan as it was:
  (planned 21 Dec). Today `OutputSink::spawn` creates `peptides.fasta`/`metadata.bin` with
  `File::create`, which truncates a previous run's files at once; `write_run_files`
  (`accessions.csv`, `graphs.idx`, `run_params.txt`) runs *before* the merge, so
  `run_params.txt` does not mean complete. Anything stopping the run after the sink
  starts leaves truncated files under final names (a plain FASTA prefix looks valid) and
  the spill in `outdir/tmp` (66 GB on the new input): a corrupt `.bpcsr` mid-file, a full
  disk, a spill file failing its checksum or counts, `process::exit` from a pass thread
  (`support/threads.rs`, no cleanup), kills (OOM killer, SIGTERM, Nextflow time limit),
  aborts. A failed rerun destroys the previous good output: happened on 7 Dec (see the top).
  Nextflow publishes only successful tasks; the risk is manual runs.
  - **Start:** remove a leftover `outdir/.incomplete/` (killed or exited run; one log
    line), create a fresh one. The previous run's files in `outdir` are not touched.
  - **During:** the sink, `write_run_files` and the spill (`.incomplete/tmp/`) write there
    instead of `outdir`: path changes only.
  - **End** (after the merge, `sink.finish()`, spill removed): `fsync` every file (waits
    for the remaining dirty data, a few seconds on a plain run; without it a power loss or
    kernel crash could leave renamed files short), then: (1) remove `outdir/run_params.txt`;
    (2) remove old outputs this run doesn't replace (the other format's `.gz`/plain files,
    `graphs.idx` if none was written); (3) `fs::rename` the data files into `outdir`;
    (4) rename `run_params.txt` **last**; (5) remove the empty `.incomplete/`. Renames on
    one filesystem move only directory entries: no copy, milliseconds for 42 GB, atomic
    replace (Linux; Windows once the files are closed). `.incomplete/` is inside `outdir`,
    so always the same filesystem; a cross-device error (someone mounted or symlinked it
    elsewhere) fails clearly, never falls back to copying.
  - **Invariant:** `run_params.txt` present ⇒ every file beside it belongs to that run. A
    crash between (1) and (4) leaves no `run_params.txt`: detectably incomplete.
  - **Errors:** an error returned drops the handle, whose `Drop` removes `.incomplete/`
    (best effort, frees the spill). `process::exit`, kills, aborts leave it to the next run.
  - **Code:** `output/staging.rs` (~60 lines): `Staging::create(outdir)`, `dir()`,
    `commit(files)` (fsync, then the steps above), `Drop` cleanup; `run()` passes
    `staging.dir()` where it passes `outdir` today; `commit` replaces the final
    `remove_dir_if_exists(&tmp)`.
  - **Tests:** a run failing mid-way leaves no final names and no `.incomplete/`; a failed
    rerun keeps the previous complete output; a leftover `.incomplete/` is removed by the
    next run; a plain run after a `--zip` run leaves no `.gz` behind.
  - Alternative rejected: a timestamped directory per run (changes the layout for
    Nextflow, `recover_metadata`, tests and scripts; disk grows 13–42 GB per rerun;
    collisions within a second; stale vs. running leftovers indistinguishable). A history
    of manual runs is a timestamped `-o` in the calling script.
- [x] **Keep the staging directory when spill data is corrupt** (done 21 Dec). Errors
  reading a spill file back (zstd checksum, cut record, fewer bytes or records than the
  writer counted) carry the `merge::CorruptSpill` context:
  `error: merging the spill files: spill file X is corrupt: <why>`. `run()` then calls
  `OutputDir::keep` (warning with the size) instead of removing `.incomplete/`; other
  errors remove it (logged with its size).
  Before, a corrupt file found while grouping (returned error) was deleted while one found
  while splitting (process exit) was kept. Test: `corrupt_spill_files_are_named_and_marked`
  (6 cases, both readers; mutations caught), `a_kept_staging_directory_stays_until_the_next_run`.
  Not tested: `run()`'s branch itself (no way to corrupt a spill file inside one `run()`).
  - [x] Done 29 Dec (see "A pass thread's exit removes the staging directory"): errors in pass threads still `process::exit` and keep everything, whatever
    the cause: a writer failing on a full disk leaves up to 66 GB of spill until the next
    run. One rule would need the exit path to know the staging directory (or the pass
    threads to return their errors instead of exiting).
- [x] **Error tags rejected** (21 Dec): prefixing every error with its step's log tag
  (`error: INPUT: …`) was built and reverted. The context chain already names what failed
  (file, graph, line, spill file), the log shows the step before the error, pass threads
  could only say `PASS` without the pass, several tags were arbitrary (`KEEP`, `SIZING`,
  `END`), and `to_string()` of `run()`'s errors returned only the tag. Instead the vague
  messages were made to name their object. A split by who must act (user input,
  resources, bug), e.g. as exit codes, would serve scripts better if ever needed.
- [x] **The cause of a failure reaches the user, not its consequence** (21 Dec). Before, a
  full disk while writing `peptides.fasta` ended as `writer 3 thread failed: output thread
  stopped early`: the file thread's bare `No space left on device` (no file named) was
  never joined, and the writer exited first. Now `support::Failure`: the output and output
  file threads record their error before their channel closes, and a sender finding it
  closed reports it (`output thread failed: output file thread failed: writing
  …/peptides.fasta: No space left on device`); file writes name their file. Pass threads
  failing only because another stopped return `StoppedEarly`; `exit_on` waits
  `STOPPED_EARLY_GRACE` (2 s) before reporting one, so the thread with the cause reports
  and exits first. Spill writes say `spill directory`/`spill file`. Tests:
  `a_failing_output_file_is_reported_to_the_senders` (`/dev/full` symlinked as
  `peptides.fasta`), `closed_channels_report_the_cause`,
  `a_pass_thread_that_stopped_early_lets_the_cause_report` (child process); each caught
  its mutation (no record, no grace). Hot path (the worker's send error branch): see the
  timing in `bench_new_input/errmsg.txt`.
- [x] **Long flags only, help texts reworked** (29 Dec; built, clippy clean, all tests pass;
  staged on its own, the staged tree checked alone). Both binaries: `-g -q -o -v -c -l -u -p` gone (recover
  too); every help says what the value is (unit, range), then what changing it does;
  `--max_missed_cleavages` no longer claims "at most 3" (that was the default). Tests
  switched to long flags; `cli_refuses_missing_out_of_range_and_old_arguments` checks the
  short flags are refused. README: tables without the short column, examples (the old one
  still had `-z`). External scripts using short flags break: the Nextflow module (check
  together with `--no_zip`), `bench_*/*.sh` (old binaries there still take them).
- [x] **A pass thread's exit removes the staging directory** (29 Dec; built, clippy clean,
  all tests pass; the child test caught the hook call removed). `run()` sets `support::on_pass_exit` (guard dropped at its end); `exit_on`
  reports, then runs the hook: `StagingCleanup::after_failure(is_corrupt_spill(e))`, the
  rule `run()` applies to returned errors (keep on a corrupt spill, else remove). The hook's
  mutex lets one failing thread at a time report and exit, so a second (a writer failing
  after the directory went, a `StoppedEarly` after its grace) neither reports a consequence
  nor ends the process mid-removal. Removal retried on `DirectoryNotEmpty` (other threads
  still create spill files). Only a kill or an abort on panic leaves the directory now.
  Tests: `a_pass_thread_exit_runs_the_hook_of_the_run` (child process, hook set and
  dropped), `the_exit_cleanup_removes_or_keeps_the_staging_directory`. The cleanup's `OUTPUT:
  removed …` line is no longer lost at the exit: the log is flushed after the hook (29 Dec,
  `0cae444`).
- [x] **Clearer error messages, round 2: committed 21 Dec (`d4f3d53`); its tests written
  and passing, committed 29 Dec (`0f825c3`)**: `a_fasta_given_as_graphs_exits_with_1_and_a_hint`,
  `a_failing_graph_index_write_names_the_file`, `a_failing_run_record_write_names_the_file`,
  `an_input_path_that_is_not_utf8_is_refused_at_once`,
  `missing_file_locks_are_told_from_other_lock_errors` (`locks_unsupported` now
  `pub(super)`), `a_thread_refused_at_the_system_limit_gets_a_hint` (`spawn_error`
  `pub(super)`), `a_working_directory_without_write_access_is_named` (skips as root).
  1. Wrong input file: graph 1's errors say `reading graph 1 of X (not a ProtGraph .bpcsr
     file?)` (`traversal/reader.rs`). A FASTA read `>sp|` as ~1.04e9 accessions and
     garbage counts allocated GBs before the EOF error: solved without bounds from the
     input by the graph reader (`9a8e8ac`, memory follows the bytes read). Test: a FASTA
     as `--graphs` exits 1 with the hint.
  2. `graphs.idx` and `run_params.txt` writes name their file (`writing X: …`, before bare
     io errors). The input path must be valid UTF-8 (absolute, as `graphs.idx` records it):
     checked in `open_graphs` at start-up instead of failing at the end of the run, which
     loses its output. Tests: `/dev/full` symlinked as `graphs.idx` / `run_params.txt`
     names the file; a non-UTF-8 input path (`OsStr::from_bytes`) fails before the run.
  3. Lock unsupported (`EOPNOTSUPP`, `ENOLCK` = 37 on Linux, e.g. NFS without a lock
     service): warn and run unprotected instead of failing (`staging.rs`,
     `locks_unsupported`). Test: `locks_unsupported` on both errors and not on others.
  4. Thread start failure at the system limit (`WouldBlock`/`EAGAIN`): hint `ulimit -u`,
     lower `--threads` (`support/threads.rs`, `spawn_error`). Test: `spawn_error` with a
     `WouldBlock` error has the hint, another error doesn't.
  5. Log file: names the working directory. Test: CLI run from a read-only directory.
  6. Errors only a bug can cause end in `(a bug in bpcsr2fasta: please report it with
     exceptions.log)` (`support::BUG`): empty output batch, accession bytes not a multiple
     of 4 (sink, spill record), `metadata.bin` incomplete, peptide without accessions.
     Existing tests match substrings, so they should still pass.
  README example error changed to graph 3 (graph 1 now carries the hint).
- [x] **Lock the output directory** (done 21 Dec, `std::fs::File::try_lock`, `flock` on
  Linux; CLI test `a_run_into_a_locked_output_directory_exits_with_1`): two runs into the same `outdir` would remove each
  other's `.incomplete/` (today already each other's `tmp`). Take `flock` on `outdir/.lock`
  at start (before touching `.incomplete/`), held for the whole run; a second run fails at
  once with "another run is using X". The lock dies with the process, so a killed run
  never leaves a stale lock (unlike a lock *file* checked for existence). Windows: an
  exclusive open of the lock file. Test: a second run into a locked `outdir` exits 1 and
  touches nothing.

## Deferred and ideas

Not planned; kept for when they come back.

- **Duplicate paths (deferred 29 Dec).** Each writer gets ~104M peptides, 90M of them
  duplicates (A: 6.67G paths for 922M distinct peptides), so most traversal work is thrown
  away. Assumed cause: protgraph copies each isoform whole and re-applies every canonical
  variant on each copy (unmeasured). The input is outside this reader's control; if it
  comes back, first count whether the duplicates are within a protein's isoforms or across
  proteins (offline, no code change). The pdb recheck belongs to section 1.
- **`--sort weight|sequence` (idea 29 Dec, not planned).** Spitballed, no code.
  - **Constraints.** Duplicates are known only after the drain (and the merge for spilled
    entries), so sorting needs a step that sees everything. The header id is the position
    of the peptide's first accession id in `metadata.bin` (`recover_metadata` relies on
    it), so a batch can only be formatted once all smaller keys are counted: concatenating
    pre-formatted weight bins does not work. Weight = weight of the letters (dedup is by
    letters; with `-vm` one record stands for several masses), recomputed from the
    sequence with a code→mass table (`i64`, 1e-9 Da; ~25 lookups), not stored in the spill
    (+~30% spill size). The residue codes stay alphabetical (decided 29 Dec): packed bytes
    already compare in sequence order, and codes ranked by mass would give no weight order
    (ranks keep the order of residues, not their distances: AW 257.12 Da has rank sum 21,
    KK 256.18 Da 24).
  - **Favoured design: spill cells by (sort-key range × hash part).** With `--sort`, every
    drained entry goes to disk; evicted entries to the cell of their key range and hash
    part, final (non-evicted) ones to per-writer key-range files. Equal sequences share
    key and hash, so dedup stays local to a cell. The hash keeps cells balanced: key
    splitters may be rough (from the query intervals or a sample; prefix cells are ~60x
    skewed, weight is concentrated at 1000–2500 Da), and an oversized cell is split by
    more hash bits without losing order. The merge goes range by range: dedup and sort
    each cell in parallel, then k-way merge the range's cells (exact order) or concatenate
    them (weak order: the one design where weak is cheaper). Ids reserved per range in key
    order (a hand-off, like the reorder map at range granularity), formatting parallel.
    Cost: every record written to disk once (at 110 GiB that is new: ~8–10 GB zstd; est.
    2:00 → ~3:00), W × H spill files per writer (e.g. 16 × 4 = 64, ~4,100 at 64 writers:
    must fit the handle limit, the spill-file guard lowers threads), their 32 KiB buffers
    counted (~128 MiB). Effort ~600–1000 lines with tests; risk in the merge's memory
    accounting and the ordered hand-off; check against the fingerprint.
  - **Rejected or worse:** routing the spill by key range alone (loses the hash's equal
    shard sizes: skewed cells break the merge memory plan and parallelism); hash until
    the dedup, then ordered bins with an exact histogram (writes evicted records twice,
    which doubles the dominant I/O at small memory: A at 8 GiB spills 82 GB); sorting
    (key, location) indices (random reads over the spill on a 61 MB/s disk, or ~15 GB of
    index for the in-memory entries); a prefix tree of all sequences (billions of nodes;
    useful only as the router, i.e. the key ranges); a separate post-sort tool (simplest,
    no core change, but a full extra pass over the 42 GB plain output and double disk
    space). Open question that decides a lot: does the consumer need exact order or only
    rough weight bins?

## Done

- [x] **Unused pdb slots are (-1, -1), not `i64::MAX`** (16 Dec): protgraph writes NaN as
  8 bytes of `0xff`. The reader only dropped `i64::MAX` slots, so every unused slot became an
  interval [-1, -1] (6.4% of the slots at 30 pdbs, in 12% of the nodes; 1 slot in 1.3% of
  the nodes at 2 pdbs), letting a path pass when its mass so far was in a query shifted by
  1e-9 Da, and a peptide 1e-9 Da above a query's upper bound be emitted. Now (-1, -1) is
  dropped and any other negative bound refused; the fixtures write (-1, -1), so the tests
  cover the real format (3 tests failed on the old reader). 5k at 30 and 2 pdbs, production
  queries: identical output, traversal time unchanged (4.9–5.0 s at 30 pdbs).
- [x] **Passes split by sequence hash** (16 Dec): every pass searches all intervals and keeps
  the sequences whose re-mixed hash falls into its share (`traversal/worker.rs` `pass_of`),
  so each sequence is deduplicated in exactly one pass, exact for any graphs. The mass split
  (`split_intervals`) wrote a sequence with several masses (`-vm`) once per pass: 92k–354k
  duplicates on the 5k `-vm` build. 1, 10 and 100 passes give the same fingerprint; every
  pass repeats the search (~0.4 s per pass on the 1k sample), so `--passes` only helps runs
  that spill a lot.
- [x] **Graphs kept in memory between passes** (16 Dec, default, `--no_keep_graphs` to turn
  off): the first pass keeps the parsed graphs, later passes take them from memory. The
  memory (file size × 1.15, gzip × 4) is reserved from the tables' share with a warning
  giving its share of `--memory`; graphs outgrowing it are dropped with a warning. A, 4
  passes: 2:15 → 1:50.
- [x] **Spill memory within `--memory`** (16 Dec): a 32 KiB buffer per spill file, compressed
  as independent zstd frames by one compressor per writer, instead of a streaming encoder
  per file (~970 KiB each, ~7.8 GiB for 8192 files beyond `--memory`). A at `--memory 32`:
  peak 33.8 → 26.2 GiB, 2:19 → 1:58, spill +4%. 16 files per writer by default (512 at
  16 threads, as fast as 8192), within the handle limit and 2% of `--memory`.
- [x] **Exact merge memory, sort-based grouping, splitting** (16 Dec): each spill file ends
  with its record count and decompressed size (a skippable zstd frame); the merge groups a
  file by sorting a 16-byte (hash, offset) index (8% less CPU than the hash map, same wall
  time: the merge is bound by writing the output), so a file needs exactly its size + 16 B
  per record (`EXPANSION_ESTIMATE` is gone). Files larger than a merge thread's share are
  split by a salted sequence hash until they fit, so a spill never fails for lack of merge
  memory; only copies of one sequence larger than all merge memory are refused.
- [x] **Spill counts in memory, zstd checksums** (18 Dec): the counts of each spill file come
  from `ShardSet::finish` through the pass reports instead of a trailing skippable frame read
  back before the merge (no trailer, no directory walk; `tmp/` never outlives the run). Every
  frame carries zstd's content checksum; with the merge's checks against the counts, damaged
  frames, cut files and missing frames are all errors. dense_pdb5 (`--memory 16`, 11 GB
  spilled), 3 alternating runs each: wall 93.2 → 92.3 s, writers 14.8 → 15.0 s, merge
  78.1 → 77.2 s, all within run-to-run noise (±5 s); output identical.
- [x] **High-level tests** (16 Dec): `tests/invariants.rs` (oracle, partly spilled runs,
  heavy duplication, bounds, long peptides, passes, kept graphs, forced splits),
  `tests/cli.rs`, `tests/recover_metadata.rs`; mutation checks for the pdb bound, evicted
  buckets, the pass hash and the split.
- [x] **Code layout refactor** (11 Dec, see `refactor_plan.md` and the README's "Code
  layout"): a directory per stage with a logic-free `mod.rs` and an orchestrator; thread
  bodies in `threads/`, apart from the logic; tunables in `config/tuning.rs` (now `config/defaults.rs`) with their
  reasons, `--zip_level`, the thread count detected by default; GraphSource/GraphStream,
  WriterWrapper and bin_writer dropped; narrow `pub`; unit tests per directory.
- [x] **Root-edge jobs instead of frontier + dispatchers** (11 Dec, `79868b3`): the reader
  splits each graph into jobs of 64 root edges (`TraversalJob::split`) and sends them straight
  to the job queue; a worker steps over each root edge with `process_edge`, then runs the DFS.
  `frontier.rs`, `dispatcher.rs`, the graph channel, T threads and `jobs_per_graph` are gone.
  A/B timing on the 20k build: traversal done at 33.0 s vs 31.8 s with the frontier (noise).
- [x] **Big graphs also cut below the root** (11 Dec): graphs with ≥ 4096 root edges
  (`DEEP_SPLIT_MIN_ROOT_EDGES`) get one job per out-edge of each branching start, so one heavy
  start does not run alone at the end of a pass. Static, in the reader: no worker sends jobs.
- [x] **Query index for the pdb check** (11 Dec): `QueryIndex` maps 1 Da buckets to the first
  query reaching them; the binary search it replaces was 33% of worker time with the
  production query file.
- [x] **Tables leaked when the spill fits next to them** (11 Dec, `27d869c`): the spilled shard
  bytes × `EXPANSION_ESTIMATE` are compared with memory minus the table budget; if they fit, the
  tables stay allocated and the shard dedup gets that remainder.
- [x] **Run parameters in the outdir** (11 Dec, `4bb84cb`): `run_params.txt` (limits and merged
  intervals, exact); `recover_metadata` uses them unless flags or `-q` override.
- [x] **SPOS/EPOS for nodes without a position** (11 Dec, `623510b`): taken from the first
  located top-level feature of the in-edge's qualifiers.
- [x] **`NPEPTERM`/`CPEPTERM` nodes** (11 Dec, `b03988e`): traversal test with a residue-less
  node in the path; it is passed like any node.
- [x] **Gzipped `.bpcsr` input** (11 Dec): detected by the gzip magic, decompressed in the
  read-ahead thread (multi-member). `graphs.idx` offsets count decompressed bytes;
  `recover_metadata` reads gzipped input forward only.

- [x] **Recoverable construction info** (10 Dec): every run writes `graphs.idx` (offset of each
  graph in the `.bpcsr`, 12 B per graph); `recover_metadata` reads the graphs of selected
  peptides again and lists each path that spells them (isoform accession, positions, missed
  cleavages, VC, VARMOD count, mass, emitted, qualifiers), as the original implementation
  (`1f8b98a`, `metadata.rs`) wrote per peptide. Metadata ids checked: `pg|s:c` owns the ids
  at byte `1 + 4·s` (contiguous on the 1k output, and in `read_output` of the tests).

- [x] **`.pgarena` removed** (10 Dec): every pass reads the `.bpcsr` directly. On the 5k
  partition the arena was the same size (1,453 vs 1,466 MB; the pdbs dominate both), one pass
  took the same time from either (5.7–6.5 s vs 5.9–6.1 s, warm cache), and conversion cost an
  extra full read + write. Gone: `process_graphs/io/arena_io`, `graph_conversion.rs`.

- [x] Parallel `--zip`: each sender gzips its formatted batch (fasta and metadata) as a gzip
  member of its own (`OutputSender::format`); the file threads only write. test6 with `-z`
  (32 threads, 20 GB): 3.6–3.7 s → 2.4–2.7 s, decompressed output identical, `gzip -t` ok,
  size about the same. An empty `peptides.fasta.gz` gets one empty member.
- [x] Tables are not freed at the end when nothing spilled (`Traversal::finish`,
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
- [x] `ReadAhead` (`input/read_ahead.rs`): a thread reads the input in 4 MiB blocks (4 ahead)
  while the parser works; replaces the 8 KiB `BufReader`.
  Together with the kernel read-ahead (4 MiB): reading 154 s → 86 s.
- [x] Pass timing at `--log_level debug`: `PASS timing` (graphs read, traversal done, writers
  done) and per writer drain time and time waiting for the output.

- [x] Accession ids are fixed u32 (4 bytes) everywhere; a single-pass `.bpcsr` run no longer
  scans the file for its accessions first (5:16 of the 11:24 production run on 7 Dec). Names
  are learned while reading (`AccessionNames`), `accessions.csv` is written after the
  traversal. `metadata.bin` is plain u32 ids (no width byte); with gzip -3 it grows ~25%
  vs 2-byte ids (test6: 3.82 → 4.79 MB).
- [x] `--log_level info|debug`: info logs what the run did (input, passes, a progress line per
  minute, output); debug adds sizing, per-writer stats, pass timing and one line per graph.
- [x] Heap budget and evictions checked on production: 0 heap-budget evictions, 3.2M evicted of
  911M (0.35%). Two candidate buckets per sequence are not needed.
- [x] Profiled production with samply (release build with debug info, copied out of `target/`,
  `--unstable-presymbolicate`); results above.
- [x] Per-pass scoped pipeline (`std::thread::scope`), writers keep their tables between
  passes. test6: wall 7.3–8.1 s → 5.2–5.4 s, sys ~65 s → 11 s.
- [x] Thread failures end the process (`support/threads.rs`, `exit_on`: reason to stderr, then log, exit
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
