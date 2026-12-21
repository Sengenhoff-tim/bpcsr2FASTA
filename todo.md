# TODO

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
- [ ] Then decide: more passes (`-p 2–4` cut the spill and its disk space on the old input),
  and/or changes to the traversal itself. Recheck the pdb count (see 1) while at it. The
  duplicates come from protgraph copying each isoform whole and re-applying every canonical
  variant on each copy.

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
- [ ] Then set `protgraph_elbpcsr_pdb` in the pipeline (other repo). The data supports **2**,
  which the production pipeline already uses (1 pdb is ~0.3 s faster warm and ~20% smaller,
  but untested cold at production size). Recheck 2 vs 5 on the new input first (see 0):
  the traversal now dominates, so pruning quality may matter.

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
- [ ] **Fingerprint the current spill + merge path at full scale** (decided 21 Dec instead of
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
- [ ] **Memory model and thread guard: built and tested 21 Dec, NOT MEASURED YET**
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
  2. **measure the headroom**: peak RSS (time -v) minus the counted uses, on A (110 GiB),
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
  half of 4. is still open: every writer needs one file within the handle limit). The batch pool has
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
  - [ ] Open: errors in pass threads still `process::exit` and keep everything, whatever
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
- [ ] **Clearer error messages, round 2: committed 21 Dec (`d4f3d53`), builds, clippy
  clean, the existing tests pass; ITS OWN TESTS BELOW ARE NOT WRITTEN YET.
  1. Wrong input file: graph 1's errors say `reading graph 1 of X (not a ProtGraph .bpcsr
     file?)` (`traversal/reader.rs`). Open: a plausibility check before allocating. A FASTA
     reads `>sp|` as ~1.04e9 accessions, then `read_until(0)` buffers the whole file, and
     garbage node counts allocate GBs, before the EOF error. Bound the accession count /
     cstring length (needs the real maxima from the input). Test: a FASTA as `-g` exits 1
     with the hint, quickly and without a large RSS.
  2. `graphs.idx` and `run_params.txt` writes name their file (`writing X: …`, before bare
     io errors). The input path must be valid UTF-8 (absolute, as `graphs.idx` records it):
     checked in `open_graphs` at start-up instead of failing at the end of the run, which
     loses its output. Tests: `/dev/full` symlinked as `graphs.idx` / `run_params.txt`
     names the file; a non-UTF-8 input path (`OsStr::from_bytes`) fails before the run.
  3. Lock unsupported (`EOPNOTSUPP`, `ENOLCK` = 37 on Linux, e.g. NFS without a lock
     service): warn and run unprotected instead of failing (`staging.rs`,
     `locks_unsupported`). Test: `locks_unsupported` on both errors and not on others;
     check on a real NFS mount if one is at hand.
  4. Thread start failure at the system limit (`WouldBlock`/`EAGAIN`): hint `ulimit -u`,
     lower `--threads` (`support/threads.rs`, `spawn_error`). Test: `spawn_error` with a
     `WouldBlock` error has the hint, another error doesn't.
  5. Log file: names the working directory. Test: CLI run from a read-only directory.
  6. Errors only a bug can cause end in `(a bug in bpcsr_to_fasta: please report it with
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
