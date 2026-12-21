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

The reader follows the workers ("graphs read" = "traversal done"): the traversal is the
limit. Isoform paths mostly repeat canonical sequence, so most of the work finds peptides
already found, and the tables overflow into a 4× larger spill.

- [ ] **Timing table on the new input**: a production-style run (32 threads, production
  `--memory`) under samply with `--log_level debug`, replacing the 7 Dec table above; once
  with plain output and once with `--zip`, which gzips only the output files and costs CPU
  in the writers' drain. Check the disk space the spill needs at that size: spill files are
  always zstd-compressed (fixed `SPILL_ZSTD_LEVEL`), `--zip` does not shrink them.
- [ ] **Profile the traversal** on that run: where the 242 s go (path enumeration, hashing,
  writer inserts, channel waits) and how much of it produces duplicates.
- [ ] Then decide: more passes (`-p 2–4` cut the spill and its disk space on the old input),
  and/or changes to the traversal itself. Recheck the pdb count (see 1) while at it: with the
  traversal as the limit, pruning quality may matter now. The duplicates come from protgraph
  copying each isoform whole and re-applying every canonical variant on each copy.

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
  - Run HEAD once on A (as `merge.sh`: `--threads 16 --memory 32 -p 1 -c 30`) and digest it.
  - `bench_pass_split/digest-src` asserts the `metadata.bin` width byte, which outputs since
    18 Dec (`1ca9bbe`) no longer have: make it read plain u32 ids (or take a flag).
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
- [ ] **Production input changed on 18 Dec: isoforms now built, 8 proteins excluded.** All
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
  - Todo here: the timing table and the traversal profile on the new input are in 0; a new
    A fingerprint baseline is part of "Fingerprint the current spill + merge path" above.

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
