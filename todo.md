# TODO

Ranked by importance. Basis: two production release runs on 7 Dec (`--avail_memory 110`,
T = 32, single pass, 47,715 graphs, 911.8M peptides, 1,149M accession entries, block device
read-ahead 4 MiB), both under samply with `--log_level debug`:

| Phase | 14:12, plain output | 15:47, `--zip` | Limited by (15:47) |
|---|---|---|---|
| Startup + table init | 7 s | 2.8 s init | – |
| Reading + traversal | 86 s | 160.7 s | reading, see 2 (cold page cache?) |
| Drain to the output | 76 s | 28.5 s | compressing in the senders: writers drained in 17.8–27.6 s, of that ≤ 3.1 s waiting for the output |
| Freeing the tables | 7 s | 7.2 s | still paid: the run spills (3.2M of 912M entries evicted), so the tables are freed for the shard dedup, see 1 |
| Shard dedup | 16 s | 5.9 s | – |
| Total | 3:11 | 3:25 | |

Output with `--zip`: 12.36 GB `peptides.fasta.gz` + 1.18 GB `metadata.bin.gz` (42 GB plain);
peptide and accession entry counts equal to all earlier runs. The baseline outputs could not be
compared byte by byte: `output_…_mem110/peptides.fasta` was truncated by an aborted run at 15:46,
which also overwrote `profile_release.json.gz` (the 14:12 profile is lost).

The disk of this VM (`dd`, direct I/O: reads 61 MB/s, writes 441 MB/s) bounds reading; with
`--zip` the drain no longer waits for it.

## 1. End of the run

- [ ] **Profile the drain with `--zip`** (`profile_release_zip.json.gz`): how much of the
  28.5 s is deflate in `OutputSender::format` vs formatting; whether the 64 writers or the
  queue to the output (≤ 3.1 s waiting) are the limit. A faster deflate backend
  (`flate2` with `zlib-rs`) or level 1 would be the next levers.
- [ ] **Freeing the tables still costs 7 s**: production always spills a little (0.35%
  evicted), so the skip (see Done) never applies there. The shard dedup only needs memory
  for the spill (768 small files, 5.9 s), far less than the 70% it is budgeted. Options:
  size the shard dedup budget from the spilled bytes and leak the tables whenever that fits
  next to them; or drop the tables on a background thread while the shard dedup runs.
- Without `--zip` nothing is left on this VM: 42 GB at the disk's write speed.

## 2. Reading the input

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
fewer pdbs the threading below (B, writers, 4T threads on T cores) starts to matter. Cold on this disk (~100–190 MB/s) size is what counts: 16.3 GB → ~1.8–2.3 GB at 1–2
pdbs, reading ~86–160 s → ~10–23 s (estimate). Pipeline: `protgraph_elbpcsr_pdb` (production
30, pipeline default 100).

- [ ] **Sparse queries**: 5k with 1 vs 30 pdbs against ~1% of the ranges (and a narrow
  targeted set). With wide gaps between queries, coarse pdbs prune less and the traversal
  could enumerate nearly every path below the upper bound. Decides between 1 and 2–5.
- [ ] **Cold reading on production size**: full production input at 2–5 pdbs vs 30, page cache
  dropped (root) or a file not read recently; confirms the estimate above. Also the protgraph
  build time at full size.
- [ ] **Variant-rich / trypsin graphs**: repeat on a partition with the densest variant
  proteins (P35555 465 variants, Q12809, P51787) and on a trypsin build (merged nodes, fewer
  edges to the end), where remaining-weight intervals are less continuous.
- [ ] Then set `protgraph_elbpcsr_pdb` in the pipeline (expected 2–5).

- [ ] Split the 154 s → 86 s gain between the kernel read-ahead (`blockdev --setra 8192`, most
  of it per observation) and the `ReadAhead` thread: run commit `63f25bb` (no thread) with the
  kernel setting. The kernel setting does not survive a reboot (udev rule).
- [ ] **Reading took 160.7 s at 15:47 vs 86 s at 14:12**, same read-ahead (4 MiB, checked).
  Unconfirmed guess: at 14:12 part of the 16.3 GB input was still in the page cache from the
  12:58 run; at 15:47 runs in between had allocated 80–88 GB and evicted it (~100 MB/s cold
  vs ~190 MB/s). Measure both explicitly: cold (`echo 3 > /proc/sys/vm/drop_caches` as root)
  and warm (`cat database.bpcsr > /dev/null` first). Until then compare only phases that
  don't read.
- If the disk stays the limit, the input must get smaller: see 5 (gzipped input).

## 3. Variant counts depend on the variant order in the input (correctness)

`VC` (what `--max_vars` limits) counts the VARIANT entries in an edge's `QU`. A deletion is an
edge that skips residues (no node of its own). A variant that starts directly after it gets
in-edges copied from the skip edge, *including its qualifiers*: 141 → W carries
`del142 & R→W 143`, VC = 2. This is correct: the path applies both. Each path counts the
variants it applies (deletion only 1, substitution only 1, both 2).

**But protgraph processes the variants in file order and does not sort them by position**
(`_sort_entry_features` only groups by type). If the following variant comes first in the
file, the deletion copies only its in-edge's qualifiers: 141 → W gets `del142` only, VC = 1.
That path applies 2 variants but is counted as 1, and the annotation lacks the substitution.
Reproduced with P29033 (Missing 142, R→W 143) in both orders: same edges, only VC/QU of the
combined edge differ. Deletion chains behave the same way.

- Production input (`DM_Bio1_EX01387_EBI_UniProt_merged.txt`): 225 deletions directly followed
  by a variant, all in order, 0 reversed. Not affected now, but 12,501 of 137,478 VARIANT lines
  are out of position order elsewhere (7,030 proteins). So a sample deletion added in the wrong
  place would be undercounted silently.
- [ ] **`sp_embl_builder`: write the VARIANT entries of each protein sorted by start position.**
  Fixes VC and the annotation.
- [ ] Check in the pipeline (or at reader start): warn if a protein's VARIANT entries are not
  sorted, since the reader can't detect it (the missing qualifier is absent from `QU` too).
- Longest chain of adjacent variants in production: 3 (6 proteins). Full production
  `.bpcsr` (93.5M edges): VC 0: 93,238,834; 1: 283,302; 2: 315; 3: 15; nothing higher.
  Pathological in principle: k adjacent single deletions give O(k²) skip edges (VC up to k)
  and 2^k paths through the region; `max_vars` bounds that only while VC is correct. With
  reversed order the chain edges all show VC = 1, and the limit stops working there. VC 255
  is the reader's cap (8-bit field) and always pruned (`max_vars` ≤ 254). VAR_SEQ is not counted in VC (only `-pcsr_ftc` features, default VARIANT; the
  `QU` string omits VAR_SEQ).

## 4. Variable modifications (most important feature)

protgraph builds the mods into the graph (`annotate_ptms.py`, protgraph 0.3.12):
`-vm 'M:15.994915'` clones every M node with its edges; the clone's `MW` includes the delta
and its in-edge's `QU` gets `VARMOD[pos,M:15.994915]`. `-fm` adds the delta to `MW` without
cloning. pdbs are computed over the whole graph (clones included, no limit on mods), so they
stay a valid superset. The reader therefore must not add mods itself (they would count
twice). The production `.bpcsr` was built without `-fm`/`-vm`.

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
  - `VARMOD` features in `QU` are counted per edge while reading (`shared::qualifiers`:
    `&` at top level, `OR[alt|alt]` with `,` inside, min over alternatives like protgraph's
    `_count_feature`); `recover::paths` uses the same counter (it ignored `OR` before).
  - Per edge, not per node: exact whatever protgraph does to in-edges later. The edge is now one
    word (32 bit target | 8 bit variants | 8 bit ptms | cleave), so `max_vars` goes up to 254
    too (was 6).
  - Pruned in `process_edge`; `recover_metadata --max_ptms` for EMITTED.
  - Checked on the 1k `-vm` build (one wide 1–5000 Da query): `--max_ptms 0` = output of the
    build without `-vm`; 254 = previous binary; outputs at 0 ⊆ 1 ⊆ 2; the peptides dropped
    at 2 have 3 Ms.
- [ ] **protgraph limitation: adjacent Ms are never oxidized together.** `_apply_varmod`
  (`annotate_ptms.py`) clones all M nodes in one batch and links each clone only to the
  *original* neighbours (in-edges from the original predecessor, out-edges to the original
  successor), so there is no clone → clone edge. In MM only one M can be oxidized; DDMMMPIDLGEK
  and FYNMMTKTQMFIR (3 M, two adjacent) are not found at k = 3, MDPMNIWDDIITNR (Ms apart) is
  found at k = 2. Not fixable in the reader: the paths are missing from the graph.
  - Fix upstream: after cloning, add an edge clone(a) → clone(b) for every original edge a → b
    where both ends were cloned (same qualifier rules as the other cloned edges).
  - Check with `recover_metadata` on a `-vm` run: a peptide with MM should list a path with
    `PTMS = 2` covering both.
  - Until then such peptides are missing at those masses whatever `--max_ptms` allows.
- [ ] **protgraph bug: a clone's in-edges lose their qualifiers.** `_apply_varmod` gives each
  clone in-edge `[VARMOD]` only instead of the in-edge's qualifiers plus VARMOD, and mods run
  after variants and digestion (`graph_generator`: features → digest → `annotate_ptms`). So an
  oxidized M reached over a variant edge (V → M, or a deletion skipping onto an M) has VC 0: it
  escapes `--max_vars` and its annotation lacks the variant. 1k `-vm` build: 312 of 24,135
  clone in-edges lost VC 1 → 0, in 106 of 1000 graphs (+69 lost other qualifiers);
  e.g. A6NH00 `VARIANT[69:69,V -> M]` → clone edge `VARMOD[?:?,M:15.994915]`, VC 0.
  - Fix upstream: clone in-edge qualifiers = in-edge qualifiers + VARMOD (same as the
    out-edges, which do copy theirs). Not repairable in the reader: the original edge can't be
    matched reliably (variant nodes have no position).
- [ ] Check `NPEPTERM`/`CPEPTERM` mods: they add nodes with an empty sequence. (Recovery
  already passes such nodes; the traversal treats them like any node.)
- [ ] `recover_metadata` needs the run's queries and limits for EMITTED: write the run
  parameters into the outdir so it can read them itself.
- [ ] `SPOS` is unknown when a path starts on a variant node (protgraph sets no `PO` there);
  could be derived from the edge qualifier's location.

## 5. Gzipped `.bpcsr` input (only where reading is disk-bound, as on this VM)

- [ ] Less to read; one decompression thread delivers several hundred MB/s.

## Low: simplifications, little effect on run time

- [ ] **Code layout refactor**: see `refactor_plan.md` (stages, a logic-free `mod.rs` and an
  orchestrator per directory, threads apart from logic, tunables in one file, user choices as
  arguments, system values detected at runtime).

- [ ] **Replace frontier + dispatchers by root-edge chunks** (decided 11 Dec). The only reason
  to split a graph is the tail where everyone waits for a last big graph. Big graphs are big
  because they have many starts (full digestion: the root links to every start, a start reaches
  ≤ ~31–90 residues), and every graph with ≥ 10·T root edges stops the BFS at the root: on 5k
  the frontier was jobs ≈ root degree (median 770, p10 358, max 6,329). The BFS only goes deeper
  on small graphs, where it over-splits (≥ 320 jobs for < 1 ms of work, more with more
  threads); a single start never explodes (few variant/mod sites per window).
  - Job = `(Arc<graph>, root edge range)`, a fixed chunk of ~64 starts (independent of T): a
    35k-residue graph → ~550 jobs, a small graph → 1. The reader thread creates the jobs (one
    header word per graph) and sends them straight to the job queue; a worker steps over each
    root edge with `process_edge`, then `traverse_depth_first` as now.
  - Removes `frontier.rs`, `dispatcher.rs`, `spawn_dispatchers`, the graph channel,
    `jobs_per_graph`, T threads and a path `Vec` per job (~50M jobs on production, dispatchers
    ~200 CPU-s). No wall-time gain while reading is the limit; it matters once fewer pdbs make
    reading fast (5k warm: graphs read 3.9 s, traversal done 4.0 s).
  - First measure the tail risk of not splitting at all with the probe (single-threaded time of
    the largest graph; 20k, variant-rich proteins, `-vm` with high limits), then A/B against
    the current pipeline on the 20k build.
- [ ] Revisit 2T writers: writers use ~8 CPU-s each (formatting included), ~5% busy over a
  160 s pass, so 2T adds no insert throughput; fewer writers mainly shrink the batch pool
  (2T² + 2T buffers) and the 2T partial batches each worker keeps. Floor: ≥ T writers, since
  the end-of-pass drain (format + deflate, 28.5 s with `--zip`) runs one thread per writer.
  Measure warm on the 20k build together with B, where the traversal is the limit and
  4T + 5 threads (T dispatchers, T workers, 2T writers, …) share T cores.
- [ ] Optional: fold the 2 output file threads into the output thread. Little gain either
  way: without them the output thread copies 42 GB into the page cache (~10–20 s of one core),
  less than the disk time; they only keep one file's writeback stall off the other.

## Unimportant (parked)

- [ ] **Binned pdbs (u16 / u32).** Speeds up traversal, which is not the limit (workers ~38%
  busy). Revisit only if reading gets fast. Design:
  - bin width `2^k` units (1e-9 Da), `k` derived from user max and bin type → quantize by shift.
  - node intervals rounded outwards (lo floor, hi ceil), shifted query bounds rounded outwards
    per step → binned check is a superset of the exact one.
  - drop intervals with `lo > max` when reading, clamp `hi` (also removes the
    `i64::MAX` sentinel).
  - **exact final check** at the terminal node: accumulated exact weight vs query interval.
  - generic `B: Bin` so u16/u32 are monomorphized.
  - Fewer bytes to read only if protgraph exports binned pdbs (the pdbs are ~90% of the
    `.bpcsr`; u16 pairs would cut the file to about a third), but the bin width then depends
    on the run's upper bound. A protgraph topic.
  - Mostly superseded by fewer pdbs (see 2): 1–2 pdbs already cut the file ~7–9×.
- [ ] Parallel `.bpcsr` parsing: the parser is not CPU-bound (reader ~30% busy).
- [ ] Oversized tables on small runs: test6 takes 2.4 s with 1 GB of tables vs ~3.9 s with
  40 GB (freeing at exit). Only test-size runs pay this.

## Done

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
  while the parser works; replaces the 8 KiB `BufReader`.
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
