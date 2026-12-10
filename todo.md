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
  reversed order the chain edges all show VC = 1, and the limit stops working there. VC ≥ 7
  is stored as the reader's cap 7 (3-bit field) and always pruned. VAR_SEQ is not counted in VC (only `-pcsr_ftc` features, default VARIANT; the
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
- [ ] **`--max_ptms`** (next; `--max_vars` stays unchanged). M oxidation alone grows little
  (+15–29% peptides), but mods on common residues (phospho S/T/Y, deamidation N/Q) would blow
  up like `max_vars 6` (5k: 13.5× peptides, 11× time), and the output should match the search
  engine's max variable mods (typically 2–3).
  - Count `VARMOD[` in `QU` while reading (min over `OR[...]`, like protgraph's
    `_count_feature`); `recover::paths` already counts it the same way.
  - protgraph puts VARMOD on every in-edge of a clone, so the count is a node property: store
    it per node (min over in-edges, warn on mismatch), or per edge if the layout allows.
  - The edge word (28 bit target | 3 bit variants | 1 bit cleave, `max_vars` ≤ 6) was laid out
    for alignment of the in-memory blocks, not as a hard limit: revisit the split (or widen
    the edge) instead of squeezing the PTM count in.
  - Prune like `max_vars` in `process_edge`; CLI `--max_ptms`, `RunParams` →
    `ProcessParams` → `TraversalContext`; `recover_metadata` gets the same option for EMITTED.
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
- [ ] Check `NPEPTERM`/`CPEPTERM` mods: they add nodes with an empty sequence. (Recovery
  already passes such nodes; the traversal treats them like any node.)
- [ ] `recover_metadata` needs the run's queries and limits for EMITTED: write the run
  parameters into the outdir so it can read them itself.
- [ ] `SPOS` is unknown when a path starts on a variant node (protgraph sets no `PO` there);
  could be derived from the edge qualifier's location.

## 5. Gzipped `.bpcsr` input (only where reading is disk-bound, as on this VM)

- [ ] Less to read; one decompression thread delivers several hundred MB/s.

## Low: simplifications, little effect on run time

- [ ] Fold dispatchers into workers: one stage less (dispatchers use ~200 CPU-s in total, but
  everyone waits on the reader). Workers then both produce and consume jobs, so the job
  queue must not be able to deadlock (unbounded, or keep own jobs first).
- [ ] Revisit 2T writers: writers use ~8 CPU-s each (formatting included); fewer writers
  mainly shrink the batch pool (2T² + 2T buffers). Measure together with the dispatcher
  change.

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
