rust implementation with dedublication for https://github.com/mpc-bioinformatics/ProGFASTAGen/tree/main/bin/ProtGraphTraverseIntSourceVarLimitter

## Usage

This tool processes protein graphs against mass range queries to identify matching peptide sequences. It performs graph traversal, variant enumeration, and deduplication with configurable memory and processing constraints.

### Required Arguments

| Argument | Short | Long | Description |
|----------|-------|------|-------------|
| Graph file | `-g` | `--graphs` | Path to ProtGraph `.bpcsr` protein graph file (or a converted `.pgarena`) |
| Query file | `-q` | `--queries` | CSV file with mass ranges (format: `lower,upper` in Da, one per line) |
| Output directory | `-o` | `--outdir` | Directory for results |

### Functional Parameters

| Argument | Short | Long | Default | Description |
|----------|-------|------|---------|-------------|
| Max variants | `-v` | `--max_vars` | 3 | Maximum sequence variants per peptide, at most 6 |
| Max missed cleavages | `-c` | `--max_missed_cleavages` | 3 | Maximum cleavage misses. For full digestion, this describes maximum peptide length |
| Global lower bound | `-l` | `--lower_bound` | 100 | Minimum peptide mass (Da), clamps as sanity check |
| Global upper bound | `-u` | `--upper_bound` | 10000 | Maximum peptide mass (Da), clamps as sanity check |
| Zip output | `-z` | `--zip` | false | Compress output files |
| Passes | `-p` | `--passes` | 1 | Split the query intervals into this many groups of roughly equal total width, one traversal of all graphs per group |
| Log level | | `--log_level` | info | Detail of `exceptions.log`: `info` logs what the run did (input, passes, a progress line per minute, output, warnings); `debug` adds internals (table sizing, per-writer and eviction stats, one line per graph) |

### Performance & Memory

| Argument | Default | Description |
|----------|---------|-------------|
| `--avail_processors` | 1 | CPU cores for parallel processing |
| `--avail_memory` | Required | Available RAM in GB; 80% is used for the in-memory dedup tables |
| `--bucket_size` | 16 | Entries per bucket of the in-memory dedup tables |
| `--max_file_handles` | 80% of RLIMIT_NOFILE, clamped 64–8192 (Windows: 2048) | Spill files open at once during traversal, over all writers |

Queue depths and buffer sizes are derived from `--avail_processors` and `--avail_memory`.

### How it works

1. **Passes**: the merged query intervals are split into `--passes` contiguous groups of
   roughly equal total width (intervals are never cut, so there may be fewer groups).
   Groups are disjoint and a peptide's mass follows from its sequence, so each peptide
   belongs to exactly one pass and deduplicating per pass is global.
2. **Conversion**: with several passes, the `.bpcsr` input is converted once into
   `<outdir>/graphs.pgarena` (one memory block per graph node, global accession table),
   which every pass reads. With a single pass no file is written: the `.bpcsr` is scanned
   once for its accessions and then converted on the fly during traversal. Passing a
   `.pgarena` file as `-g` always uses it as-is.
3. **Traversal**: per pass, all graphs are traversed against the pass's intervals. Results
   are deduplicated in memory by sequence; when memory runs out, entries are spilled to
   `<outdir>/tmp`. Complete results are written to the output right away.
4. **Spilled entries** of all passes are deduplicated from their files at the end and appended.

`<outdir>/tmp` is cleared at the start of a run and removed at the end.

### Output

| File | Content |
|------|---------|
| `peptides.fasta` | `>pg|{start}:{count - 1}` and the sequence, 60 residues per line |
| `metadata.bin` | first byte: id width, always 4; then the accession ids of all peptides in fasta order, u32 little endian each. Peptide ids `start .. start + count` belong to the header |
| `accessions.csv` | `id,accession` |

With `-z`, all three are gzip compressed. `peptides.fasta.gz` and `metadata.bin.gz` are
compressed in parallel as one gzip member per output batch; `gunzip`, `zcat` and
multi-member decoders (Python's `gzip`, Rust's `MultiGzDecoder`) read them whole. Each accession is listed at most once per peptide.

### Minimal Example
```
bpcsr_to_fasta \
  -g proteins.bpcsr \
  -q ranges.csv \
  -o results/ \
  --avail_memory 8
```

### Input File Format For Ranges File (ranges.csv)
```
lower,upper
600,700
800,900
1000,1500
```

### Full Example

Processes with 5 variants per peptide, 2 missed cleavages, mass range clamped to 500–5000 Da, parallelized across 16 CPUs with 32 GB RAM and larger dedup buckets, compressed output. A run with `--passes` above 1 writes `./output/graphs.pgarena`; later runs on the same graphs can pass it as `-g` to skip the conversion.

```
bpcsr_to_fasta \
  -g proteins.bpcsr \
  -q target_ranges.csv \
  -o ./output \
  -z \
  -v 5 \
  -c 2 \
  -l 500 \
  -u 5000 \
  --avail_processors 16 \
  --avail_memory 32 \
  --bucket_size 16
```