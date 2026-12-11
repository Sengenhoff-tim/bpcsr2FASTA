//! End to end: .bpcsr → graph source (parsed again in every pass) → traversal and dedup
//! per pass → output files, compared against the naive reference traversal; and recovery
//! of the peptides' construction from the output (`recover`).

use std::{
    collections::{BTreeSet, HashMap},
    fs,
    io::{Read, Write},
    path::Path,
};

use flate2::read::MultiGzDecoder;
use rand::{RngExt, SeedableRng, rngs::StdRng};
use tempfile::tempdir;

mod common;

use bpcsr_to_fasta::{
    convert_graphs::open_graphs,
    deduplicate_output::{ACCESSIONS_FILE, METADATA_FILE, PEPTIDES_FILE, RunRecord, output_path},
    pipeline::{RunParams, RunReport, run},
    process_graphs::{
        MAX_PTMS as MAX_PTMS_SUPPORTED, MAX_VARIANTS, ProcessParams,
        utilities::{Interval, IntervalVecExt},
    },
    recover::{Limits, recover},
    shared::{ACC_BYTES, GRAPH_INDEX_FILE, decode_accs},
};
use common::fixture::{TestGraph, make_consistent, random_graph, reference_peptides, write_bpcsr};

/// Variant limit of all runs (the CLI default).
const MAX_VARS: u16 = 3;
/// Variable modification limit of all runs (below the CLI default, so that it prunes the
/// fixture's qualifiers).
const MAX_PTMS: u16 = 1;

/// (sequence, sorted accession names), sorted
type Peptides = Vec<(String, Vec<String>)>;

fn params(
    outdir: &Path,
    zip: bool,
    threads: usize,
    table_budget: usize,
    bucket_size: usize,
) -> RunParams {
    RunParams {
        outdir: outdir.to_path_buf(),
        zip: zip.then_some(3),
        passes: 1,
        exit_after_run: false,
        process: ProcessParams {
            threads,
            max_vars: MAX_VARS,
            max_ptms: MAX_PTMS,
            max_cleavages: 2,
            bucket_size,
            table_budget,
            batch_budget: 0,
            max_handles: Some(8),
        },
        memory: table_budget as u64 + (64 << 20),
        dedup_budget: 64 << 20,
    }
}

fn read_file(path: &Path, zip: bool) -> Vec<u8> {
    let raw = fs::read(path).unwrap_or_else(|e| panic!("{}: {e}", path.display()));
    if !zip {
        return raw;
    }
    let mut out = Vec::new();
    MultiGzDecoder::new(&raw[..]).read_to_end(&mut out).unwrap();
    out
}

/// Parses the three output files and checks their internal consistency.
fn read_output(outdir: &Path, zip: bool) -> Peptides {
    let fasta =
        String::from_utf8(read_file(&output_path(outdir, PEPTIDES_FILE, zip), zip)).unwrap();
    let meta = read_file(&output_path(outdir, METADATA_FILE, zip), zip);
    let accessions: Vec<String> =
        String::from_utf8(read_file(&output_path(outdir, ACCESSIONS_FILE, zip), zip))
            .unwrap()
            .lines()
            .skip(1)
            .enumerate()
            .map(|(i, line)| {
                let (id, acc) = line.split_once(',').unwrap();
                assert_eq!(id.parse::<usize>().unwrap(), i);
                acc.to_string()
            })
            .collect();

    assert_eq!(meta[0] as usize, ACC_BYTES, "id width byte");
    let ids: Vec<u32> = decode_accs(&meta[1..]).collect();
    assert_eq!((meta.len() - 1) % ACC_BYTES, 0);

    let mut next_start = 0usize;
    let mut out = Vec::new();
    for record in fasta.split('>').skip(1) {
        let mut lines = record.lines();
        let header = lines.next().unwrap();
        let (start, count) = header.strip_prefix("pg|").unwrap().split_once(':').unwrap();
        let (start, count) = (
            start.parse::<usize>().unwrap(),
            count.parse::<usize>().unwrap() + 1,
        );
        assert_eq!(start, next_start, "id ranges must be contiguous");
        next_start += count;
        let seq: String = lines.collect();
        let mut accs: Vec<String> = ids[start..start + count]
            .iter()
            .map(|&id| accessions[id as usize].clone())
            .collect();
        accs.sort();
        out.push((seq, accs));
    }
    assert_eq!(
        next_start,
        ids.len(),
        "metadata holds ids no peptide refers to"
    );
    out.sort();
    out
}

/// Reference: per interval, every matching path maps its sequence to its graph's
/// accession; sequences are unique within an interval, mappings are unique.
fn expected(graphs: &[TestGraph], intervals: &[Interval]) -> Peptides {
    let mut groups: HashMap<String, Vec<String>> = HashMap::new();
    for g in graphs {
        for seq in reference_peptides(g, intervals, MAX_VARS, MAX_PTMS, 2) {
            groups.entry(seq).or_default().push(g.accessions[0].clone());
        }
    }
    let mut out: Peptides = groups
        .into_iter()
        .map(|(seq, mut accs)| {
            accs.sort();
            accs.dedup();
            (seq, accs)
        })
        .collect();
    out.sort();
    out
}

struct Case {
    graphs: Vec<TestGraph>,
    intervals: Vec<Interval>,
}

fn random_case(seed: u64) -> Case {
    random_case_with(seed, 1..5, 50..300)
}

/// Like `random_case`, with `n_intervals` intervals of width `width` before merging.
fn random_case_with(
    seed: u64,
    n_intervals: std::ops::Range<usize>,
    width: std::ops::Range<i64>,
) -> Case {
    let mut rng = StdRng::seed_from_u64(seed);
    let graphs = (0..rng.random_range(3..10))
        .map(|_| {
            let (n, p) = (rng.random_range(5..40), rng.random_range(2..5));
            let mut g = random_graph(&mut rng, n, p);
            // shared accessions across graphs
            g.accessions[0] = format!("P{}", rng.random_range(0..4));
            g
        })
        .collect();
    let intervals = (0..rng.random_range(n_intervals))
        .map(|_| {
            let lower = rng.random_range(0..700);
            Interval {
                lower,
                upper: lower + rng.random_range(width.clone()),
            }
        })
        .collect::<Vec<_>>()
        .merge_and_sort()
        .unwrap()
        .into_vec();
    Case { graphs, intervals }
}

fn run_case(
    case: &Case,
    zip: bool,
    threads: usize,
    table_budget: usize,
    bucket_size: usize,
) -> (Peptides, RunReport) {
    run_case_passes(case, zip, threads, table_budget, bucket_size, 1)
}

/// Runs `case` like `main`, in up to `passes` passes over the .bpcsr.
fn run_case_passes(
    case: &Case,
    zip: bool,
    threads: usize,
    table_budget: usize,
    bucket_size: usize,
    passes: usize,
) -> (Peptides, RunReport) {
    let dir = tempdir().unwrap();
    let input = dir.path().join("database.bpcsr");
    fs::write(&input, write_bpcsr(&case.graphs)).unwrap();
    let outdir = dir.path().join("out");
    let mut p = params(&outdir, zip, threads, table_budget, bucket_size);
    p.passes = passes;
    let graphs = open_graphs(&input).unwrap();

    let report = run(&p, &case.intervals, graphs).unwrap();
    assert!(!outdir.join("tmp").exists(), "tmp dir left behind");
    assert!(report.passes <= passes.min(case.intervals.len()));
    (read_output(&outdir, zip), report)
}

#[test]
fn in_memory_dedup_matches_reference() {
    let mut total = 0;
    for seed in 0..15 {
        let case = random_case(seed);
        let (got, report) = run_case(&case, false, 2, 64 << 20, 8);
        assert_eq!(got, expected(&case.graphs, &case.intervals), "seed {seed}");
        assert!(!report.spilled, "large tables must not spill");
        assert_eq!(report.output.peptides as usize, got.len());
        total += got.len();
    }
    println!("{total} peptides");
    // guards against vacuous runs; the exact count depends on the random cases
    assert!(total > 200, "test cases produce too few peptides ({total})");
}

#[test]
fn spilling_dedup_matches_reference() {
    let mut spilled = 0;
    for seed in 100..115 {
        let case = random_case(seed);
        // no budget: one bucket of 1-2 entries per writer, no heap
        let threads = if seed % 2 == 0 { 1 } else { 3 };
        let (got, report) = run_case(&case, seed % 2 == 0, threads, 0, 1 + seed as usize % 2);
        assert_eq!(got, expected(&case.graphs, &case.intervals), "seed {seed}");
        spilled += report.spilled as usize;
    }
    println!("{spilled} of 15 runs spilled");
    // runs with at most one peptide per writer cannot evict
    assert!(
        spilled >= 5,
        "tiny tables should spill ({spilled} of 15 runs)"
    );
}

/// A case for several passes: graphs consistent like real data (see `make_consistent`)
/// and many narrow intervals, so the split has something to partition.
fn multi_pass_case(seed: u64) -> Case {
    let case = random_case_with(seed, 6..12, 5..40);
    Case {
        graphs: case.graphs.into_iter().map(make_consistent).collect(),
        ..case
    }
}

#[test]
fn multi_pass_matches_reference() {
    let (mut multi, mut total) = (0, 0);
    for seed in 200..212 {
        let case = multi_pass_case(seed);
        let passes = 2 + seed as usize % 3;
        let (got, report) = run_case_passes(&case, seed % 2 == 0, 2, 64 << 20, 8, passes);
        assert_eq!(got, expected(&case.graphs, &case.intervals), "seed {seed}");
        assert_eq!(report.output.peptides as usize, got.len());
        multi += (report.passes > 1) as usize;
        total += got.len();
    }
    assert!(total > 100, "test cases produce too few peptides ({total})");
    assert!(
        multi >= 10,
        "too few runs used several passes ({multi} of 12)"
    );
}

#[test]
fn multi_pass_spilling_matches_reference() {
    let mut spilled = 0;
    for seed in 300..310 {
        let case = multi_pass_case(seed);
        let (got, report) = run_case_passes(&case, false, 1 + seed as usize % 3, 0, 1, 3);
        assert_eq!(got, expected(&case.graphs, &case.intervals), "seed {seed}");
        spilled += report.spilled as usize;
    }
    assert!(
        spilled >= 3,
        "tiny tables should spill ({spilled} of 10 runs)"
    );
}

#[test]
fn intervals_without_matches_produce_empty_output() {
    let case = Case {
        intervals: vec![Interval {
            lower: -100,
            upper: -50,
        }],
        ..random_case(3)
    };
    let (got, report) = run_case(&case, true, 1, 1 << 20, 4);
    assert!(got.is_empty());
    assert_eq!(report.output.peptides, 0);
}

#[test]
fn limits_above_the_edge_format_are_rejected() {
    let case = random_case(1);
    let dir = tempdir().unwrap();
    let input = dir.path().join("database.bpcsr");
    fs::write(&input, write_bpcsr(&case.graphs)).unwrap();
    let outdir = dir.path().join("out");

    type Set = fn(&mut ProcessParams);
    let cases: [(&str, Set); 2] = [
        ("max_vars", |p| p.max_vars = MAX_VARIANTS + 1),
        ("max_ptms", |p| p.max_ptms = MAX_PTMS_SUPPORTED + 1),
    ];
    for (name, set) in cases {
        let mut p = params(&outdir, false, 1, 1 << 20, 4);
        set(&mut p.process);
        let graphs = open_graphs(&input).unwrap();
        let err = run(&p, &case.intervals, graphs).unwrap_err().to_string();
        assert!(err.contains(name), "{err}");
    }
}

/// Set in the child process of `writer_failure_exits_with_the_reason`.
const CHILD_DIR: &str = "PIPELINE_TEST_CHILD_DIR";
const CHILD_SEED: &str = "PIPELINE_TEST_CHILD_SEED";

/// A writer that can't spill (no write permission for `tmp`) must end the process with
/// its reason on stderr instead of hanging the pass. The failure exits the process, so the
/// run happens in a child: this test binary, started again for this test only.
#[cfg(unix)]
#[test]
fn writer_failure_exits_with_the_reason() {
    use std::{os::unix::fs::PermissionsExt, process::Command};

    let params_for = |outdir: &Path| params(outdir, false, 1, 0, 1);

    if let Ok(dir) = std::env::var(CHILD_DIR) {
        let seed: u64 = std::env::var(CHILD_SEED).unwrap().parse().unwrap();
        let dir = Path::new(&dir);
        let case = random_case(seed);
        let graphs = open_graphs(&dir.join("database.bpcsr")).unwrap();
        let result = run(&params_for(&dir.join("out")), &case.intervals, graphs);
        panic!(
            "run returned instead of exiting: {:?}",
            result.map(|r| r.output)
        );
    }

    // a case that spills with the tiny tables of the child
    let seed = (100..115)
        .find(|&seed| run_case(&random_case(seed), false, 1, 0, 1).1.spilled)
        .expect("no case spills");
    let case = random_case(seed);

    let dir = tempdir().unwrap();
    fs::write(dir.path().join("database.bpcsr"), write_bpcsr(&case.graphs)).unwrap();
    // output files exist and stay writable, but `out/tmp` can't be created
    let outdir = dir.path().join("out");
    fs::create_dir(&outdir).unwrap();
    for name in [PEPTIDES_FILE, METADATA_FILE, ACCESSIONS_FILE] {
        fs::write(output_path(&outdir, name, false), b"").unwrap();
    }
    let set_mode = |mode| fs::set_permissions(&outdir, fs::Permissions::from_mode(mode)).unwrap();
    set_mode(0o555);
    if fs::create_dir(outdir.join("probe")).is_ok() {
        set_mode(0o755);
        eprintln!("skipped: permissions are not enforced (running as root?)");
        return;
    }

    let child = Command::new(std::env::current_exe().unwrap())
        .args([
            "writer_failure_exits_with_the_reason",
            "--exact",
            "--nocapture",
        ])
        .env(CHILD_DIR, dir.path())
        .env(CHILD_SEED, seed.to_string())
        .output()
        .unwrap();
    set_mode(0o755);

    let stderr = String::from_utf8_lossy(&child.stderr);
    assert_eq!(child.status.code(), Some(1), "stderr: {stderr}");
    assert!(
        stderr.contains("error: writer") && stderr.contains("Permission denied"),
        "stderr: {stderr}"
    );
}

/// Every output peptide is recovered from `graphs.idx` and the input: the paths the run
/// emits (within the limits, mass in a query) spell it, and their accessions are exactly
/// the peptide's accessions in the output. Plain and zipped output, one and several passes.
#[test]
fn recovery_explains_every_output_peptide() {
    let mut checked = 0;
    for seed in 300..308 {
        let case = multi_pass_case(seed);
        let zip = seed % 2 == 0;
        let dir = tempdir().unwrap();
        // gzipped input for half the seeds: recovery reads it forward only
        let input = dir.path().join("database.bpcsr");
        write_input(&input, &case.graphs, seed % 4 < 2);
        let outdir = dir.path().join("out");
        let mut p = params(&outdir, zip, 2, 64 << 20, 8);
        p.passes = 1 + seed as usize % 3;
        run(&p, &case.intervals, open_graphs(&input).unwrap()).unwrap();
        assert!(outdir.join(GRAPH_INDEX_FILE).exists());

        // header ids and output accessions straight from the files
        let fasta =
            String::from_utf8(read_file(&output_path(&outdir, PEPTIDES_FILE, zip), zip)).unwrap();
        let output = read_output(&outdir, zip);
        let ids: BTreeSet<u64> = fasta
            .lines()
            .filter_map(|l| l.strip_prefix(">pg|"))
            .map(|h| h.split_once(':').unwrap().0.parse().unwrap())
            .collect();
        if ids.is_empty() {
            continue;
        }

        let recovery = recover(&outdir, &ids, None).unwrap();
        assert!(recovery.unexplained.is_empty(), "seed {seed}");
        let limits = Limits {
            max_vars: MAX_VARS as u32,
            max_ptms: MAX_PTMS as u32,
            max_missed_cleavages: 2,
            intervals: &case.intervals,
        };
        // the run recorded the same limits and intervals for recover_metadata
        let record = RunRecord::read(&outdir).unwrap().expect("run_params.txt");
        assert_eq!(
            (
                record.max_vars,
                record.max_ptms,
                record.max_missed_cleavages
            ),
            (
                limits.max_vars,
                limits.max_ptms,
                limits.max_missed_cleavages
            )
        );
        assert_eq!(record.intervals, case.intervals);
        // emitted accessions per peptide id, in id order = fasta order
        let mut emitted: std::collections::BTreeMap<u64, BTreeSet<String>> = Default::default();
        for row in &recovery.rows {
            if row.construction.emitted(&limits) {
                emitted
                    .entry(row.peptide)
                    .or_default()
                    .insert(row.construction.accession.clone());
            }
        }
        // `read_output` sorts by sequence; pair ids with sequences from the fasta order
        let mut by_seq: HashMap<String, Vec<String>> = output.into_iter().collect();
        for (record, id) in fasta.split('>').skip(1).zip(&ids) {
            let seq: String = record.lines().skip(1).collect();
            let accs: Vec<String> = emitted[id].iter().cloned().collect();
            assert_eq!(
                by_seq.remove(&seq).unwrap(),
                accs,
                "seed {seed}, peptide {id}"
            );
            checked += 1;
        }
        assert!(by_seq.is_empty());
    }
    assert!(checked > 50, "too few peptides checked ({checked})");
}

/// Writes the graphs as a `.bpcsr`, gzipped if `gzip` (in two members, as `cat`ing
/// gzipped parts would).
fn write_input(path: &Path, graphs: &[TestGraph], gzip: bool) {
    let bytes = write_bpcsr(graphs);
    if !gzip {
        fs::write(path, bytes).unwrap();
        return;
    }
    let mut out = Vec::new();
    let half = bytes.len() / 2;
    for part in [&bytes[..half], &bytes[half..]] {
        let mut gz = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::fast());
        gz.write_all(part).unwrap();
        out.extend(gz.finish().unwrap());
    }
    fs::write(path, out).unwrap();
}

/// A gzipped input gives the same output as the plain one, in one and several passes.
#[test]
fn gzipped_input_matches_plain_input() {
    for seed in 320..324 {
        let case = multi_pass_case(seed);
        let dir = tempdir().unwrap();
        let mut outputs = Vec::new();
        for gzip in [false, true] {
            let input = dir.path().join(format!("database{gzip}.bpcsr"));
            write_input(&input, &case.graphs, gzip);
            let outdir = dir.path().join(format!("out{gzip}"));
            let mut p = params(&outdir, false, 2, 64 << 20, 8);
            p.passes = 1 + seed as usize % 3;
            run(&p, &case.intervals, open_graphs(&input).unwrap()).unwrap();
            outputs.push(read_output(&outdir, false));
        }
        assert_eq!(outputs[0], outputs[1], "seed {seed}");
        assert_eq!(
            outputs[0],
            expected(&case.graphs, &case.intervals),
            "seed {seed}"
        );
    }
}

/// The index refers to the input by path and size: a moved input can be given instead, a
/// changed one is refused.
#[test]
fn recovery_checks_the_input_it_reads() {
    let case = multi_pass_case(301);
    let dir = tempdir().unwrap();
    let input = dir.path().join("database.bpcsr");
    let bytes = write_bpcsr(&case.graphs);
    fs::write(&input, &bytes).unwrap();
    let outdir = dir.path().join("out");
    let p = params(&outdir, false, 1, 64 << 20, 8);
    run(&p, &case.intervals, open_graphs(&input).unwrap()).unwrap();
    let ids = BTreeSet::from([0]);

    let moved = dir.path().join("moved.bpcsr");
    fs::rename(&input, &moved).unwrap();
    assert!(
        recover(&outdir, &ids, None).is_err(),
        "recorded input is gone"
    );
    assert!(recover(&outdir, &ids, Some(&moved)).is_ok());

    fs::write(&moved, &bytes[..bytes.len() - 1]).unwrap();
    let err = recover(&outdir, &ids, Some(&moved))
        .unwrap_err()
        .to_string();
    assert!(err.contains("not the input"), "{err}");

    // an id that is no header id
    fs::write(&moved, &bytes).unwrap();
    assert!(recover(&outdir, &BTreeSet::from([u64::MAX]), Some(&moved)).is_err());
}
