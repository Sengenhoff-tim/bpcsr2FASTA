//! End to end: .bpcsr → graph source (parsed again in every pass) → traversal and dedup
//! per pass → output files, compared against the naive reference traversal; and recovery
//! of the peptides' construction from the output (`recover`).

use std::{
    collections::{BTreeSet, HashMap},
    fs,
    path::Path,
};

use tempfile::tempdir;

mod common;

use bpcsr_to_fasta::{
    config::RunReport,
    graph::{MAX_PTMS, MAX_VARIANTS},
    input::{GRAPH_INDEX_FILE, open_graphs},
    model::Interval,
    output::{ACCESSIONS_FILE, METADATA_FILE, PEPTIDES_FILE, RunRecord, output_path},
    recover::{EmitRules, recover},
    run,
    traversal::TraversalParams,
};
use common::{
    fixture::write_bpcsr,
    run::{
        Case, LIMITS, Peptides, expected, multi_pass_case, params, random_case, read_file,
        read_output, write_input,
    },
};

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
    assert_eq!(report.passes, passes);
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
        // below 0: the random graphs have pdb slots unbounded above, so only a range
        // below every mass is sure to match nothing. The library takes any interval; the
        // binaries refuse negative ranges when reading the query file.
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

    type Set = fn(&mut TraversalParams);
    let cases: [(&str, Set); 2] = [
        ("max_variants", |p| p.limits.variants = MAX_VARIANTS + 1),
        ("max_ptms", |p| p.limits.ptms = MAX_PTMS + 1),
    ];
    for (name, set) in cases {
        let mut p = params(&outdir, false, 1, 1 << 20, 4);
        set(&mut p.traversal);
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
        let rules = EmitRules {
            limits: LIMITS,
            intervals: &case.intervals,
        };
        // the run recorded the same limits and intervals for recover_metadata
        let record = RunRecord::read(&outdir).unwrap().expect("run_params.txt");
        assert_eq!(record.limits, LIMITS);
        assert_eq!(record.intervals, case.intervals);
        // emitted accessions per peptide id, in id order = fasta order
        let mut emitted: std::collections::BTreeMap<u64, BTreeSet<String>> = Default::default();
        for row in &recovery.rows {
            if row.construction.emitted(&rules) {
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
