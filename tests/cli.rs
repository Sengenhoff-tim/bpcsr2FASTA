//! The `bpcsr2fasta` binary as a user runs it: flags, the query CSV, exit codes, error
//! messages and `exceptions.log`.

use std::{
    fs,
    path::Path,
    process::{Command, Output},
};

use tempfile::{TempDir, tempdir};

mod common;

use bpcsr2fasta::model::{Interval, WEIGHT_FACTOR};
use bpcsr2fasta::output::{LOCK_FILE, STAGING_DIR};
use bpcsr2fasta::support::LOG_FILE;
use common::fixture::chain_graph;
use common::run::{Case, expected, random_case, read_output, write_input, write_queries};

/// A working directory with `database.bpcsr` and `queries.csv` of `case`.
fn setup(case: &Case) -> TempDir {
    let dir = tempdir().unwrap();
    write_input(&dir.path().join("database.bpcsr"), &case.graphs, false);
    write_queries(&dir.path().join("queries.csv"), &case.intervals);
    dir
}

/// Runs the binary in `dir` (where it writes `exceptions.log`) with `args`.
fn bpcsr2fasta(dir: &Path, args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_bpcsr2fasta"))
        .current_dir(dir)
        .args(args)
        .output()
        .unwrap()
}

/// The arguments of a run of the files of [`setup`] with the limits of `common::run::LIMITS`,
/// output to `out`; the global bounds let every query through. `extra` replaces the value
/// of a flag given here (clap refuses a flag given twice), other flags are appended.
fn run_args<'a>(extra: &[&'a str]) -> Vec<&'a str> {
    let mut args = vec![
        "--graphs",
        "database.bpcsr",
        "--queries",
        "queries.csv",
        "--outdir",
        "out",
        "--max_variants",
        "3",
        "--max_ptms",
        "1",
        "--max_missed_cleavages",
        "2",
        "--lower_bound",
        "0",
        "--upper_bound",
        "10",
        "--threads",
        "2",
        "--memory",
        "1",
    ];
    let mut extra = extra.iter().copied();
    while let Some(arg) = extra.next() {
        // only flags are looked up: a value such as "3" also occurs among the values here
        match args.iter().position(|a| arg.starts_with('-') && *a == arg) {
            Some(i) => args[i + 1] = extra.next().unwrap(),
            None => args.push(arg),
        }
    }
    args
}

fn stderr(out: &Output) -> String {
    String::from_utf8_lossy(&out.stderr).into_owned()
}

#[test]
fn a_run_writes_the_expected_peptides_and_its_log() {
    let case = random_case(7);
    let dir = setup(&case);
    let out = bpcsr2fasta(dir.path(), &run_args(&[]));
    assert!(out.status.success(), "stderr: {}", stderr(&out));

    let got = read_output(&dir.path().join("out"), true);
    assert!(!got.is_empty(), "the case should find peptides");
    assert_eq!(got, expected(&case.graphs, &case.intervals));

    let log = fs::read_to_string(dir.path().join(LOG_FILE)).unwrap();
    for line in ["CONFIG:", "PASS 1/1", "DONE:"] {
        assert!(log.contains(line), "{line} missing from the log:\n{log}");
    }
    assert!(!log.contains("ERROR"), "{log}");
}

/// The default gzipped output decompresses to the same peptides; plain output, other thread
/// counts, bucket sizes and several passes give them too. (Spilling needs more data than
/// `--memory 1` holds; the library tests in `pipeline.rs` cover it.)
#[test]
fn zipped_and_multi_pass_runs_give_the_same_peptides() {
    // random graphs: one sequence can have masses in several passes' intervals
    let case = random_case(8);
    let dir = setup(&case);
    let want = expected(&case.graphs, &case.intervals);
    assert!(!want.is_empty(), "the case should find peptides");

    let runs: [(&[&str], bool); 4] = [
        (&["--zip_level", "1"], true),
        (&["--no_zip", "--threads", "1", "--bucket_size", "1"], false),
        (&["--passes", "3"], true),
        (&["--no_zip", "--passes", "2"], false),
    ];
    for (extra, zip) in runs {
        let out = bpcsr2fasta(dir.path(), &run_args(extra));
        assert!(out.status.success(), "{extra:?}: {}", stderr(&out));
        assert_eq!(read_output(&dir.path().join("out"), zip), want, "{extra:?}");
        assert!(
            !dir.path().join("out").join(STAGING_DIR).exists(),
            "{extra:?}: staging dir left behind"
        );
    }
    let log = fs::read_to_string(dir.path().join(LOG_FILE)).unwrap();
    // the log is the last run's
    assert!(log.contains("PASS 2/") && log.contains("DONE:"), "{log}");
}

/// A second run into an output directory in use fails at once and touches nothing there.
#[test]
fn a_run_into_a_locked_output_directory_exits_with_1() {
    let dir = setup(&random_case(8));
    let outdir = dir.path().join("out");
    // the running run's lock and staging
    fs::create_dir(&outdir).unwrap();
    let lock = fs::File::create(outdir.join(LOCK_FILE)).unwrap();
    lock.lock().unwrap();
    fs::create_dir(outdir.join(STAGING_DIR)).unwrap();
    fs::write(outdir.join(STAGING_DIR).join("spill"), b"in use").unwrap();

    let out = bpcsr2fasta(dir.path(), &run_args(&[]));
    assert_eq!(out.status.code(), Some(1), "{}", stderr(&out));
    assert!(
        stderr(&out).contains("another run is using the output directory"),
        "{}",
        stderr(&out)
    );
    let mut left: Vec<_> = fs::read_dir(&outdir)
        .unwrap()
        .map(|e| e.unwrap().file_name().into_string().unwrap())
        .collect();
    left.sort();
    assert_eq!(left, [STAGING_DIR, LOCK_FILE]);
    assert_eq!(
        fs::read(outdir.join(STAGING_DIR).join("spill")).unwrap(),
        b"in use"
    );

    drop(lock);
    let out = bpcsr2fasta(dir.path(), &run_args(&[]));
    assert!(out.status.success(), "{}", stderr(&out));
}

/// Errors of the run exit with 1 and `error: <what>` on stderr.
#[test]
fn run_errors_exit_with_1_and_the_reason() {
    let case = random_case(7);
    let dir = setup(&case);
    let files = [
        ("inverted.csv", "lower,upper\n7,6\n"),
        ("broken.csv", "lower,upper\nsix,7\n"),
        ("empty.csv", ""),
        ("header.csv", "lower,upper\n"),
        ("wrong_header.csv", "from,to\n1,7\n"),
        ("nan.csv", "lower,upper\n1,7\nNaN,7\n"),
        ("negative.csv", "lower,upper\n-1,7\n"),
        ("below.csv", "lower,upper\n1,2\n"),
        ("empty.bpcsr", ""),
    ];
    for (name, content) in files {
        fs::write(dir.path().join(name), content).unwrap();
    }
    // a gzip member around no bytes: empty once decompressed
    let gz = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::fast());
    fs::write(dir.path().join("empty.bpcsr.gz"), gz.finish().unwrap()).unwrap();

    let cases: &[(&[&str], &str)] = &[
        (&["--queries", "missing.csv"], "missing.csv"),
        (
            &["--queries", "inverted.csv"],
            "lower bound above upper bound",
        ),
        (
            &["--queries", "broken.csv"],
            "line 2: \"six\" is not a mass in Da",
        ),
        (&["--queries", "empty.csv"], "empty.csv: the file is empty"),
        (
            &["--queries", "header.csv"],
            "the file holds only its header",
        ),
        (&["--queries", "wrong_header.csv"], "found `from,to`"),
        (
            &["--queries", "nan.csv"],
            "line 3: \"NaN\" is not a mass in Da",
        ),
        (&["--queries", "negative.csv"], "line 2: -1 Da is negative"),
        (
            &["--queries", "below.csv", "--lower_bound", "5"],
            "no query range of below.csv is within the global bounds 5..10 Da",
        ),
        (&["--graphs", "missing.bpcsr"], "missing.bpcsr"),
        (
            &["--graphs", "empty.bpcsr"],
            "the input empty.bpcsr is empty: no graphs",
        ),
        (
            &["--graphs", "empty.bpcsr.gz"],
            "the input empty.bpcsr.gz is empty: no graphs",
        ),
        (
            &["--lower_bound", "20"],
            "--lower_bound 20 is above --upper_bound 10",
        ),
    ];
    for &(extra, reason) in cases {
        let _ = fs::remove_file(dir.path().join(LOG_FILE));
        let out = bpcsr2fasta(dir.path(), &run_args(extra));
        let err = stderr(&out);
        assert_eq!(out.status.code(), Some(1), "{extra:?}: {err}");
        assert!(
            err.starts_with("error: ") && err.contains(reason),
            "{extra:?}: {err}"
        );
        // every error after the command line is parsed is logged too
        let log = fs::read_to_string(dir.path().join(LOG_FILE)).unwrap();
        assert!(
            log.contains("ERROR") && log.contains(reason),
            "{extra:?}: {log}"
        );
        // checked before the run starts: no output directory, no tables allocated
        assert!(!dir.path().join("out").exists(), "{extra:?}");
    }
}

/// clap refuses bad command lines with 2 before anything runs (no log file).
#[test]
fn bad_command_lines_exit_with_2() {
    let dir = tempdir().unwrap();
    let cases: [(&[&str], &str); 9] = [
        (&[], "--graphs"),
        (&["--max_vars", "3"], "--max_vars"),
        (&["--avail_memory", "1"], "--avail_memory"),
        (&["--max_variants", "1000"], "1000"),
        (&["--zip_level", "10"], "10"),
        (&["--passes", "0"], "0"),
        (&["--log_level", "trace"], "trace"),
        (&["--memory", "0"], "--memory"),
        (&["--upper_bound", "9223372037"], "--upper_bound"),
    ];
    for (extra, named) in cases {
        let args = if extra.is_empty() {
            vec!["--memory", "1"]
        } else {
            run_args(extra)
        };
        let out = bpcsr2fasta(dir.path(), &args);
        let err = stderr(&out);
        assert_eq!(out.status.code(), Some(2), "{extra:?}: {err}");
        assert!(err.contains(named), "{extra:?}: {err}");
    }
    assert!(!dir.path().join(LOG_FILE).exists());

    let help = bpcsr2fasta(dir.path(), &["--help"]);
    assert!(help.status.success());
    let help = String::from_utf8(help.stdout).unwrap();
    for flag in [
        "--graphs",
        "--queries",
        "--outdir",
        "--max_variants",
        "--memory",
    ] {
        assert!(help.contains(flag), "{flag} missing from --help");
    }
}

/// Both binaries print their name and the version, for pipelines to record.
#[test]
fn both_binaries_print_their_version() {
    let dir = tempdir().unwrap();
    for (bin, name) in [
        (env!("CARGO_BIN_EXE_bpcsr2fasta"), "bpcsr2fasta"),
        (env!("CARGO_BIN_EXE_recover_metadata"), "recover_metadata"),
    ] {
        let out = Command::new(bin)
            .arg("--version")
            .current_dir(dir.path())
            .output()
            .unwrap();
        assert!(out.status.success(), "{name}");
        assert_eq!(
            String::from_utf8(out.stdout).unwrap(),
            format!("{name} {}\n", bpcsr2fasta::VERSION)
        );
    }
}

/// The global bounds (`--lower_bound`, `--upper_bound`, whole Da) cut the queries
/// inclusively: a peptide of exactly 5 Da is found with either bound at 5, not beyond.
#[test]
fn global_bounds_are_inclusive() {
    let case = Case {
        graphs: vec![chain_graph(
            "P1",
            &[("PEP", 2 * WEIGHT_FACTOR), ("TIDE", 3 * WEIGHT_FACTOR)],
            &[],
        )],
        intervals: vec![Interval {
            lower: 0,
            upper: 10 * WEIGHT_FACTOR,
        }],
    };
    let dir = setup(&case);
    for (bound, value, found) in [
        ("--upper_bound", "5", true),
        ("--upper_bound", "4", false),
        ("--lower_bound", "5", true),
        ("--lower_bound", "6", false),
    ] {
        let out = bpcsr2fasta(dir.path(), &run_args(&[bound, value]));
        assert!(out.status.success(), "{bound} {value}: {}", stderr(&out));
        let got = read_output(&dir.path().join("out"), true);
        assert_eq!(!got.is_empty(), found, "{bound} {value}: {got:?}");
    }
}

/// A query range wholly outside the global bounds is left out with a warning, not
/// shrunk onto the bound: with `-l 5`, a range of 1..4 Da must not find the 5 Da peptide.
/// A second range inside the bounds (matching nothing) keeps the run valid; with none
/// left it fails (see `run_errors_exit_with_1_and_the_reason`).
#[test]
fn query_ranges_outside_the_global_bounds_are_left_out() {
    let case = Case {
        graphs: vec![chain_graph(
            "P1",
            &[("PEP", 2 * WEIGHT_FACTOR), ("TIDE", 3 * WEIGHT_FACTOR)],
            &[],
        )],
        intervals: vec![
            Interval {
                lower: WEIGHT_FACTOR,
                upper: 4 * WEIGHT_FACTOR,
            },
            Interval {
                lower: 6 * WEIGHT_FACTOR,
                upper: 7 * WEIGHT_FACTOR,
            },
        ],
    };
    let dir = setup(&case);
    let out = bpcsr2fasta(dir.path(), &run_args(&["--lower_bound", "5"]));
    let err = stderr(&out);
    assert!(out.status.success(), "{err}");
    assert!(
        err.contains("1 range wholly outside the global bounds 5..10 Da, left out"),
        "{err}"
    );
    assert!(read_output(&dir.path().join("out"), true).is_empty());
}

/// A run whose ranges match no peptide succeeds with an empty output and a warning.
#[test]
fn a_run_without_matches_warns() {
    let case = Case {
        graphs: vec![chain_graph(
            "P1",
            &[("PEP", 2 * WEIGHT_FACTOR), ("TIDE", 3 * WEIGHT_FACTOR)],
            &[],
        )],
        intervals: vec![Interval {
            lower: 8 * WEIGHT_FACTOR,
            upper: 9 * WEIGHT_FACTOR,
        }],
    };
    let dir = setup(&case);
    let out = bpcsr2fasta(dir.path(), &run_args(&[]));
    let err = stderr(&out);
    assert!(out.status.success(), "{err}");
    assert!(read_output(&dir.path().join("out"), true).is_empty());
    let warning = "no peptide of the input falls into the query ranges";
    assert!(err.contains(warning), "{err}");
    let log = fs::read_to_string(dir.path().join(LOG_FILE)).unwrap();
    assert!(log.contains(warning), "{log}");
}

/// With several passes the graphs are kept after the first one, and the log says how much
/// of --memory that reserves; one pass and `--no_keep_graphs` keep nothing.
/// The peptides are the same.
#[test]
fn several_passes_keep_the_graphs_unless_told_not_to() {
    let case = random_case(8);
    let dir = setup(&case);
    let want = expected(&case.graphs, &case.intervals);
    let runs: [(&[&str], bool); 3] = [
        (&["--passes", "3"], true),
        (&["--passes", "1"], false),
        (&["--passes", "3", "--no_keep_graphs"], false),
    ];
    for (extra, kept) in runs {
        let out = bpcsr2fasta(dir.path(), &run_args(extra));
        let err = stderr(&out);
        assert!(out.status.success(), "{extra:?}: {err}");
        assert_eq!(
            read_output(&dir.path().join("out"), true),
            want,
            "{extra:?}"
        );
        assert!(!err.contains("KEEP:"), "{extra:?}: {err}");
        let log = fs::read_to_string(dir.path().join(LOG_FILE)).unwrap();
        assert_eq!(
            log.contains("% of --memory) reserved"),
            kept,
            "{extra:?}:\n{log}"
        );
        assert_eq!(log.contains("kept in memory"), kept, "{extra:?}:\n{log}");
    }
}

/// A FASTA file given as `--graphs`: graph 1 fails with a hint at the likely cause, the run
/// exits with 1, and its staging directory is gone.
#[test]
fn a_fasta_given_as_graphs_exits_with_1_and_a_hint() {
    let case = random_case(7);
    let dir = setup(&case);
    fs::write(
        dir.path().join("proteins.fasta"),
        ">sp|P12345|TEST_HUMAN Test protein OS=Homo sapiens\nMKVLAAGIVGLLLAGCSSPEPTIDE\n",
    )
    .unwrap();
    let out = bpcsr2fasta(dir.path(), &run_args(&["--graphs", "proteins.fasta"]));
    let err = stderr(&out);
    assert_eq!(out.status.code(), Some(1), "{err}");
    assert!(
        err.contains("reading graph 1 of")
            && err.contains("proteins.fasta (not a ProtGraph .bpcsr file?)"),
        "{err}"
    );
    assert!(!dir.path().join("out").join(STAGING_DIR).exists());
}

/// A working directory the run can't write `exceptions.log` into: the error names it.
#[cfg(unix)]
#[test]
fn a_working_directory_without_write_access_is_named() {
    use std::os::unix::fs::PermissionsExt;

    let case = random_case(7);
    let dir = setup(&case);
    let readonly = dir.path().join("readonly");
    fs::create_dir(&readonly).unwrap();
    fs::set_permissions(&readonly, fs::Permissions::from_mode(0o555)).unwrap();
    // root writes anyway: nothing to test then
    if fs::write(readonly.join("probe"), b"").is_ok() {
        return;
    }
    let path = |name: &str| dir.path().join(name).to_str().unwrap().to_owned();
    let (graphs, queries, outdir) = (path("database.bpcsr"), path("queries.csv"), path("out"));
    let out = bpcsr2fasta(
        &readonly,
        &run_args(&[
            "--graphs",
            &graphs,
            "--queries",
            &queries,
            "--outdir",
            &outdir,
        ]),
    );
    fs::set_permissions(&readonly, fs::Permissions::from_mode(0o755)).unwrap();
    let err = stderr(&out);
    assert_eq!(out.status.code(), Some(1), "{err}");
    assert!(
        err.contains("creating the log file exceptions.log in the working directory")
            && err.contains(readonly.to_str().unwrap()),
        "{err}"
    );
}
