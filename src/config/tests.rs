use std::{io::Write, path::PathBuf};

use rand::{Rng, RngExt};
use tempfile::NamedTempFile;

use clap::{CommandFactory, Parser, error::ErrorKind};
use tracing::level_filters::LevelFilter;

use crate::{
    config::{
        Cli, LogLevel, MemoryPlan,
        defaults::{
            DEFAULT_BATCH_KIB, DEFAULT_BUCKET_SIZE, DEFAULT_LIMIT, DEFAULT_LOWER_BOUND,
            DEFAULT_PASSES, DEFAULT_UPPER_BOUND, DEFAULT_ZIP_LEVEL, GIB,
            MIN_TABLE_BYTES_PER_WRITER, SHARD_DEDUP_MEMORY_PERCENT, WRITERS_PER_THREAD,
        },
        read_query_csv,
    },
    graph::PathLimits,
    model::{MAX_DA, WEIGHT_FACTOR},
    traversal::TraversalParams,
};

use super::{EndOfTraversal, RunParams, run_params::threads_within_file_handles};

/// 100 GiB, 80 GiB of it for the tables.
fn params(exit_after_run: bool) -> RunParams {
    RunParams {
        outdir: PathBuf::new(),
        zip: None,
        passes: 1,
        keep_graphs: true,
        traversal: TraversalParams {
            threads: 1,
            limits: PathLimits {
                variants: 3,
                ptms: 3,
                missed_cleavages: 3,
            },
            bucket_size: 16,
            table_budget: (80 * GIB) as usize,
            batch_bytes: 16 << 10,
            spill_budget: 0,
            max_file_handles: None,
            keep_graphs_up_to: None,
        },
        memory: 100 * GIB,
        dedup_budget: 70 * GIB,
        exit_after_run,
    }
}

#[test]
fn tables_are_freed_only_for_a_spill_that_does_not_fit_beside_them() {
    let p = params(true);
    let keep = |budget| EndOfTraversal {
        free_tables: false,
        dedup_budget: budget,
    };
    let free = EndOfTraversal {
        free_tables: true,
        dedup_budget: 70 * GIB,
    };
    assert_eq!(p.end_of_traversal(None), keep(0));
    // production: a small spill fits into the 20 GiB beside the tables
    assert_eq!(p.end_of_traversal(Some(GIB)), keep(20 * GIB));
    assert_eq!(p.end_of_traversal(Some(20 * GIB)), keep(20 * GIB));
    assert_eq!(p.end_of_traversal(Some(20 * GIB + 1)), free);
    // runs in one process (tests) always free them
    let p = params(false);
    for need in [None, Some(0), Some(GIB), Some(50 * GIB)] {
        assert_eq!(p.end_of_traversal(need), free);
    }
}

const N: usize = 200;
const LOWER_BOUND: i64 = 10;
const UPPER_BOUND: i64 = 10000;

/// Generates a random f64 in [min, max], rounded to WEIGHT_FACTOR precision
/// so that (value * WEIGHT_FACTOR).round() as i64 is exact / lossless.
fn random_value(rng: &mut impl Rng, min: f64, max: f64) -> f64 {
    let raw = rng.random_range(min..=max);
    (raw * WEIGHT_FACTOR as f64).round() / WEIGHT_FACTOR as f64
}

/// Writes N random rows to a temp CSV and returns the file plus
/// the expected scaled (lower, upper) pairs, computed independently
/// of read_query_csv's internal logic.
fn write_random_csv(n: usize, min: f64, max: f64) -> (NamedTempFile, Vec<(i64, i64)>) {
    let mut rng = rand::rng();
    let mut file = NamedTempFile::new().expect("failed to create temp file");
    let mut expected = Vec::with_capacity(n);

    writeln!(file, "lower,upper").unwrap();

    for _ in 0..n {
        let a = random_value(&mut rng, min, max);
        let b = random_value(&mut rng, min, max);
        let (lo, hi) = if a <= b { (a, b) } else { (b, a) };

        writeln!(file, "{},{}", lo, hi).unwrap();

        let exp_lower = (lo * WEIGHT_FACTOR as f64).round() as i64;
        let exp_upper = (hi * WEIGHT_FACTOR as f64).round() as i64;
        expected.push((exp_lower, exp_upper));
    }

    file.flush().unwrap();
    (file, expected)
}

#[test]
fn test_read_query_csv_random_intervals() {
    let (file, expected) = write_random_csv(N, LOWER_BOUND as f64, UPPER_BOUND as f64);
    let path = file.path().to_path_buf();

    let result = read_query_csv(&path, LOWER_BOUND, UPPER_BOUND);
    assert!(result.is_ok(), "read_query_csv failed: {:?}", result.err());

    let queries = result.unwrap();
    assert_eq!(queries.outside, 0);
    let intervals = queries.intervals;
    assert_eq!(intervals.len(), N);

    let scaled_lower_bound = LOWER_BOUND * WEIGHT_FACTOR;
    let scaled_upper_bound = UPPER_BOUND * WEIGHT_FACTOR;

    for (interval, (exp_lower, exp_upper)) in intervals.iter().zip(expected.iter()) {
        // Exact match against independently computed expected values
        assert_eq!(interval.lower, *exp_lower);
        assert_eq!(interval.upper, *exp_upper);

        // Invariants: valid ordering and within clamped bounds
        assert!(interval.lower <= interval.upper);
        assert!(interval.lower >= scaled_lower_bound);
        assert!(interval.upper <= scaled_upper_bound);
    }
}

#[test]
fn ranges_are_cut_to_the_global_bounds_and_left_out_wholly_beyond_them() {
    let mut file = NamedTempFile::new().expect("failed to create temp file");
    // bounds 10..=10000 Da
    writeln!(file, "lower,upper").unwrap();
    writeln!(file, "1,5").unwrap(); // below: left out
    writeln!(file, "5,20").unwrap(); // reaches in: cut to 10..20
    writeln!(file, "1,10").unwrap(); // touches the lower bound: the point 10
    writeln!(file, "9990,20000").unwrap(); // reaches out: cut to 9990..10000
    writeln!(file, "10000.5,20000").unwrap(); // above: left out
    file.flush().unwrap();

    let queries = read_query_csv(file.path(), LOWER_BOUND, UPPER_BOUND).unwrap();
    let da = |x: i64| x * WEIGHT_FACTOR;
    let got: Vec<_> = queries
        .intervals
        .iter()
        .map(|i| (i.lower, i.upper))
        .collect();
    assert_eq!(
        got,
        [(da(10), da(20)), (da(10), da(10)), (da(9990), da(10000))]
    );
    assert_eq!(queries.outside, 2);
}

#[test]
fn an_inverted_range_is_an_error_even_outside_the_bounds() {
    let mut file = NamedTempFile::new().expect("failed to create temp file");
    writeln!(file, "lower,upper").unwrap();
    writeln!(file, "6,5").unwrap();
    file.flush().unwrap();
    let err = format!(
        "{:#}",
        read_query_csv(file.path(), LOWER_BOUND, UPPER_BOUND).unwrap_err()
    );
    assert!(err.contains("lower bound above upper bound"), "{err}");
}

#[test]
fn test_read_query_csv_rejects_inverted_bounds() {
    let mut file = NamedTempFile::new().expect("failed to create temp file");
    writeln!(file, "lower,upper").unwrap();
    writeln!(file, "50,60").unwrap();
    file.flush().unwrap();

    let path = file.path().to_path_buf();
    let err = read_query_csv(&path, UPPER_BOUND, LOWER_BOUND) // inverted on purpose
        .unwrap_err()
        .to_string();
    assert!(err.contains("--lower_bound"), "{err}");
}

/// `content` as a query file, read with the bounds `lower..=upper` Da; the error with its
/// context (file, line).
fn read_queries(content: &str, lower: i64, upper: i64) -> Result<Vec<(i64, i64)>, String> {
    let mut file = NamedTempFile::new().expect("failed to create temp file");
    file.write_all(content.as_bytes()).unwrap();
    file.flush().unwrap();
    read_query_csv(file.path(), lower, upper)
        .map(|q| q.intervals.iter().map(|i| (i.lower, i.upper)).collect())
        .map_err(|e| format!("{e:#}"))
}

#[test]
fn query_files_are_strict_and_errors_name_the_line() {
    let cases = [
        ("", "the file is empty"),
        ("lower,upper\n", "only its header"),
        ("upper,lower\n600,700\n", "found `upper,lower`"),
        ("lower,upper,x\n600,700,1\n", "found `lower,upper,x`"),
        ("lower;upper\n600;700\n", "found `lower;upper`"),
        ("lower,upper\n600,700,1\n", "3 fields"),
        ("lower,upper\n600\n", "1 field"),
        (
            "lower,upper\n600,700\nNaN,700\n",
            "line 3: \"NaN\" is not a mass in Da",
        ),
        (
            "lower,upper\n600,inf\n",
            "line 2: \"inf\" is not a mass in Da",
        ),
        (
            "lower,upper\n-inf,700\n",
            "line 2: \"-inf\" is not a mass in Da",
        ),
        (
            "lower,upper\nsix,7\n",
            "line 2: \"six\" is not a mass in Da",
        ),
        (
            "lower,upper\n 600,700\n",
            "line 2: \" 600\" is not a mass in Da",
        ),
        ("lower,upper\n-10,700\n", "line 2: -10 Da is negative"),
        (
            "lower,upper\n600,9223372037\n",
            "line 2: 9223372037 Da is above",
        ),
        ("lower,upper\n700,600\n", "line 2: empty interval"),
    ];
    for (content, expected) in cases {
        let err = read_queries(content, LOWER_BOUND, UPPER_BOUND).unwrap_err();
        assert!(err.contains(expected), "{content:?}: {err}");
        assert!(err.contains("reading queries from"), "{content:?}: {err}");
    }
}

#[test]
fn a_query_file_with_no_range_within_the_bounds_is_an_error() {
    // bounds 10..=10000 Da: both ranges lie below
    let err = read_queries("lower,upper\n1,5\n2,3\n", LOWER_BOUND, UPPER_BOUND).unwrap_err();
    assert!(
        err.contains("no query range of") && err.contains("all 2 are outside"),
        "{err}"
    );
    // one inside is enough (the other is left out and counted, see above)
    assert_eq!(
        read_queries("lower,upper\n1,5\n20,30\n", LOWER_BOUND, UPPER_BOUND).unwrap(),
        [(20 * WEIGHT_FACTOR, 30 * WEIGHT_FACTOR)]
    );
}

#[test]
fn masses_up_to_max_da_convert_without_overflow() {
    let got = read_queries("lower,upper\n0,9223372036\n", 0, MAX_DA).unwrap();
    assert_eq!(got, [(0, MAX_DA * WEIGHT_FACTOR)]);
    assert!(MAX_DA.checked_mul(WEIGHT_FACTOR).is_some());
    assert!((MAX_DA + 1).checked_mul(WEIGHT_FACTOR).is_none());
}

// ---- command line ----

/// The required arguments plus `extra`.
fn parse(extra: &[&str]) -> Result<Cli, clap::Error> {
    let required = [
        "bpcsr_to_fasta",
        "--graphs",
        "in.bpcsr",
        "--queries",
        "q.csv",
        "--outdir",
        "out",
        "--memory",
        "10",
    ];
    Cli::try_parse_from(required.iter().chain(extra))
}

#[test]
fn cli_defaults_come_from_config_defaults() {
    let cli = parse(&[]).unwrap();
    assert_eq!(
        (cli.max_variants, cli.max_ptms, cli.max_missed_cleavages),
        (DEFAULT_LIMIT, DEFAULT_LIMIT, DEFAULT_LIMIT)
    );
    assert_eq!(
        (cli.lower_bound, cli.upper_bound),
        (DEFAULT_LOWER_BOUND, DEFAULT_UPPER_BOUND)
    );
    assert_eq!(cli.zip_level, DEFAULT_ZIP_LEVEL);
    assert_eq!(cli.bucket_size, DEFAULT_BUCKET_SIZE);
    assert_eq!(cli.passes, DEFAULT_PASSES);
    assert_eq!(cli.log_level, LogLevel::Info);
    assert!(!cli.no_zip, "the output is gzipped by default");
    assert!(!cli.no_keep_graphs, "graphs are kept by default");
    assert_eq!((cli.threads, cli.max_file_handles), (None, None));
    assert_eq!(cli.graphs, PathBuf::from("in.bpcsr"));
}

#[test]
fn cli_names_every_flag() {
    let cli = parse(&[
        "--no_zip",
        "--zip_level",
        "9",
        "--max_variants",
        "5",
        "--max_ptms",
        "2",
        "--max_missed_cleavages",
        "1",
        "--lower_bound",
        "500",
        "--upper_bound",
        "5000",
        "--bucket_size",
        "8",
        "--passes",
        "3",
        "--log_level",
        "debug",
        "--threads",
        "4",
        "--max_file_handles",
        "100",
        "--no_keep_graphs",
    ])
    .unwrap();
    assert!(cli.no_zip);
    assert_eq!(cli.zip_level, 9);
    assert_eq!(
        (cli.max_variants, cli.max_ptms, cli.max_missed_cleavages),
        (5, 2, 1)
    );
    assert_eq!((cli.lower_bound, cli.upper_bound), (500, 5000));
    assert_eq!((cli.bucket_size, cli.passes), (8, 3));
    assert_eq!(cli.log_level, LogLevel::Debug);
    assert_eq!((cli.threads, cli.max_file_handles), (Some(4), Some(100)));
    assert!(cli.no_keep_graphs);
}

#[test]
fn cli_refuses_missing_out_of_range_and_old_arguments() {
    let no_memory =
        Cli::try_parse_from(["x", "--graphs", "a", "--queries", "b", "--outdir", "c"]).unwrap_err();
    assert_eq!(no_memory.kind(), ErrorKind::MissingRequiredArgument);
    for bad in [
        &["--max_variants", "255"][..],
        &["--max_ptms", "255"],
        &["--zip_level", "10"],
        &["--passes", "0"],
        &["--bucket_size", "0"],
        &["--threads", "0"],
        &["--log_level", "trace"],
        &["--pass_split", "hash"],
    ] {
        assert!(parse(bad).is_err(), "{bad:?}");
    }
    // global bounds within 0..=MAX_DA, --memory at least 1
    for bad in [
        &["--lower_bound=-1"][..],
        &["--upper_bound=-1"],
        &["--lower_bound", "9223372037"],
        &["--upper_bound", "9223372037"],
    ] {
        let err = parse(bad).unwrap_err();
        assert_eq!(err.kind(), ErrorKind::ValueValidation, "{bad:?}: {err}");
    }
    assert_eq!(
        parse(&["--upper_bound", "9223372036"]).unwrap().upper_bound,
        MAX_DA
    );
    // the batch size: within 16 KiB-4 MiB, in KiB; hidden from --help
    for bad in ["15", "4097", "0"] {
        let err = parse(&["--batch_kib", bad]).unwrap_err();
        assert_eq!(
            err.kind(),
            ErrorKind::ValueValidation,
            "--batch_kib {bad}: {err}"
        );
    }
    let batch = |args: &[&str]| {
        RunParams::from_cli(&parse(args).unwrap())
            .unwrap()
            .traversal
            .batch_bytes
    };
    assert_eq!(batch(&["--batch_kib", "64"]), 64 << 10);
    assert_eq!(batch(&["--batch_kib", "4096"]), 4 << 20);
    assert!(
        !Cli::command()
            .render_help()
            .to_string()
            .contains("batch_kib")
    );
    let no_memory = [
        "x",
        "--graphs",
        "a",
        "--queries",
        "b",
        "--outdir",
        "c",
        "--memory",
        "0",
    ];
    let err = Cli::try_parse_from(no_memory).unwrap_err();
    assert_eq!(err.kind(), ErrorKind::ValueValidation, "{err}");
    // the names before the rename are gone
    for old in ["--max_vars", "--avail_processors", "--avail_memory"] {
        let err = parse(&[old, "3"]).unwrap_err();
        assert_eq!(err.kind(), ErrorKind::UnknownArgument, "{old}");
    }
    // gzip is the default; the flag that asked for it is gone
    for old in ["--zip", "-z"] {
        let err = parse(&[old, "3"]).unwrap_err();
        assert_eq!(err.kind(), ErrorKind::UnknownArgument, "{old}");
    }
    // long flags only
    for short in ["-g", "-q", "-o", "-v", "-c", "-l", "-u", "-p"] {
        let err = parse(&[short, "3"]).unwrap_err();
        assert_eq!(err.kind(), ErrorKind::UnknownArgument, "{short}");
    }
}

#[test]
fn run_params_follow_the_command_line() {
    let cli = parse(&[
        "--max_variants",
        "4",
        "--max_ptms",
        "2",
        "--max_missed_cleavages",
        "1",
        "--threads",
        "3",
        "--passes",
        "2",
    ])
    .unwrap();
    let p = RunParams::from_cli(&cli).unwrap();
    assert_eq!(
        p.traversal.limits,
        PathLimits {
            variants: 4,
            ptms: 2,
            missed_cleavages: 1
        }
    );
    assert_eq!((p.traversal.threads, p.passes), (3, 2));
    assert_eq!(p.zip, Some(DEFAULT_ZIP_LEVEL), "gzipped by default");
    assert!(p.exit_after_run);
    assert_eq!(p.outdir, PathBuf::from("out"));

    let memory = 10 * GIB;
    assert_eq!(p.memory, memory);
    let share = |percent: u64| memory / 100 * percent;
    let batch_bytes = (DEFAULT_BATCH_KIB as usize) << 10;
    let plan = MemoryPlan::new(memory, 3, batch_bytes).unwrap();
    assert_eq!(p.traversal.table_budget as u64, plan.tables);
    assert_eq!(p.traversal.batch_bytes, batch_bytes);
    assert_eq!(p.traversal.spill_budget as u64, plan.spill_buffers);
    assert_eq!(p.dedup_budget, share(SHARD_DEDUP_MEMORY_PERCENT));

    let zip = |args: &[&str]| RunParams::from_cli(&parse(args).unwrap()).unwrap().zip;
    assert_eq!(zip(&["--zip_level", "6"]), Some(6));
    assert_eq!(zip(&["--no_zip", "--zip_level", "6"]), None);
}

#[test]
fn log_levels_map_to_filters() {
    assert_eq!(LogLevel::Info.filter(), LevelFilter::INFO);
    assert_eq!(LogLevel::Debug.filter(), LevelFilter::DEBUG);
}

/// The tables get what the counted uses and the headroom leave: on the production setting
/// (110 GiB, 32 threads, 256 KiB batches) far more than the old fixed 80%, and every part
/// adds up to `--memory`.
#[test]
fn the_tables_get_what_the_rest_leaves() {
    let memory = 110 * GIB;
    let plan = MemoryPlan::new(memory, 32, 256 << 10).unwrap();
    // 2112 buffers of 256 KiB
    assert_eq!(plan.batch_pool, 2112 * (256 << 10));
    assert_eq!(
        plan.tables
            + plan.batch_pool
            + plan.spill_buffers
            + plan.read_ahead
            + plan.output
            + plan.headroom,
        memory
    );
    let percent = plan.tables as f64 * 100.0 / memory as f64;
    assert!((90.0..99.0).contains(&percent), "{percent:.1}%");

    // more threads or larger batches leave the tables less
    let more = MemoryPlan::new(memory, 64, 256 << 10).unwrap();
    assert!(more.tables < plan.tables);
    let larger = MemoryPlan::new(memory, 32, 1 << 20).unwrap();
    assert!(larger.tables < plan.tables);
}

/// Too many threads for the memory: the plan doesn't fit beyond `max_threads`, an explicit
/// `--threads` is an error naming the most that fit, a detected count is lowered to it.
#[test]
fn too_many_threads_for_the_memory_are_refused_or_lowered() {
    let memory = GIB;
    let batch = 256 << 10;
    let max = MemoryPlan::max_threads(memory, batch);
    assert!(max >= 2, "the test fixtures run 2 threads in 1 GiB: {max}");
    let at_max = MemoryPlan::new(memory, max, batch).unwrap();
    let writers = (WRITERS_PER_THREAD * max) as u64;
    assert!(at_max.tables >= writers * MIN_TABLE_BYTES_PER_WRITER);
    assert!(MemoryPlan::new(memory, max + 1, batch).is_none());

    let err = MemoryPlan::for_threads(memory, max + 1, true, batch).unwrap_err();
    let msg = format!("{err:#}");
    assert!(
        msg.contains(&format!("--threads {}", max + 1)) && msg.contains(&format!("at most {max}")),
        "{msg}"
    );
    let lowered = MemoryPlan::for_threads(memory, 1000, false, batch).unwrap();
    assert_eq!(lowered.threads, max);
    // a fitting count is used as is, explicit or not
    for explicit in [true, false] {
        assert_eq!(
            MemoryPlan::for_threads(memory, 2, explicit, batch)
                .unwrap()
                .threads,
            2
        );
    }
    // the command line (`parse` gives --memory 10): an explicit count beyond the most is an
    // error before the run
    let too_many = (MemoryPlan::max_threads(10 * GIB, batch) + 1).to_string();
    let cli = parse(&["--threads", &too_many]).unwrap();
    assert!(RunParams::from_cli(&cli).is_err());
}

/// Memory too small for even one thread is an error, whatever the thread count.
#[test]
fn memory_too_small_for_one_thread_is_an_error() {
    // below the fixed reservations (output queues, read-ahead, headroom)
    let tiny = 200 << 20;
    assert_eq!(MemoryPlan::max_threads(tiny, 256 << 10), 0);
    let err = MemoryPlan::for_threads(tiny, 1, false, 256 << 10).unwrap_err();
    assert!(
        format!("{err:#}").contains("too small even for 1 worker thread"),
        "{err:#}"
    );
}

/// Every writer needs one spill file open: threads beyond what the spill files allow are an
/// error if given, lowered if detected; no file even for one thread is an error.
#[test]
fn threads_need_one_spill_file_per_writer() {
    // --max_file_handles 10: 10 / WRITERS_PER_THREAD threads fit
    let fit = 10 / WRITERS_PER_THREAD;
    assert_eq!(
        threads_within_file_handles(fit, true, Some(10)).unwrap(),
        fit
    );
    assert_eq!(
        threads_within_file_handles(64, false, Some(10)).unwrap(),
        fit
    );
    let err = format!(
        "{:#}",
        threads_within_file_handles(fit + 1, true, Some(10)).unwrap_err()
    );
    assert!(
        err.contains("--max_file_handles 10") && err.contains(&format!("at most {fit} thread")),
        "{err}"
    );
    let err = format!(
        "{:#}",
        threads_within_file_handles(1, false, Some(1)).unwrap_err()
    );
    assert!(err.contains("even 1 worker thread"), "{err}");

    // the same through the command line
    let cli = parse(&["--threads", "8", "--max_file_handles", "10"]).unwrap();
    let err = format!("{:#}", RunParams::from_cli(&cli).unwrap_err());
    assert!(err.contains("--threads 8 needs"), "{err}");
}
