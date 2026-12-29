//! The `recover_metadata` binary on a run's output: ids from flags and a file, the CSV on
//! stdout or in a file, `EMITTED` from the run's limits or the flags, and its errors.

use std::{
    collections::BTreeSet,
    fs,
    path::{Path, PathBuf},
    process::{Command, Output},
};

use tempfile::{TempDir, tempdir};

mod common;

use bpcsr_to_fasta::{input::open_graphs, run};
use common::run::{header_ids, multi_pass_case, params, write_input};

const HEADER: [&str; 10] = [
    "ID",
    "ACC",
    "SPOS",
    "EPOS",
    "MSSCLVG",
    "VARS",
    "PTMS",
    "MASS",
    "EMITTED",
    "QUALIFIERS",
];

/// A run's output (zipped) in `out` of the returned directory, with `database.bpcsr`
/// beside it, and the header ids of its peptides.
fn setup() -> (TempDir, PathBuf, Vec<u64>) {
    let case = multi_pass_case(301);
    let dir = tempdir().unwrap();
    let input = dir.path().join("database.bpcsr");
    write_input(&input, &case.graphs, false);
    let outdir = dir.path().join("out");
    run(
        &params(&outdir, true, 2, 64 << 20, 8),
        &case.intervals,
        open_graphs(&input).unwrap(),
    )
    .unwrap();
    let ids = header_ids(&outdir, true);
    assert!(ids.len() >= 4, "the case should find peptides");
    (dir, outdir, ids)
}

fn recover_metadata(outdir: &Path, args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_recover_metadata"))
        .arg("--outdir")
        .arg(outdir)
        .args(args)
        .output()
        .unwrap()
}

/// The CSV's rows (the header checked), from a successful run.
fn rows(out: &Output) -> Vec<Vec<String>> {
    assert!(out.status.success(), "stderr: {}", stderr(out));
    parse_csv(&out.stdout)
}

fn parse_csv(bytes: &[u8]) -> Vec<Vec<String>> {
    let mut reader = csv::Reader::from_reader(bytes);
    assert_eq!(reader.headers().unwrap(), HEADER.as_slice());
    reader
        .records()
        .map(|r| r.unwrap().iter().map(str::to_string).collect())
        .collect()
}

fn column(row: &[String], name: &str) -> String {
    row[HEADER.iter().position(|h| *h == name).unwrap()].clone()
}

fn stderr(out: &Output) -> String {
    String::from_utf8_lossy(&out.stderr).into_owned()
}

/// Ids from `--ids` and `--ids_file` together; every id gets rows, and the run would emit
/// at least one path of each (it did emit the peptide).
#[test]
fn every_requested_id_is_explained() {
    let (dir, outdir, ids) = setup();
    let ids_file = dir.path().join("ids.txt");
    fs::write(&ids_file, format!("{}\n\n  {}\n", ids[2], ids[3])).unwrap();

    let out = recover_metadata(
        &outdir,
        &[
            "--ids",
            &format!("{},{}", ids[0], ids[1]),
            "--ids_file",
            ids_file.to_str().unwrap(),
        ],
    );
    let rows = rows(&out);
    let got: BTreeSet<u64> = rows
        .iter()
        .map(|r| column(r, "ID").parse().unwrap())
        .collect();
    assert_eq!(got, ids[..4].iter().copied().collect());
    for id in &ids[..4] {
        assert!(
            rows.iter()
                .any(|r| column(r, "ID") == id.to_string() && column(r, "EMITTED") == "true"),
            "no emitted path for peptide {id}"
        );
    }
}

#[test]
fn output_flag_writes_the_csv_to_a_file() {
    let (dir, outdir, ids) = setup();
    let all = ids.iter().map(u64::to_string).collect::<Vec<_>>().join(",");
    let stdout = recover_metadata(&outdir, &["--ids", &all]);
    assert!(stdout.status.success(), "{}", stderr(&stdout));

    let csv = dir.path().join("recovered.csv");
    let to_file = recover_metadata(&outdir, &["--ids", &all, "--output", csv.to_str().unwrap()]);
    assert!(to_file.status.success(), "{}", stderr(&to_file));
    assert!(to_file.stdout.is_empty());
    assert_eq!(fs::read(&csv).unwrap(), stdout.stdout);
}

/// The flags replace the run's limits and queries for `EMITTED`.
#[test]
fn flags_override_the_runs_limits_and_queries() {
    let (dir, outdir, ids) = setup();
    let all = ids.iter().map(u64::to_string).collect::<Vec<_>>().join(",");
    let of_run = rows(&recover_metadata(&outdir, &["--ids", &all]));

    let zero = rows(&recover_metadata(
        &outdir,
        &[
            "--ids",
            &all,
            "--max_variants",
            "0",
            "--max_ptms",
            "0",
            "--max_missed_cleavages",
            "0",
        ],
    ));
    assert_eq!(of_run.len(), zero.len());
    let mut changed = 0;
    for (run, zero) in of_run.iter().zip(&zero) {
        assert_eq!(run[..8], zero[..8], "same paths in the same order");
        let plain = ["VARS", "PTMS", "MSSCLVG"]
            .iter()
            .all(|c| column(run, c) == "0");
        let want = column(run, "EMITTED") == "true" && plain;
        assert_eq!(column(zero, "EMITTED"), want.to_string(), "{run:?}");
        changed += (column(run, "EMITTED") != column(zero, "EMITTED")) as usize;
    }
    assert!(changed > 0, "the limits of 0 should exclude some paths");

    // a query no path's mass falls into
    let queries = dir.path().join("queries.csv");
    fs::write(&queries, "lower,upper\n9,10\n").unwrap();
    let none = rows(&recover_metadata(
        &outdir,
        &[
            "--ids",
            &all,
            "--queries",
            queries.to_str().unwrap(),
            "--lower_bound",
            "0",
            "--upper_bound",
            "10",
        ],
    ));
    assert_eq!(none.len(), of_run.len());
    assert!(none.iter().all(|r| column(r, "EMITTED") == "false"));
}

/// Errors exit with 1 and `error: <what>` on stderr.
#[test]
fn errors_exit_with_1_and_the_reason() {
    let (dir, outdir, ids) = setup();
    let id = ids[0].to_string();
    let bad_ids = dir.path().join("bad_ids.txt");
    fs::write(&bad_ids, "12\nabc\n").unwrap();
    let changed = dir.path().join("changed.bpcsr");
    let bytes = fs::read(dir.path().join("database.bpcsr")).unwrap();
    fs::write(&changed, &bytes[..bytes.len() - 1]).unwrap();
    let missing = dir.path().join("missing");

    let unknown = (ids.last().unwrap() + 1_000_000).to_string();
    let cases: [(&Path, Vec<&str>, &str); 5] = [
        (&outdir, vec![], "no peptide ids given"),
        (
            &outdir,
            vec!["--ids_file", bad_ids.to_str().unwrap()],
            "\"abc\" is not a peptide id",
        ),
        (&outdir, vec!["--ids", &unknown], &unknown),
        (
            &outdir,
            vec!["--ids", &id, "--graphs", changed.to_str().unwrap()],
            "not the input",
        ),
        (&missing, vec!["--ids", &id], "missing"),
    ];
    for (outdir, args, reason) in cases {
        let out = recover_metadata(outdir, &args);
        let err = stderr(&out);
        assert_eq!(out.status.code(), Some(1), "{args:?}: {err}");
        assert!(
            err.starts_with("error: ") && err.contains(reason),
            "{args:?}: {err}"
        );
    }

    // clap's own errors: a malformed id, an unknown flag
    for args in [["--ids", "x1"], ["--id", "1"]] {
        let out = recover_metadata(&outdir, &args);
        assert_eq!(out.status.code(), Some(2), "{args:?}: {}", stderr(&out));
    }
}
