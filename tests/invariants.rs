//! The core claims of a run, end to end through `run`:
//! - a peptide is emitted exactly when one of its paths is within the limits and its total
//!   weight lies in a query (checked against an oracle that ignores the pdbs);
//! - dedup is exact however the work is split: in memory, partly or wholly spilled, over
//!   several writers and passes (also for a sequence with several masses), and for
//!   sequences found many times;
//! - edge cases of the traversal: query bounds, the largest limits, long peptides.

use rand::{RngExt, SeedableRng, rngs::StdRng};
use tempfile::tempdir;

mod common;

use bpcsr_to_fasta::{
    config::{RunParams, RunReport},
    graph::{MAX_PTMS, MAX_VARIANTS, PathLimits},
    input::{GRAPH_INDEX_FILE, open_graphs},
    model::{Interval, merge_intervals},
    output::STAGING_DIR,
    run,
};
use common::{
    fixture::{TestGraph, chain_graph, make_consistent, random_graph, with_loose_pdbs},
    run::{
        Case, LIMITS, Peptides, expected, expected_by_mass, expected_with, multi_pass_case, params,
        random_case, read_output, write_input,
    },
};

/// Runs `case` with [`params`] as `set` changes them.
fn run_case(case: &Case, set: impl FnOnce(&mut RunParams)) -> (Peptides, RunReport) {
    let dir = tempdir().unwrap();
    let input = dir.path().join("database.bpcsr");
    write_input(&input, &case.graphs, false);
    let outdir = dir.path().join("out");
    let mut p = params(&outdir, false, 2, 64 << 20, 8);
    set(&mut p);
    let report = run(&p, &case.intervals, open_graphs(&input).unwrap()).unwrap();
    assert!(
        !outdir.join(STAGING_DIR).exists(),
        "staging dir left behind"
    );
    (read_output(&outdir, p.zip.is_some()), report)
}

fn tables(p: &mut RunParams, table_budget: usize, bucket_size: usize) {
    p.traversal.table_budget = table_budget;
    p.traversal.bucket_size = bucket_size;
}

/// Many consistent graphs, each three times under different accessions (`P0`–`P8`,
/// shared), and a few wide queries: a few hundred peptides, each found several times,
/// enough to fill small tables only in part.
fn big_case(seed: u64) -> Case {
    let mut rng = StdRng::seed_from_u64(seed);
    let graphs = (0..15)
        .flat_map(|_| {
            let (n, p) = (rng.random_range(5..30), rng.random_range(1..4));
            let g = make_consistent(random_graph(&mut rng, n, p));
            let accessions: Vec<String> = (0..3)
                .map(|_| format!("P{}", rng.random_range(0..9)))
                .collect();
            accessions.into_iter().map(move |acc| {
                let mut g = g.clone();
                g.accessions[0] = acc;
                g
            })
        })
        .collect();
    let intervals = (0..3)
        .map(|_| {
            let lower = rng.random_range(0..150);
            Interval {
                lower,
                upper: lower + rng.random_range(30..120),
            }
        })
        .collect();
    Case {
        graphs,
        intervals: merge_intervals(intervals).into_vec(),
    }
}

/// The run's output is the oracle's (pdbs ignored), in every way the work can be split:
/// threads, passes, table sizes from roomy to none, plain and zipped. Loose pdbs give the
/// same output.
#[test]
fn runs_emit_exactly_the_peptides_whose_mass_is_in_a_query() {
    let mut total = 0;
    for seed in 400..412 {
        let mut case = multi_pass_case(seed);
        if seed % 3 == 0 {
            case.graphs = case.graphs.into_iter().map(with_loose_pdbs).collect();
        }
        let want = expected_by_mass(&case.graphs, &case.intervals, LIMITS);
        let (got, report) = run_case(&case, |p| {
            p.traversal.threads = 1 + seed as usize % 3;
            p.passes = 1 + seed as usize % 4;
            p.zip = (seed % 2 == 0).then_some(1);
            if seed % 4 >= 2 {
                tables(p, 0, 1 + seed as usize % 2);
            }
        });
        assert_eq!(got, want, "seed {seed}");
        assert_eq!(report.output.peptides as usize, want.len());
        total += want.len();
    }
    assert!(total > 60, "test cases produce too few peptides ({total})");
}

/// Small tables: some buckets evict and go to disk, the others are written straight from
/// memory. Both halves together are exact, with no sequence in both.
#[test]
fn partly_spilled_runs_merge_memory_and_disk_exactly() {
    let mut partly = 0;
    for seed in 0..6 {
        let case = big_case(seed);
        let want = expected_by_mass(&case.graphs, &case.intervals, LIMITS);
        for (table_budget, bucket_size) in [(8 << 10, 4), (16 << 10, 2), (32 << 10, 4)] {
            let (got, report) = run_case(&case, |p| {
                p.traversal.threads = 3;
                tables(p, table_budget, bucket_size);
            });
            assert_eq!(got, want, "seed {seed}, {table_budget} B tables");
            let peptides = report.output.peptides;
            assert!(report.direct <= peptides);
            assert_eq!(
                report.spilled,
                report.direct < peptides,
                "seed {seed}: spilled runs merge some peptides from disk"
            );
            partly += (report.direct > 0 && report.direct < peptides) as usize;
        }
    }
    assert!(partly >= 9, "only {partly} of 18 runs spilled in part");
}

/// A merge with far less memory than the spill: the spill files are split (by sequence
/// hash) until each fits a merge thread, and the result is still exact.
#[test]
fn spill_files_larger_than_the_merge_memory_are_split_exactly() {
    let mut spilled = 0;
    for seed in 0..6 {
        let case = big_case(seed);
        let want = expected_by_mass(&case.graphs, &case.intervals, LIMITS);
        for dedup_budget in [2 << 10, 8 << 10] {
            let (got, report) = run_case(&case, |p| {
                p.traversal.threads = 3;
                tables(p, 8 << 10, 4);
                p.dedup_budget = dedup_budget;
            });
            assert_eq!(got, want, "seed {seed}, {dedup_budget} B to merge");
            spilled += report.spilled as usize;
        }
    }
    assert!(spilled >= 8, "only {spilled} of 12 runs spilled");
}

/// One sequence found in many graphs, many times each: all copies merge into one entry
/// with each accession once, whether they meet in memory, on disk or both.
#[test]
fn sequences_found_many_times_merge_into_one_entry() {
    let intervals = vec![Interval {
        lower: 0,
        upper: 400,
    }];
    // the first random graph with a moderate number of peptides
    let mut rng = StdRng::seed_from_u64(77);
    let base = std::iter::repeat_with(|| make_consistent(random_graph(&mut rng, 15, 3)))
        .find(|g| {
            let n = expected_by_mass(std::slice::from_ref(g), &intervals, LIMITS).len();
            (5..100).contains(&n)
        })
        .unwrap();
    // 60 copies under 15 accessions: every accession 4 times
    let graphs: Vec<TestGraph> = (0..60)
        .map(|i| TestGraph {
            accessions: vec![format!("A{:02}", i % 15), "SECOND".into()],
            ..base.clone()
        })
        .collect();
    let case = Case { graphs, intervals };
    let want = expected_by_mass(&case.graphs, &case.intervals, LIMITS);
    assert!(want.len() >= 5, "too few peptides ({})", want.len());
    assert!(want.iter().all(|(_, accs)| accs.len() == 15));

    for (table_budget, bucket_size, threads) in [(64 << 20, 8, 2), (2 << 10, 2, 3), (0, 1, 1)] {
        let (got, report) = run_case(&case, |p| {
            p.traversal.threads = threads;
            tables(p, table_budget, bucket_size);
        });
        assert_eq!(got, want, "{table_budget} B tables");
        assert_eq!(report.output.accessions as usize, want.len() * 15);
        assert_eq!(
            report.spilled,
            table_budget < 1 << 20,
            "{table_budget} B tables"
        );
    }
}

/// Query bounds are inclusive, to the last unit, also at the end of a run.
#[test]
fn query_bounds_are_inclusive() {
    // PEP (100), TIDE (50); paths PEPTIDE (150), PEP (100, start→PEP→end), TIDE (50)
    let graph = chain_graph("P1", &[("PEP", 100), ("TIDE", 50)], &[(0, 2), (1, 3)]);
    let q = |lower, upper| Interval { lower, upper };
    let cases: [(Vec<Interval>, &[&str]); 6] = [
        (vec![q(150, 150)], &["PEPTIDE"]),
        (vec![q(151, 200)], &[]),
        (vec![q(101, 149)], &[]),
        (vec![q(50, 50), q(100, 100)], &["PEP", "TIDE"]),
        (vec![q(0, 49), q(51, 99)], &[]),
        (vec![q(50, 150)], &["PEP", "PEPTIDE", "TIDE"]),
    ];
    for (intervals, want) in cases {
        let case = Case {
            graphs: vec![graph.clone()],
            intervals,
        };
        let got: Vec<String> = run_case(&case, |p| p.passes = 2)
            .0
            .into_iter()
            .map(|(seq, _)| seq)
            .collect();
        assert_eq!(got, want, "{:?}", case.intervals);
    }
}

/// The largest limits the edge format stores: variant counts at the 255 cap (never
/// within a limit) are still pruned, everything below passes.
#[test]
fn the_largest_limits_are_exact() {
    let limits = PathLimits {
        variants: MAX_VARIANTS,
        ptms: MAX_PTMS,
        missed_cleavages: 2,
    };
    let mut more = 0;
    for seed in 600..606 {
        let case = random_case(seed);
        let want = expected_with(&case.graphs, &case.intervals, limits);
        let (got, _) = run_case(&case, |p| p.traversal.limits = limits);
        assert_eq!(got, want, "seed {seed}");
        more += want.len() - expected_with(&case.graphs, &case.intervals, LIMITS).len();
    }
    assert!(more > 0, "the largest limits should find more peptides");
}

/// A peptide far longer than any mass bound allows (2000 residues, one node each): the
/// depth-first search goes that deep, and the output holds it whole.
#[test]
fn long_peptides_are_found_whole() {
    let letters = b"ACDEFGHIKLMNPQRSTVWY";
    let residues: Vec<String> = (0..2000)
        .map(|i| (letters[i % letters.len()] as char).to_string())
        .collect();
    let nodes: Vec<(&str, i64)> = residues.iter().map(|r| (r.as_str(), 1)).collect();
    let case = Case {
        graphs: vec![chain_graph("LONG", &nodes, &[])],
        intervals: vec![Interval {
            lower: 2000,
            upper: 2000,
        }],
    };
    let (got, _) = run_case(&case, |p| p.traversal.threads = 1);
    assert_eq!(got, vec![(residues.concat(), vec!["LONG".to_string()])]);
}

/// A sequence with two masses (as with and without a variable modification) in queries
/// far apart: in any number of passes it belongs to one pass and is written once, with
/// both accessions. (Passes split by mass range wrote it once per pass.)
#[test]
fn a_sequence_with_two_masses_is_written_once_in_any_number_of_passes() {
    let case = Case {
        graphs: vec![
            chain_graph("P1", &[("PEPMTIDE", 100)], &[]),
            chain_graph("P2", &[("PEPMTIDE", 900)], &[]),
        ],
        intervals: vec![
            Interval {
                lower: 100,
                upper: 100,
            },
            Interval {
                lower: 900,
                upper: 900,
            },
        ],
    };
    let both = vec![("PEPMTIDE".to_string(), vec!["P1".into(), "P2".into()])];
    for passes in [1, 2, 3, 8] {
        let (got, report) = run_case(&case, |p| p.passes = passes);
        assert_eq!(got, both, "{passes} passes");
        assert_eq!(report.passes, passes);
    }
}

/// Random graphs, where one sequence often has several masses: several passes are exact,
/// with roomy and with tiny tables.
#[test]
fn passes_are_exact_for_sequences_with_several_masses() {
    for seed in 700..712 {
        let case = random_case(seed);
        let want = expected(&case.graphs, &case.intervals);
        let passes = 2 + seed as usize % 3;
        let (got, report) = run_case(&case, |p| {
            p.passes = passes;
            p.traversal.threads = 1 + seed as usize % 3;
            if seed % 2 == 0 {
                tables(p, 0, 1);
            }
        });
        assert_eq!(got, want, "seed {seed}, {passes} passes");
        assert_eq!(report.passes, passes);
    }
}

/// Graphs kept in memory after the first pass (the default) give the same output as
/// reading them again in every pass (`--no_keep_graphs`): plain and gzipped input, roomy
/// and small tables.
#[test]
fn kept_graphs_give_the_same_peptides_as_reading_again() {
    for (seed, keep) in (720..736).zip([true, false].into_iter().cycle()) {
        let case = random_case(seed);
        let want = expected(&case.graphs, &case.intervals);
        let passes = 2 + seed as usize % 3;
        let gzip = seed % 2 == 0;
        let dir = tempdir().unwrap();
        let input = dir.path().join("database.bpcsr");
        write_input(&input, &case.graphs, gzip);
        let outdir = dir.path().join("out");
        let mut p = params(&outdir, false, 2, 64 << 20, 8);
        p.passes = passes;
        p.keep_graphs = keep;
        if seed % 4 >= 2 {
            // tables just big enough for the kept graphs' reservation: they spill
            let input_size = std::fs::metadata(&input).unwrap().len() as usize;
            tables(&mut p, input_size * 6, 1);
        }
        let report = run(&p, &case.intervals, open_graphs(&input).unwrap()).unwrap();
        assert_eq!(report.passes, passes);
        assert_eq!(
            read_output(&outdir, false),
            want,
            "seed {seed}, gzip {gzip}"
        );
        // the first pass read the input to the end, so recovery has its index
        assert!(outdir.join(GRAPH_INDEX_FILE).exists(), "seed {seed}");
    }
}
