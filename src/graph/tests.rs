//! Arena traversal compared against the naive reference traversal and the pdb-free
//! oracle from `fixture`.

use std::{io::Cursor, path::PathBuf};

use rand::{RngExt, SeedableRng, rngs::StdRng};

use crate::{
    graph::{
        MAX_PTMS, MAX_VARIANTS, PathLimits, PathState, ProteinGraph, ROOT, RawEdge, RawNode,
        TraversalContext,
    },
    input::{AccessionTable, read_single_graph},
    model::{Interval, QueryIndex, WEIGHT_FACTOR, merge_intervals, pack_codes_into, unpack_into},
    test_common::fixture::{
        PDB_SENTINEL, TestGraph, make_consistent, parse_bpcsr, peptides_by_mass, random_graph,
        reference_peptides, with_loose_pdbs, write_bpcsr,
    },
    traversal::TraversalJob,
};

fn to_graph(tg: &TestGraph) -> ProteinGraph {
    let bytes = write_bpcsr(std::slice::from_ref(tg));
    read_single_graph(
        tg.accessions.len() as u32,
        &mut Cursor::new(&bytes[4..]),
        &mut AccessionTable::default(),
    )
    .unwrap()
}

fn ctx(queries: Vec<Interval>, max_variants: u16, max_missed_cleavages: u16) -> TraversalContext {
    ctx_ptms(queries, max_variants, MAX_PTMS, max_missed_cleavages)
}

fn ctx_ptms(
    queries: Vec<Interval>,
    max_variants: u16,
    max_ptms: u16,
    max_missed_cleavages: u16,
) -> TraversalContext {
    TraversalContext {
        limits: PathLimits {
            variants: max_variants,
            ptms: max_ptms,
            missed_cleavages: max_missed_cleavages,
        },
        queries: QueryIndex::new(merge_intervals(queries)),
    }
}

/// Collects the sequence of every completed path, decoded back to letters. Checks the
/// incrementally kept codes against the sequence rebuilt from the path.
fn collect(
    graph: &ProteinGraph,
    ctx: &TraversalContext,
    path: &mut Vec<PathState>,
    out: &mut Vec<String>,
) {
    let (mut packed, mut rebuilt) = (Vec::new(), Vec::new());
    let mut letters = Vec::new();
    graph
        .traverse_depth_first(ctx, path, &mut Vec::new(), &mut |trace, codes| {
            pack_codes_into(&mut packed, codes.iter().copied());
            graph.build_sequence(trace, &mut rebuilt);
            assert_eq!(packed, rebuilt, "incremental codes differ from the path");
            unpack_into(&mut letters, packed.iter().copied());
            out.push(String::from_utf8(letters.clone()).unwrap());
            Ok(())
        })
        .unwrap();
}

fn arena_peptides(graph: &ProteinGraph, ctx: &TraversalContext) -> Vec<String> {
    let mut out = Vec::new();
    let mut root = vec![PathState {
        node: 0,
        variants: 0,
        ptms: 0,
        missed_cleavages: 0,
        mass: 0,
    }];
    collect(graph, ctx, &mut root, &mut out);
    out.sort();
    out
}

/// Same, but split into jobs as the reader does (cut below the root from `deep` root edges).
fn arena_peptides_via_jobs(
    graph: ProteinGraph,
    ctx: &TraversalContext,
    per_job: usize,
    deep: usize,
) -> Vec<String> {
    let mut out = Vec::new();
    let (mut path, mut codes, mut letters) = (Vec::new(), Vec::new(), Vec::new());
    let mut packed = Vec::new();
    for job in TraversalJob::split(graph, per_job, deep) {
        job.graph
            .traverse_root_edges(
                ctx,
                job.root_edges,
                job.inner,
                &mut path,
                &mut codes,
                &mut |_, codes| {
                    pack_codes_into(&mut packed, codes.iter().copied());
                    unpack_into(&mut letters, packed.iter().copied());
                    out.push(String::from_utf8(letters.clone()).unwrap());
                    Ok(())
                },
            )
            .unwrap();
    }
    out.sort();
    out
}

#[test]
fn traversal_matches_reference_on_random_graphs() {
    let mut rng = StdRng::seed_from_u64(42);
    let mut total = 0;

    for round in 0..200 {
        let n_nodes = rng.random_range(2..40);
        // nodes with many pdb intervals take the sweep path of the overlap check
        let n_pdbs = if round % 4 == 0 {
            rng.random_range(17..40)
        } else {
            rng.random_range(1..5)
        };
        let tg = random_graph(&mut rng, n_nodes, n_pdbs);
        // many narrow queries, as in real runs, or a few wide ones
        let (n_queries, max_width) = if round % 3 == 0 {
            (rng.random_range(50..300), 10)
        } else {
            (rng.random_range(1..4), 150)
        };
        let queries: Vec<Interval> = (0..n_queries)
            .map(|_| {
                let lower = rng.random_range(0..700);
                Interval {
                    lower,
                    upper: lower + rng.random_range(0..max_width),
                }
            })
            .collect();
        // small limits as in real runs, sometimes the largest the edge format allows
        let mut limit = |small| {
            if rng.random_bool(0.1) {
                MAX_VARIANTS.min(MAX_PTMS)
            } else {
                rng.random_range(0..=small)
            }
        };
        let (max_variants, max_ptms) = (limit(4), limit(3));
        let max_missed_cleavages = rng.random_range(0..4);
        let ctx = ctx_ptms(queries, max_variants, max_ptms, max_missed_cleavages);

        let expected = reference_peptides(
            &tg,
            ctx.queries.intervals(),
            max_variants,
            max_ptms,
            max_missed_cleavages,
        );
        let graph = to_graph(&tg);
        assert_eq!(arena_peptides(&graph, &ctx), expected, "round {round}");
        let per_job = rng.random_range(1..20);
        let deep = [0, 3, usize::MAX][round % 3];
        assert_eq!(
            arena_peptides_via_jobs(graph, &ctx, per_job, deep),
            expected,
            "round {round} (jobs of {per_job}, deep from {deep})"
        );
        total += expected.len();
    }

    // make sure the random setup actually produces matches, not only pruned graphs
    assert!(total > 200, "only {total} peptides over all rounds");
}

/// The core claim, checked against an oracle that knows nothing of pdbs: on graphs whose
/// pdbs cover their remaining weights (as protgraph writes them), a path is found exactly
/// when it is within the limits and its total weight lies in a query. Loosening the pdbs
/// of the inner nodes must not change that: they only prune.
#[test]
fn traversal_finds_exactly_the_paths_whose_mass_is_in_a_query() {
    let mut rng = StdRng::seed_from_u64(7);
    let (mut total, mut on_bound) = (0, 0);

    for round in 0..200 {
        let (n_nodes, n_pdbs) = (rng.random_range(2..30), rng.random_range(1..5));
        let tg = make_consistent(random_graph(&mut rng, n_nodes, n_pdbs));
        let (n_queries, max_width) = if round % 2 == 0 {
            (rng.random_range(20..200), 3)
        } else {
            (rng.random_range(1..4), 80)
        };
        let queries: Vec<Interval> = (0..n_queries)
            .map(|_| {
                let lower = rng.random_range(0..300);
                Interval {
                    lower,
                    upper: lower + rng.random_range(0..max_width),
                }
            })
            .collect();
        let limits = (
            rng.random_range(0..4),
            rng.random_range(0..3),
            rng.random_range(0..4),
        );
        let ctx = ctx_ptms(queries, limits.0, limits.1, limits.2);
        let queries = ctx.queries.intervals();

        let oracle = peptides_by_mass(&tg, queries, limits.0, limits.1, limits.2);
        assert_eq!(
            arena_peptides(&to_graph(&tg), &ctx),
            oracle,
            "round {round}, exact pdbs"
        );
        assert_eq!(
            arena_peptides(&to_graph(&with_loose_pdbs(tg.clone())), &ctx),
            oracle,
            "round {round}, loose pdbs"
        );
        total += oracle.len();
        // paths whose weight is a query bound: guards the inclusive bounds
        on_bound += peptides_by_mass(
            &tg,
            &queries
                .iter()
                .flat_map(|q| [q.lower, q.upper])
                .map(|w| Interval { lower: w, upper: w })
                .collect::<Vec<_>>(),
            limits.0,
            limits.1,
            limits.2,
        )
        .len();
    }
    assert!(total > 150, "only {total} peptides over all rounds");
    println!("{total} peptides, {on_bound} on a bound");
    assert!(on_bound > 20, "only {on_bound} peptides on a query bound");
}

#[test]
fn limits_prune_paths() {
    // start -> A -> end, start -> C -> end, the C route carries a variant and a cleavage.
    // pdbs hold the exact remaining weight after each node, which is 0 everywhere.
    let open = vec![(0, 0)];
    let tg = TestGraph {
        accessions: vec!["P1".into()],
        edge_ends: vec![2, 3, 4, 4],
        targets: vec![1, 2, 3, 3],
        seqs: vec!["__start__".into(), "A".into(), "C".into(), "__end__".into()],
        weights: vec![0, 10, 20, 0],
        cleaved: vec![0, 1, 0, 0],
        qualifiers: vec![
            "".into(),
            "VARMOD[1:1,C:57.0]&VARMOD[1:1,C:1.0]".into(),
            "".into(),
            "".into(),
        ],
        vc: vec![0, 1, 0, 0],
        n_pdbs: 1,
        pdbs: vec![open.clone(), open.clone(), open.clone(), open],
    };
    let g = to_graph(&tg);
    let all = vec![Interval {
        lower: 0,
        upper: 100,
    }];

    assert_eq!(arena_peptides(&g, &ctx(all.clone(), 1, 1)), ["A", "C"]);
    assert_eq!(arena_peptides(&g, &ctx(all.clone(), 0, 1)), ["A"]);
    assert_eq!(arena_peptides(&g, &ctx(all.clone(), 1, 0)), ["A"]);
    // the C route carries two modifications
    assert_eq!(
        arena_peptides(&g, &ctx_ptms(all.clone(), 1, 2, 1)),
        ["A", "C"]
    );
    assert_eq!(arena_peptides(&g, &ctx_ptms(all, 1, 1, 1)), ["A"]);
    // only the weight of C (20) is inside the query
    assert_eq!(
        arena_peptides(
            &g,
            &ctx(
                vec![Interval {
                    lower: 15,
                    upper: 25
                }],
                1,
                1
            )
        ),
        ["C"]
    );
}

/// Regression check on real protgraph output. Set `BPCSR_TEST_FILES` to a colon separated
/// list of .bpcsr files and run with `cargo test -- --ignored`.
#[test]
#[ignore]
fn traversal_matches_reference_on_real_files() {
    let files = std::env::var("BPCSR_TEST_FILES").expect("BPCSR_TEST_FILES not set");
    let ctx = ctx(
        vec![Interval {
            lower: 100 * WEIGHT_FACTOR,
            upper: 3000 * WEIGHT_FACTOR,
        }],
        3,
        3,
    );

    for file in files
        .split(':')
        .filter(|f| !f.is_empty())
        .map(PathBuf::from)
    {
        let bytes = std::fs::read(&file).unwrap();
        let test_graphs = parse_bpcsr(&bytes);
        let mut cur = Cursor::new(&bytes[..]);
        let mut table = AccessionTable::default();
        let mut found = 0;
        for tg in &test_graphs {
            let mut n_acc = [0u8; 4];
            std::io::Read::read_exact(&mut cur, &mut n_acc).unwrap();
            let graph = read_single_graph(u32::from_be_bytes(n_acc), &mut cur, &mut table).unwrap();

            let expected = reference_peptides(tg, ctx.queries.intervals(), 3, MAX_PTMS, 3);
            assert_eq!(
                arena_peptides(&graph, &ctx),
                expected,
                "{} / {}",
                file.display(),
                tg.accessions[0]
            );
            found += expected.len();
        }
        println!(
            "{}: {} graphs, {} peptides",
            file.display(),
            test_graphs.len(),
            found
        );
    }
}

#[test]
fn jobs_cover_every_path_start_once() {
    let mut rng = StdRng::seed_from_u64(3);
    for n_nodes in [2, 5, 12, 40] {
        let tg = random_graph(&mut rng, n_nodes, 2);
        let graph = to_graph(&tg);
        let n = graph.root_edge_count();
        let branches: Vec<usize> = graph
            .node(ROOT)
            .edges()
            .map(|e| graph.node(e.target()).edges().len())
            .collect();
        for deep in [0, usize::MAX] {
            // every root edge once, or (when cut deeper) each of its out-edges once
            let expected: Vec<(usize, Option<usize>)> = (0..n)
                .flat_map(|i| match branches[i] {
                    b if deep == 0 && b >= 2 => (0..b).map(|j| (i, Some(j))).collect(),
                    _ => vec![(i, None)],
                })
                .collect();
            for per_job in [1, 2, 3, n.max(1), n + 5] {
                let jobs = TraversalJob::split(to_graph(&tg), per_job, deep);
                assert!(jobs.iter().all(|job| {
                    let r = &job.root_edges;
                    !r.is_empty()
                        && r.len() <= per_job
                        && job
                            .inner
                            .as_ref()
                            .is_none_or(|j| r.len() == 1 && !j.is_empty())
                }));
                let mut covered: Vec<(usize, Option<usize>)> = jobs
                    .iter()
                    .flat_map(|job| match &job.inner {
                        None => job
                            .root_edges
                            .clone()
                            .map(|i| (i, None))
                            .collect::<Vec<_>>(),
                        Some(inner) => inner
                            .clone()
                            .map(|j| (job.root_edges.start, Some(j)))
                            .collect(),
                    })
                    .collect();
                covered.sort();
                assert_eq!(covered, expected, "per_job {per_job}, deep from {deep}");
            }
        }
    }
}

#[test]
fn residue_less_nodes_are_passed_like_any_node() {
    // protgraph's terminal modifications (NPEPTERM/CPEPTERM) add nodes without residues:
    // start -> "" (N-term mod, +42) -> PE -> "" (C-term mod, +7) -> end, and the plain
    // start -> PE -> end. Weights stand in for masses; each node's pdbs hold the exact
    // weights still to come after it, as in real graphs.
    let exact = |rest: &[i64]| -> Vec<(i64, i64)> {
        let mut slots: Vec<_> = rest.iter().map(|&w| (w, w)).collect();
        slots.resize(4, PDB_SENTINEL);
        slots
    };
    let tg = TestGraph {
        accessions: vec!["P1".into()],
        edge_ends: vec![2, 3, 5, 6, 6],
        targets: vec![1, 2, 2, 3, 4, 4],
        seqs: vec![
            "__start__".into(),
            "".into(),
            "PE".into(),
            "".into(),
            "__end__".into(),
        ],
        weights: vec![0, 42, 100, 7, 0],
        cleaved: vec![0; 6],
        qualifiers: vec![
            "VARMOD[1:1,NPEPTERM:42.0]".into(),
            "".into(),
            "".into(),
            "".into(),
            "VARMOD[2:2,CPEPTERM:7.0]".into(),
            "".into(),
        ],
        vc: vec![0; 6],
        n_pdbs: 4,
        pdbs: vec![
            exact(&[100, 107, 142, 149]),
            exact(&[100, 107]),
            exact(&[0, 7]),
            exact(&[0]),
            exact(&[0]),
        ],
    };
    let g = to_graph(&tg);
    // every mass separately: 100, 107, 142, 149
    for (mass, n) in [(100, 1), (107, 1), (142, 1), (149, 1), (101, 0)] {
        let q = vec![Interval {
            lower: mass,
            upper: mass,
        }];
        let ctx = ctx_ptms(q, 0, 2, 0);
        let expected = reference_peptides(&tg, ctx.queries.intervals(), 0, 2, 0);
        assert_eq!(expected.len(), n, "mass {mass}");
        assert_eq!(arena_peptides(&g, &ctx), expected, "mass {mass}");
        assert!(expected.iter().all(|p| p == "PE"));
    }
    // the modifications count against max_ptms
    let all = vec![Interval {
        lower: 0,
        upper: 1000,
    }];
    assert_eq!(arena_peptides(&g, &ctx_ptms(all.clone(), 0, 0, 0)), ["PE"]);
    assert_eq!(
        arena_peptides(&g, &ctx_ptms(all, 0, 1, 0)),
        ["PE", "PE", "PE"]
    );
}

/// Rebuilding a path's sequence from its nodes: the reference for the codes the traversal
/// keeps incrementally.
impl ProteinGraph {
    /// Packed sequence of the path, excluding root and terminal. The reference for the
    /// codes the traversal keeps incrementally.
    pub fn build_sequence(&self, trace: &[PathState], sequence_buffer: &mut Vec<u8>) {
        if trace.len() < 2 {
            sequence_buffer.clear();
            return;
        }
        pack_codes_into(
            sequence_buffer,
            trace[1..trace.len() - 1]
                .iter()
                .flat_map(|state| self.node(state.node).seq()),
        );
    }
}

/// Each limit prunes exactly when exceeded: a path at the limit passes, one more fails.
#[test]
fn process_edge_prunes_exactly_above_each_limit() {
    // root -> A -> terminal; the edge onto A applies 2 variants, 1 modification, 1 cleavage
    let onto_a = [RawEdge {
        target: 1,
        variants: 2,
        ptms: 1,
        cleaved: true,
    }];
    let to_end = [RawEdge {
        target: 2,
        variants: 0,
        ptms: 0,
        cleaved: false,
    }];
    let everything = [Interval {
        lower: 0,
        upper: 1000,
    }];
    let seq = [1u8];
    let nodes = [
        RawNode {
            mono_weight: 0,
            pdbs: &everything,
            edges: &onto_a,
            seq: &[],
        },
        RawNode {
            mono_weight: 71,
            pdbs: &everything,
            edges: &to_end,
            seq: &seq,
        },
        RawNode {
            mono_weight: 0,
            pdbs: &everything,
            edges: &[],
            seq: &[],
        },
    ];
    let graph = ProteinGraph::build(0, &nodes).unwrap();
    let edge = graph.node(ROOT).edges().next().unwrap();
    // a path that already has 1 of each
    let current = PathState {
        node: ROOT,
        variants: 1,
        ptms: 1,
        missed_cleavages: 1,
        mass: 29,
    };
    let at = PathLimits {
        variants: 3,
        ptms: 2,
        missed_cleavages: 2,
    };
    let step = |limits: PathLimits| {
        let ctx = TraversalContext {
            limits,
            queries: QueryIndex::new(merge_intervals(everything.to_vec())),
        };
        graph.process_edge(edge, &ctx, &current)
    };

    let next = step(at).expect("every count exactly at its limit");
    assert_eq!(next.node, edge.target());
    assert_eq!(
        (next.variants, next.ptms, next.missed_cleavages, next.mass),
        (3, 2, 2, 100)
    );
    for over in [
        PathLimits { variants: 2, ..at },
        PathLimits { ptms: 1, ..at },
        PathLimits {
            missed_cleavages: 1,
            ..at
        },
    ] {
        assert!(step(over).is_none(), "{over:?}");
    }
}
