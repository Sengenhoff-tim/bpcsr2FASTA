//! Test fixtures independent of the production code: a plain in-memory model of a
//! .bpcsr graph, a writer and parser for the file format, a random graph generator, a
//! naive reference traversal and an oracle independent of the pdbs.
//!
//! Shared by the unit tests (included via `#[path]` from `src/test_common.rs`) and the
//! integration tests; the including module provides `Interval`.
#![allow(dead_code)]

use rand::{prelude::*, rngs::StdRng};

use super::Interval;

/// An unused pdb slot as protgraph writes it: NaN as 8 bytes of `0xff`, which reads as -1
/// in both bounds.
pub const PDB_SENTINEL: (i64, i64) = (-1, -1);

/// Qualifier strings as protgraph writes them (`&` between features, `OR[alt|alt]` with `,`
/// inside an alternative) and their variable modification count: `VARMOD` features, an
/// `OR` counting its smallest alternative.
pub const QUALIFIERS: &[(&str, u16)] = &[
    ("", 0),
    ("VARIANT[7:7,R -> W, VAR_3]", 0),
    ("VARMOD[3:3,M:15.994915]", 1),
    ("VARIANT[2:2,A -> C, VAR_1]&VARMOD[1:1,NPEPTERM:42.0]", 1),
    ("VARMOD[4:4,S:79.966331]&VARMOD[5:5,T:79.966331]", 2),
    (
        "OR[VARMOD[1:1,S:79.9],VARMOD[2:2,S:79.9]|VARMOD[3:3,T:79.9]]",
        1,
    ),
    ("OR[VARMOD[1:1,S:79.9]|VARIANT[2:2,Missing, VAR_2]]", 0),
    (
        "OR[VARMOD[1:1,S:79.9],VARMOD[2:2,T:79.9]|VARMOD[3:3,S:79.9],VARIANT[4:4,A -> C | D, VAR_4]]&VARMOD[6:6,M:15.994915]",
        2,
    ),
];

/// Variable modifications of a qualifier string: from [`QUALIFIERS`], else (real files)
/// the `VARMOD` features of a string without `OR`.
pub fn ptm_count(q: &str) -> u16 {
    if let Some(&(_, n)) = QUALIFIERS.iter().find(|(s, _)| *s == q) {
        return n;
    }
    let n = q.matches("VARMOD[").count() as u16;
    assert!(n == 0 || !q.contains("OR["), "no reference count for {q:?}");
    n
}

/// Mirrors the .bpcsr sections one to one.
#[derive(Clone, Debug, Default)]
pub struct TestGraph {
    pub accessions: Vec<String>,
    /// cumulative edge end offset per node (NO)
    pub edge_ends: Vec<u32>,
    /// target node per edge (ED)
    pub targets: Vec<u32>,
    pub seqs: Vec<String>,
    pub weights: Vec<i64>,
    pub cleaved: Vec<u8>,
    pub qualifiers: Vec<String>,
    pub vc: Vec<u8>,
    pub n_pdbs: usize,
    /// exactly `n_pdbs` slots per node, unused slots are `PDB_SENTINEL`
    pub pdbs: Vec<Vec<(i64, i64)>>,
}

impl TestGraph {
    pub fn n_nodes(&self) -> usize {
        self.seqs.len()
    }

    pub fn edges_of(&self, node: usize) -> std::ops::Range<usize> {
        let start = if node == 0 {
            0
        } else {
            self.edge_ends[node - 1] as usize
        };
        start..self.edge_ends[node] as usize
    }
}

/// Serializes graphs into the .bpcsr format, including the leading accession count.
pub fn write_bpcsr(graphs: &[TestGraph]) -> Vec<u8> {
    let mut out = Vec::new();
    let cstr = |out: &mut Vec<u8>, s: &str| {
        out.extend_from_slice(s.as_bytes());
        out.push(0);
    };
    for g in graphs {
        let n = g.n_nodes();
        out.extend((g.accessions.len() as u32).to_be_bytes());
        out.extend((n as u32).to_be_bytes());
        out.extend((g.targets.len() as u32).to_be_bytes());
        out.extend((g.n_pdbs as u32).to_be_bytes());
        for a in &g.accessions {
            cstr(&mut out, a);
        }
        g.edge_ends.iter().for_each(|v| out.extend(v.to_be_bytes()));
        g.targets.iter().for_each(|v| out.extend(v.to_be_bytes()));
        g.seqs.iter().for_each(|s| cstr(&mut out, s));
        (0..n).for_each(|i| out.extend((i as u16).to_be_bytes())); // position
        (0..n).for_each(|_| out.push(0)); // iso index
        (0..n).for_each(|i| out.extend((i as u16 + 7).to_be_bytes())); // iso position
        g.weights.iter().for_each(|v| out.extend(v.to_be_bytes()));
        out.extend(&g.cleaved);
        g.qualifiers.iter().for_each(|s| cstr(&mut out, s));
        out.extend(&g.vc);
        for node in &g.pdbs {
            assert_eq!(node.len(), g.n_pdbs);
            for &(lo, hi) in node {
                out.extend(lo.to_be_bytes());
                out.extend(hi.to_be_bytes());
            }
        }
    }
    out
}

struct ByteCursor<'a> {
    data: &'a [u8],
    p: usize,
}

impl ByteCursor<'_> {
    fn take(&mut self, n: usize) -> &[u8] {
        let s = &self.data[self.p..self.p + n];
        self.p += n;
        s
    }
    fn u32(&mut self) -> u32 {
        u32::from_be_bytes(self.take(4).try_into().unwrap())
    }
    fn i64(&mut self) -> i64 {
        i64::from_be_bytes(self.take(8).try_into().unwrap())
    }
    fn cstr(&mut self) -> String {
        let len = self.data[self.p..].iter().position(|&b| b == 0).unwrap();
        let s = String::from_utf8(self.take(len).to_vec()).unwrap();
        self.p += 1;
        s
    }
}

/// Parses a whole .bpcsr file.
pub fn parse_bpcsr(data: &[u8]) -> Vec<TestGraph> {
    let mut c = ByteCursor { data, p: 0 };
    let mut graphs = Vec::new();
    while c.p < data.len() {
        let n_acc = c.u32() as usize;
        let n = c.u32() as usize;
        let e = c.u32() as usize;
        let n_pdbs = c.u32() as usize;
        let mut g = TestGraph {
            accessions: (0..n_acc).map(|_| c.cstr()).collect(),
            n_pdbs,
            ..Default::default()
        };
        g.edge_ends = (0..n).map(|_| c.u32()).collect();
        g.targets = (0..e).map(|_| c.u32()).collect();
        g.seqs = (0..n).map(|_| c.cstr()).collect();
        c.take(n * 5);
        g.weights = (0..n).map(|_| c.i64()).collect();
        g.cleaved = c.take(e).to_vec();
        g.qualifiers = (0..e).map(|_| c.cstr()).collect();
        g.vc = c.take(e).to_vec();
        g.pdbs = (0..n)
            .map(|_| (0..n_pdbs).map(|_| (c.i64(), c.i64())).collect())
            .collect();
        graphs.push(g);
    }
    graphs
}

/// Random DAG in topological order: node 0 is the start, the last node the end.
/// Every node i links to i+1, plus random forward edges.
pub fn random_graph(rng: &mut StdRng, n_nodes: usize, n_pdbs: usize) -> TestGraph {
    const AA: &[u8] = b"ACDEFGHIKLMNPQRSTVWY";
    let mut g = TestGraph {
        accessions: vec![format!("ACC{}", rng.random_range(0..1000)), "SECOND".into()],
        n_pdbs,
        ..Default::default()
    };

    for i in 0..n_nodes {
        let seq = match i {
            0 => "__start__".to_string(),
            _ if i == n_nodes - 1 => "__end__".to_string(),
            _ => (0..rng.random_range(1..=10))
                .map(|_| AA[rng.random_range(0..AA.len())] as char)
                .collect(),
        };
        g.seqs.push(seq);
        g.weights.push(rng.random_range(0..100));

        if i + 1 < n_nodes {
            let mut targets = vec![i as u32 + 1];
            for j in i + 2..n_nodes.min(i + 5) {
                if rng.random_bool(0.4) {
                    targets.push(j as u32);
                }
            }
            for t in targets {
                g.targets.push(t);
                g.cleaved.push(rng.random_bool(0.3) as u8);
                g.vc.push(match rng.random_range(0..40) {
                    0..=7 => rng.random_range(1..=3),
                    8 => rng.random_range(4..=40),
                    9 => rng.random_range(253..=255), // around the stored cap
                    _ => 0,
                });
                // mostly no qualifier, as in real graphs
                let q = if rng.random_bool(0.6) {
                    QUALIFIERS[0].0
                } else {
                    QUALIFIERS[rng.random_range(1..QUALIFIERS.len())].0
                };
                g.qualifiers.push(q.into());
            }
        }
        g.edge_ends.push(g.targets.len() as u32);

        let mut slots: Vec<(i64, i64)> = (0..n_pdbs)
            .map(|_| match rng.random_range(0..4) {
                0 => PDB_SENTINEL,
                1 => (rng.random_range(0..600), i64::MAX),
                _ => {
                    let lo = rng.random_range(0..600);
                    (lo, lo + rng.random_range(0..200))
                }
            })
            .collect();
        slots.shuffle(rng);
        g.pdbs.push(slots);
    }
    g
}

/// Naive traversal straight from the file model: enumerates every root→end path within
/// the limits where, after each step, some node interval overlaps some query interval
/// shifted by the mass so far. Returns the sequences (without start/end node).
pub fn reference_peptides(
    g: &TestGraph,
    queries: &[Interval],
    max_variants: u16,
    max_ptms: u16,
    max_missed_cleavages: u16,
) -> Vec<String> {
    fn passes(g: &TestGraph, node: usize, mass: i64, queries: &[Interval]) -> bool {
        g.pdbs[node].iter().any(|&(lo, hi)| {
            (lo, hi) != PDB_SENTINEL
                && queries
                    .iter()
                    .any(|q| lo <= q.upper - mass && hi >= q.lower - mass)
        })
    }

    #[allow(clippy::too_many_arguments)]
    fn dfs(
        g: &TestGraph,
        queries: &[Interval],
        limits: (u16, u16, u16),
        node: usize,
        variants: u16,
        ptms: u16,
        missed_cleavages: u16,
        mass: i64,
        path: &mut Vec<usize>,
        out: &mut Vec<String>,
    ) {
        if node == g.n_nodes() - 1 {
            out.push(
                path[1..path.len() - 1]
                    .iter()
                    .map(|&n| g.seqs[n].as_str())
                    .collect(),
            );
            return;
        }
        for e in g.edges_of(node) {
            let t = g.targets[e] as usize;
            let variants = variants + g.vc[e] as u16;
            let ptms = ptms + ptm_count(&g.qualifiers[e]);
            let missed_cleavages = missed_cleavages + (g.cleaved[e] != 0) as u16;
            let mass = mass + g.weights[t];
            if variants > limits.0
                || ptms > limits.1
                || missed_cleavages > limits.2
                || !passes(g, t, mass, queries)
            {
                continue;
            }
            path.push(t);
            dfs(
                g,
                queries,
                limits,
                t,
                variants,
                ptms,
                missed_cleavages,
                mass,
                path,
                out,
            );
            path.pop();
        }
    }

    let mut out = Vec::new();
    dfs(
        g,
        queries,
        (max_variants, max_ptms, max_missed_cleavages),
        0,
        0,
        0,
        0,
        0,
        &mut vec![0],
        &mut out,
    );
    out.sort();
    out
}

/// Makes `g` behave like real ProtGraph output, where a sequence match lies in exactly one
/// query interval: node weights follow from the residues, so a sequence has one weight,
/// and every node's pdbs cover the exact weights of all paths from it to the end (a few
/// covering intervals, so a superset as protgraph may store). Then a path is emitted iff
/// its total weight lies in a query interval, however the intervals are grouped.
pub fn make_consistent(mut g: TestGraph) -> TestGraph {
    let n = g.n_nodes();
    g.weights = (0..n)
        .map(|i| match i {
            0 => 0,
            _ if i == n - 1 => 0,
            _ => g.seqs[i].bytes().map(|c| (c % 7) as i64 + 1).sum(),
        })
        .collect();
    with_exact_pdbs(g)
}

/// Sets the pdbs of every node to cover the weights of all paths from it to the end, as
/// [`make_consistent`] describes, keeping the weights.
pub fn with_exact_pdbs(mut g: TestGraph) -> TestGraph {
    const SLOTS: usize = 4;
    let n = g.n_nodes();
    // remaining weight after each node, over all paths to the end
    let mut rest: Vec<std::collections::BTreeSet<i64>> = vec![Default::default(); n];
    rest[n - 1].insert(0);
    for i in (0..n - 1).rev() {
        for e in g.edges_of(i) {
            let t = g.targets[e] as usize;
            let sums: Vec<i64> = rest[t].iter().map(|s| s + g.weights[t]).collect();
            rest[i].extend(sums);
        }
    }

    g.n_pdbs = SLOTS;
    g.pdbs = rest
        .iter()
        .map(|sums| {
            let sums: Vec<i64> = sums.iter().copied().collect();
            let mut slots: Vec<(i64, i64)> = sums
                .chunks(sums.len().div_ceil(SLOTS).max(1))
                .map(|c| (c[0], c[c.len() - 1]))
                .collect();
            slots.resize(SLOTS, PDB_SENTINEL);
            slots
        })
        .collect();
    g
}

/// The pdbs of every node but the end made as loose as possible (`0..`, any remaining
/// weight), the end's kept. The pdbs only prune: a run must find the same peptides.
pub fn with_loose_pdbs(mut g: TestGraph) -> TestGraph {
    let end = g.n_nodes() - 1;
    for (i, slots) in g.pdbs.iter_mut().enumerate() {
        if i != end {
            slots.fill(PDB_SENTINEL);
            slots[0] = (0, i64::MAX);
        }
    }
    g
}

/// A graph whose nodes are `start`, the `(residues, weight)` nodes in a chain, `end`, with
/// unqualified, uncleaved edges and exact pdbs. `extra_edges` adds `(from, to)` edges
/// (node indices, `0` = start), also unqualified.
pub fn chain_graph(
    accession: &str,
    nodes: &[(&str, i64)],
    extra_edges: &[(u32, u32)],
) -> TestGraph {
    let n = nodes.len() + 2;
    let mut g = TestGraph {
        accessions: vec![accession.into()],
        n_pdbs: 4,
        ..Default::default()
    };
    g.seqs.push("__start__".into());
    g.weights.push(0);
    for (seq, weight) in nodes {
        g.seqs.push(seq.to_string());
        g.weights.push(*weight);
    }
    g.seqs.push("__end__".into());
    g.weights.push(0);
    for i in 0..n as u32 - 1 {
        let mut targets = vec![i + 1];
        targets.extend(extra_edges.iter().filter(|e| e.0 == i).map(|e| e.1));
        for t in targets {
            assert!(t > i && (t as usize) < n, "edge {i} -> {t}");
            g.targets.push(t);
            g.cleaved.push(0);
            g.vc.push(0);
            g.qualifiers.push(String::new());
        }
        g.edge_ends.push(g.targets.len() as u32);
    }
    g.edge_ends.push(g.targets.len() as u32);
    g.pdbs = vec![vec![PDB_SENTINEL; 4]; n];
    with_exact_pdbs(g)
}

/// Oracle independent of the pdbs and of the run's pruning rule: every root→end path
/// within the limits whose total weight lies in a query (bounds inclusive). Returns the
/// sequences (without start/end node), sorted. Weights must not be negative (paths are
/// cut once their weight exceeds every query).
pub fn peptides_by_mass(
    g: &TestGraph,
    queries: &[Interval],
    max_variants: u16,
    max_ptms: u16,
    max_missed_cleavages: u16,
) -> Vec<String> {
    assert!(g.weights.iter().all(|&w| w >= 0), "negative weight");
    let max_upper = queries.iter().map(|q| q.upper).max().unwrap_or(i64::MIN);
    let end = g.n_nodes() - 1;
    let mut out = Vec::new();
    // (node, variants, ptms, missed cleavages, weight, path)
    let mut stack = vec![(0usize, 0u16, 0u16, 0u16, 0i64, vec![0usize])];
    while let Some((node, v, p, c, w, path)) = stack.pop() {
        if node == end {
            if queries.iter().any(|q| q.lower <= w && w <= q.upper) {
                out.push(
                    path[1..path.len() - 1]
                        .iter()
                        .map(|&n| g.seqs[n].as_str())
                        .collect(),
                );
            }
            continue;
        }
        for e in g.edges_of(node) {
            let t = g.targets[e] as usize;
            let (v, p, c) = (
                v + g.vc[e] as u16,
                p + ptm_count(&g.qualifiers[e]),
                c + g.cleaved[e] as u16,
            );
            let w = w + g.weights[t];
            if v <= max_variants && p <= max_ptms && c <= max_missed_cleavages && w <= max_upper {
                let mut path = path.clone();
                path.push(t);
                stack.push((t, v, p, c, w, path));
            }
        }
    }
    out.sort();
    out
}
