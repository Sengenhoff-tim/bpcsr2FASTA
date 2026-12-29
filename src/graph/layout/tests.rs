//! Layout of the node block arena: accessors, word boundaries and limits.

use crate::{
    graph::{COUNT_CAP, MAX_PTMS, MAX_VARIANTS, ProteinGraph, RawEdge, RawNode},
    model::{Interval, QueryIndex, encode_residue, pack_codes_into, unpack_into},
};

fn codes(s: &str) -> Vec<u8> {
    s.bytes().map(|c| encode_residue(c).unwrap()).collect()
}

fn edge(target: u32, variants: u8, cleaved: bool) -> RawEdge {
    RawEdge {
        target,
        variants,
        ptms: 0,
        cleaved,
    }
}

#[test]
fn node_accessors_roundtrip() {
    // odd edge count and a sequence spanning two words exercise the packing boundaries
    let seq = codes("ACDEFGHIK");
    let pdbs = [
        Interval {
            lower: -5,
            upper: 3,
        },
        Interval {
            lower: 10,
            upper: i64::MAX,
        },
    ];
    let root_edges = [
        edge(1, 0, false),
        RawEdge {
            ptms: 2,
            ..edge(2, 7, true)
        },
        RawEdge {
            ptms: COUNT_CAP,
            ..edge(3, COUNT_CAP, false)
        },
    ];
    let mid_edges = [edge(3, 1, true)];
    let nodes = [
        RawNode {
            mono_weight: 0,
            pdbs: &[],
            edges: &root_edges,
            seq: &[],
        },
        RawNode {
            mono_weight: -42,
            pdbs: &pdbs,
            edges: &mid_edges,
            seq: &seq,
        },
        RawNode {
            mono_weight: i64::MAX,
            pdbs: &[],
            edges: &[edge(3, 0, false)],
            seq: &[],
        },
        RawNode {
            mono_weight: 1,
            pdbs: &pdbs[..1],
            edges: &[],
            seq: &[],
        },
    ];

    let g = ProteinGraph::build(7, &nodes).unwrap();
    assert_eq!(g.acc_id(), 7);

    let root = g.node(0);
    let edges: Vec<_> = root.edges().collect();
    assert_eq!(edges.len(), 3);
    let flags: Vec<_> = edges
        .iter()
        .map(|e| (e.variants(), e.ptms(), e.cleaved()))
        .collect();
    let cap = COUNT_CAP as u16;
    assert_eq!(flags, [(0, 0, false), (7, 2, true), (cap, cap, false)]);

    // targets are offsets of the referenced blocks, all edges into node 3 agree
    let n1 = g.node(edges[0].target());
    let n2 = g.node(edges[1].target());
    assert_eq!(n1.mono_weight(), -42);
    assert_eq!(n2.mono_weight(), i64::MAX);
    assert_eq!(
        n1.pdbs().collect::<Vec<_>>(),
        pdbs.map(|i| (i.lower, i.upper))
    );
    assert_eq!(n1.seq().collect::<Vec<_>>(), seq);

    let to_end: Vec<u32> = [n1, n2]
        .iter()
        .map(|n| n.edges().next().unwrap().target())
        .chain([edges[2].target()])
        .collect();
    assert!(to_end.iter().all(|&t| t == g.terminal()));
    let end = g.node(g.terminal());
    assert_eq!(end.mono_weight(), 1);
    assert_eq!(end.edges().count(), 0);
    assert_eq!(end.pdbs().count(), 1);
}

#[test]
fn rejects_invalid_graphs() {
    let empty: [RawNode; 0] = [];
    assert!(ProteinGraph::build(0, &empty).is_err());

    let out_of_range = [edge(5, 0, false)];
    let nodes = [
        RawNode {
            mono_weight: 0,
            pdbs: &[],
            edges: &out_of_range,
            seq: &[],
        },
        RawNode {
            mono_weight: 0,
            pdbs: &[],
            edges: &[],
            seq: &[],
        },
    ];
    assert!(ProteinGraph::build(0, &nodes).is_err());
}

#[test]
fn capped_counts_exceed_every_limit() {
    let edges = [253, 254, 255].map(|f| RawEdge {
        ptms: f,
        ..edge(1, f, true)
    });
    let nodes = [
        RawNode {
            mono_weight: 0,
            pdbs: &[],
            edges: &edges,
            seq: &[],
        },
        RawNode {
            mono_weight: 0,
            pdbs: &[],
            edges: &[],
            seq: &[],
        },
    ];
    let g = ProteinGraph::build(0, &nodes).unwrap();
    let stored: Vec<_> = g
        .node(0)
        .edges()
        .map(|e| (e.variants(), e.ptms(), e.cleaved()))
        .collect();
    assert_eq!(
        stored,
        [(253, 253, true), (254, 254, true), (255, 255, true)]
    );
    let cap = COUNT_CAP as u16;
    assert!(
        MAX_VARIANTS < cap,
        "a capped edge must exceed every allowed max_variants"
    );
    assert!(
        MAX_PTMS < cap,
        "a capped edge must exceed every allowed max_ptms"
    );
}

#[test]
fn root_with_more_than_u16_edges() {
    // protgraph roots link to every peptide start; large variant-rich proteins exceed 65535
    let n = 70_000u32;
    let root_edges: Vec<_> = (1..=n)
        .map(|t| edge(t, (t % 3) as u8, t.is_multiple_of(2)))
        .collect();
    let seq = codes("PEPTIDE");
    let mut nodes = vec![RawNode {
        mono_weight: 0,
        pdbs: &[],
        edges: &root_edges,
        seq: &[],
    }];
    let to_end = [edge(n + 1, 0, false)];
    for _ in 1..=n {
        nodes.push(RawNode {
            mono_weight: 1,
            pdbs: &[],
            edges: &to_end,
            seq: &seq,
        });
    }
    nodes.push(RawNode {
        mono_weight: 0,
        pdbs: &[],
        edges: &[],
        seq: &[],
    });

    let g = ProteinGraph::build(0, &nodes).unwrap();
    let root = g.node(0);
    assert_eq!(root.edges().count(), n as usize);
    for (i, e) in root.edges().enumerate() {
        let t = i as u32 + 1;
        assert_eq!(
            (e.variants(), e.cleaved()),
            ((t % 3) as u16, t.is_multiple_of(2))
        );
        let target = g.node(e.target());
        assert_eq!(target.seq().collect::<Vec<_>>(), seq);
        assert_eq!(target.edges().next().unwrap().target(), g.terminal());
    }
}

#[test]
fn node_with_more_than_u16_pdbs() {
    let pdbs: Vec<_> = (0..70_000i64)
        .map(|i| Interval {
            lower: 10 * i,
            upper: 10 * i + 5,
        })
        .collect();
    let seq = codes("ACDEFGHIKLMNPQRSTVWY");
    let nodes = [
        RawNode {
            mono_weight: 0,
            pdbs: &[],
            edges: &[edge(1, 0, false)],
            seq: &[],
        },
        RawNode {
            mono_weight: 3,
            pdbs: &pdbs,
            edges: &[edge(2, 1, true)],
            seq: &seq,
        },
        RawNode {
            mono_weight: 0,
            pdbs: &[],
            edges: &[],
            seq: &[],
        },
    ];
    let g = ProteinGraph::build(0, &nodes).unwrap();
    let node = g.node(g.node(0).edges().next().unwrap().target());
    assert_eq!(node.mono_weight(), 3);
    assert_eq!(node.pdbs().count(), 70_000);
    assert_eq!(node.pdbs().last(), Some((699_990, 699_995)));
    assert_eq!(node.seq().collect::<Vec<_>>(), seq);
    assert_eq!(node.edges().next().unwrap().target(), g.terminal());
    // the last interval is found by the overlap check
    let q = [Interval {
        lower: 699_993,
        upper: 699_994,
    }];
    assert!(hits(node, &q, 0));
}

#[test]
fn single_node_graph_is_root_and_terminal() {
    let nodes = [RawNode {
        mono_weight: 0,
        pdbs: &[],
        edges: &[],
        seq: &[],
    }];
    let g = ProteinGraph::build(0, &nodes).unwrap();
    assert_eq!(g.terminal(), 0);
}

#[test]
fn pack_codes_roundtrip() {
    let mut packed = Vec::new();
    let mut unpacked = Vec::new();
    for s in ["", "A", "ACDEFGHIK", "ACDEFGHIKLMNPQRSTVWYBZXUOJ"] {
        pack_codes_into(&mut packed, codes(s));
        assert_eq!(packed.len(), (s.len() * 5).div_ceil(8));
        unpack_into(&mut unpacked, packed.iter().copied());
        assert_eq!(unpacked, s.as_bytes());
    }
    assert_eq!(encode_residue(b'_'), None);
    assert_eq!(encode_residue(b'a'), None);
}

/// The node's overlap check against `queries`, with the production index (one bucket for
/// these small masses) and with narrow buckets (many); all must agree.
fn hits(n: crate::graph::Node<'_>, queries: &[Interval], offset: i64) -> bool {
    let result = n.has_overlapping_interval(&QueryIndex::new(queries.into()), offset);
    for bucket in [1, 7, 50] {
        let index = QueryIndex::with_bucket(queries.into(), bucket);
        assert_eq!(
            n.has_overlapping_interval(&index, offset),
            result,
            "bucket {bucket}"
        );
    }
    result
}

/// Builds a root -> node -> terminal graph and checks the node's overlap test.
fn overlap_node(pdbs: &[Interval], check: impl Fn(crate::graph::Node<'_>)) {
    let nodes = [
        RawNode {
            mono_weight: 0,
            pdbs: &[],
            edges: &[edge(1, 0, false)],
            seq: &[],
        },
        RawNode {
            mono_weight: 0,
            pdbs,
            edges: &[edge(2, 0, false)],
            seq: &[],
        },
        RawNode {
            mono_weight: 0,
            pdbs: &[],
            edges: &[],
            seq: &[],
        },
    ];
    let g = ProteinGraph::build(0, &nodes).unwrap();
    check(g.node(g.node(0).edges().next().unwrap().target()));
}

fn iv(lower: i64, upper: i64) -> Interval {
    Interval { lower, upper }
}

#[test]
fn overlap_check_edge_cases() {
    // overlapping pdbs, sorted by lower only: the first one reaches past the second
    let pdbs = [iv(10, 100), iv(20, 30), iv(200, 210)];
    overlap_node(&pdbs, |n| {
        // every query ends before the first pdb (early exit at the first pdb)
        assert!(!hits(n, &[iv(0, 5), iv(6, 9)], 0));
        // queries run out between pdbs (early exit at a later pdb)
        assert!(!hits(n, &[iv(101, 150)], 0));
        // every query starts after the last pdb ends
        assert!(!hits(n, &[iv(300, 400)], 0));
        // query in the gap between pdbs
        assert!(!hits(n, &[iv(0, 5), iv(150, 160), iv(300, 400)], 0));
        // hit only through the long first pdb, past the end of the second one
        assert!(hits(n, &[iv(50, 60)], 0));
        // touching bounds count as overlap
        assert!(hits(n, &[iv(210, 220)], 0));
        assert!(hits(n, &[iv(0, 10)], 0));
        // the offset shifts the queries down: 150..160 - 100 = 50..60 hits
        assert!(hits(n, &[iv(150, 160)], 100));
        // no queries
        assert!(!hits(n, &[], 0));
    });
    overlap_node(&[], |n| {
        assert!(!hits(n, &[iv(0, 100)], 0));
    });
}

#[test]
fn overlap_check_matches_brute_force() {
    use rand::{RngExt, SeedableRng, rngs::StdRng};
    let mut rng = StdRng::seed_from_u64(7);
    for _ in 0..2_000 {
        // pdbs sorted by lower, possibly overlapping and nested
        let mut pdbs: Vec<Interval> = (0..rng.random_range(0..60))
            .map(|_| {
                let lower = rng.random_range(0..1_000);
                iv(lower, lower + rng.random_range(0..80))
            })
            .collect();
        pdbs.sort_by_key(|p| p.lower);
        // queries sorted and disjoint, as produced by `merge_intervals`
        let mut queries = Vec::new();
        let mut pos = rng.random_range(-200..200);
        for _ in 0..rng.random_range(0..40) {
            pos += rng.random_range(1..60);
            let upper = pos + rng.random_range(0..20);
            queries.push(iv(pos, upper));
            pos = upper;
        }
        let offset = rng.random_range(-300..300);
        let expected = pdbs.iter().any(|p| {
            queries
                .iter()
                .any(|q| q.lower - offset <= p.upper && q.upper - offset >= p.lower)
        });
        overlap_node(&pdbs, |n| {
            assert_eq!(
                hits(n, &queries, offset),
                expected,
                "pdbs {pdbs:?} queries {queries:?} offset {offset}"
            );
        });
    }
}

/// The sequence words are the length prefix and the codes packed 8 bytes to a word: the
/// same words as the former encoder, which collected them into a buffer first.
#[test]
fn sequence_words_are_the_packed_prefix_and_codes() {
    fn reference(seq: &[u8]) -> Vec<u64> {
        let bytes: Vec<u8> = (seq.len() as u32)
            .to_le_bytes()
            .iter()
            .chain(seq)
            .copied()
            .collect();
        bytes
            .chunks(8)
            .map(|c| {
                c.iter()
                    .enumerate()
                    .fold(0u64, |w, (j, &b)| w | (b as u64) << (8 * j))
            })
            .collect()
    }
    for n in 0..=40usize {
        let seq: Vec<u8> = (0..n).map(|i| (i * 7 % 23 + 1) as u8).collect();
        let words: Vec<u64> = super::node::encode_seq(&seq).collect();
        assert_eq!(words, reference(&seq), "length {n}");
        assert_eq!(words.len(), (4 + n).div_ceil(8), "length {n}");
    }
}
