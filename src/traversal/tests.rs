//! Worker batches, cutting graphs into jobs, the derived sizes and pass reports.

use std::ops::Range;

use super::{PassReport, TraversalJob, TraversalParams, WorkerBatch, WorkerRecord, sizing::Sizing};
use crate::{
    config::defaults::{JOBS_PER_THREAD, MAX_BATCH_BYTES, MIN_BATCH_BYTES, WRITERS_PER_THREAD},
    dedup::{PartitionReport, TableConfig, TableStats},
    graph::{PathLimits, ProteinGraph, RawEdge, RawNode},
};

#[test]
fn mem_buffer_roundtrip() {
    let mut buf = WorkerBatch::with_capacity(1024);
    buf.push(1, 10, b"abc");
    buf.push(2, 20, b"");
    buf.push(3, 30, b"defgh");
    let recs: Vec<_> = buf.iter().collect();
    assert_eq!(
        recs,
        [
            WorkerRecord {
                hash: 1,
                acc: 10,
                seq: b"abc"
            },
            WorkerRecord {
                hash: 2,
                acc: 20,
                seq: b""
            },
            WorkerRecord {
                hash: 3,
                acc: 30,
                seq: b"defgh"
            },
        ]
    );
    assert_eq!(buf.len(), 3);
    assert!(buf.byte_len() >= 8);
    buf.clear();
    assert!(buf.is_empty());
}

// ---- jobs ----

fn to(target: u32) -> RawEdge {
    RawEdge {
        target,
        variants: 0,
        ptms: 0,
        cleaved: false,
    }
}

/// Root → `n` start nodes → terminal. Start `i` has two out-edges if `i` is even, else one.
fn fan_graph(n: u32) -> ProteinGraph {
    let terminal = n + 1;
    let root_edges: Vec<_> = (1..=n).map(to).collect();
    let starts: Vec<Vec<RawEdge>> = (0..n)
        .map(|i| vec![to(terminal); if i % 2 == 0 { 2 } else { 1 }])
        .collect();
    let seq = [1u8];
    let mut nodes = vec![RawNode {
        mono_weight: 0,
        pdbs: &[],
        edges: &root_edges,
        seq: &[],
    }];
    nodes.extend(starts.iter().map(|edges| RawNode {
        mono_weight: 1,
        pdbs: &[],
        edges,
        seq: &seq,
    }));
    nodes.push(RawNode {
        mono_weight: 0,
        pdbs: &[],
        edges: &[],
        seq: &[],
    });
    ProteinGraph::build(0, &nodes).unwrap()
}

fn ranges(jobs: &[TraversalJob]) -> Vec<(Range<usize>, Option<Range<usize>>)> {
    jobs.iter()
        .map(|j| (j.root_edges.clone(), j.inner.clone()))
        .collect()
}

#[test]
fn small_graphs_are_cut_at_the_root_only() {
    let jobs = TraversalJob::split(fan_graph(10), 4, 100);
    assert_eq!(ranges(&jobs), [(0..4, None), (4..8, None), (8..10, None)]);
    // a per-job count of 0 still makes progress
    assert_eq!(TraversalJob::split(fan_graph(3), 0, 100).len(), 3);
}

#[test]
fn a_graph_without_root_edges_gives_no_jobs() {
    let alone = [RawNode {
        mono_weight: 0,
        pdbs: &[],
        edges: &[],
        seq: &[],
    }];
    let graph = ProteinGraph::build(0, &alone).unwrap();
    assert!(TraversalJob::split(graph, 64, 0).is_empty());
}

#[test]
fn big_graphs_are_also_cut_below_branching_starts() {
    // at the threshold: the even starts branch and get a job per out-edge
    let jobs = TraversalJob::split(fan_graph(10), 4, 10);
    assert_eq!(
        ranges(&jobs),
        [
            (0..1, Some(0..1)),
            (0..1, Some(1..2)),
            (1..2, None),
            (2..3, Some(0..1)),
            (2..3, Some(1..2)),
            (3..4, None),
            (4..5, Some(0..1)),
            (4..5, Some(1..2)),
            (5..6, None),
            (6..7, Some(0..1)),
            (6..7, Some(1..2)),
            (7..8, None),
            (8..9, Some(0..1)),
            (8..9, Some(1..2)),
            (9..10, None),
        ]
    );
    // one below the threshold: root edges only
    assert_eq!(TraversalJob::split(fan_graph(10), 4, 11).len(), 3);
}

// ---- sizes ----

fn params(threads: usize, max_file_handles: Option<u32>, batch_budget: usize) -> TraversalParams {
    TraversalParams {
        threads,
        limits: PathLimits {
            variants: 3,
            ptms: 3,
            missed_cleavages: 3,
        },
        bucket_size: 16,
        table_budget: 64 << 20,
        batch_budget,
        max_file_handles,
    }
}

#[test]
fn sizes_follow_the_thread_count() {
    let s = Sizing::new(&params(4, Some(100), 1 << 30));
    assert_eq!(s.threads, 4);
    assert_eq!(s.n_writers, WRITERS_PER_THREAD * 4);
    assert_eq!(s.queue_depth, JOBS_PER_THREAD * 4);
    // a buffer per worker and writer pair, plus one in flight per writer
    assert_eq!(s.pool_size, 4 * s.n_writers + s.n_writers);
    assert_eq!(s.n_shards, 100 / s.n_writers);
    assert_eq!(
        s.table,
        TableConfig::from_budget((64 << 20) / s.n_writers, 16)
    );

    let one = Sizing::new(&params(0, Some(100), 0));
    assert_eq!(one.threads, 1, "at least one worker");
}

#[test]
fn batch_buffers_and_shards_stay_within_their_bounds() {
    assert_eq!(
        Sizing::new(&params(2, Some(8), 0)).batch_bytes,
        MIN_BATCH_BYTES
    );
    assert_eq!(
        Sizing::new(&params(2, Some(8), usize::MAX)).batch_bytes,
        MAX_BATCH_BYTES
    );
    let s = Sizing::new(&params(2, Some(8), 0));
    let between = Sizing::new(&params(2, Some(8), s.pool_size * 100_000));
    assert_eq!(between.batch_bytes, 100_000);
    // fewer handles than writers: still one shard each
    assert_eq!(Sizing::new(&params(8, Some(3), 0)).n_shards, 1);
}

#[test]
fn pass_reports_sum_their_writers() {
    let writer = |spilled, direct, inserted| PartitionReport {
        spilled,
        direct,
        stats: TableStats {
            inserted,
            hits: 1,
            evicted: inserted / 2,
            evicted_heap: 1,
        },
    };
    let mut report = PassReport::default();
    for w in [
        writer(false, 5, 10),
        writer(true, 3, 4),
        writer(false, 0, 0),
    ] {
        report.add(w);
    }
    assert!(report.spilled, "one spilling writer is enough");
    assert_eq!(report.direct, 8);
    assert_eq!(
        report.stats,
        TableStats {
            inserted: 14,
            hits: 3,
            evicted: 7,
            evicted_heap: 3
        }
    );
}
