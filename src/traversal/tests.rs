//! Worker batches, cutting graphs into jobs, the derived sizes, pass reports and the
//! sequence split between passes.

use super::{
    PassReport, TraversalJob, TraversalParams, WorkerBatch, WorkerRecord,
    batch::MAX_SEQ_BYTES,
    sizing::Sizing,
    worker::{pass_of, writer_of},
};
use crate::{
    config::defaults::{
        JOBS_PER_THREAD, SHARDS_PER_WRITER, SPILL_BUFFER_BYTES, WRITERS_PER_THREAD,
    },
    dedup::{PartitionReport, ShardFile, TableConfig, TableStats},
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
    // 14 header bytes per record, then the sequence
    assert_eq!(buf.byte_len(), 3 * 14 + 3 + 5);
    buf.clear();
    assert!(buf.is_empty());
    assert_eq!(buf.iter().count(), 0);
}

#[test]
fn a_batch_filled_by_its_fit_check_never_grows() {
    let mut buf = WorkerBatch::with_capacity(1000);
    let cap = buf.capacity();
    let seq = [7u8; 10];
    let mut pushed = 0;
    while buf.fits(seq.len()) {
        buf.push(pushed, 1, &seq);
        pushed += 1;
    }
    assert_eq!(buf.capacity(), cap);
    // full to within one record
    assert!(
        cap - buf.byte_len() < 14 + seq.len(),
        "{} of {cap}",
        buf.byte_len()
    );
    assert_eq!(buf.len() as u64, pushed);
    assert!(buf.iter().map(|r| r.hash).eq(0..pushed));
    // cleared, it holds as many again without growing
    buf.clear();
    assert!(buf.fits(seq.len()));
    assert_eq!(buf.capacity(), cap);
}

#[test]
fn record_lengths_up_to_the_two_byte_limit_round_trip() {
    let long = vec![0xABu8; MAX_SEQ_BYTES];
    let mut buf = WorkerBatch::with_capacity(16);
    // no room in a small buffer, and nothing longer than the limit ever fits
    assert!(!buf.fits(long.len()));
    assert!(!WorkerBatch::with_capacity(1 << 20).fits(MAX_SEQ_BYTES + 1));
    assert!(WorkerBatch::with_capacity(1 << 20).fits(MAX_SEQ_BYTES));
    // an empty buffer takes a record too large for it by growing
    buf.push(9, 8, &long);
    buf.push(1, 2, b"x");
    let recs: Vec<_> = buf.iter().collect();
    assert_eq!(recs.len(), 2);
    assert_eq!((recs[0].hash, recs[0].acc, recs[0].seq), (9, 8, &long[..]));
    assert_eq!((recs[1].hash, recs[1].acc, recs[1].seq), (1, 2, &b"x"[..]));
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

/// The units of each job, as (root edge, out-edge).
fn units(jobs: &[TraversalJob]) -> Vec<Vec<(usize, Option<usize>)>> {
    jobs.iter()
        .map(|job| {
            job.units()
                .map(|u| (u.root_edge as usize, u.out_edge()))
                .collect()
        })
        .collect()
}

#[test]
fn small_graphs_are_cut_at_the_root_only_and_strided() {
    // 10 root edges, 4 per job: 3 jobs, job k takes every 3rd from k
    let jobs = TraversalJob::split(fan_graph(10), 4, 100);
    let root = |edges: &[usize]| edges.iter().map(|&i| (i, None)).collect::<Vec<_>>();
    assert_eq!(
        units(&jobs),
        [root(&[0, 3, 6, 9]), root(&[1, 4, 7]), root(&[2, 5, 8])]
    );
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
    // at the threshold: the even starts branch, one unit per out-edge; 15 units
    let jobs = TraversalJob::split(fan_graph(10), 4, 10);
    let all: Vec<(usize, Option<usize>)> = (0..10)
        .flat_map(|i| match i % 2 {
            0 => vec![(i, Some(0)), (i, Some(1))],
            _ => vec![(i, None)],
        })
        .collect();
    assert_eq!(all.len(), 15);
    // 4 jobs, job k takes units k, k + 4, …: the two out-edges of a start (adjacent
    // units) land in different jobs
    let expected: Vec<Vec<_>> = (0..4)
        .map(|k| all.iter().skip(k).step_by(4).copied().collect())
        .collect();
    assert_eq!(units(&jobs), expected);
    for job in units(&jobs) {
        let mut starts: Vec<usize> = job.iter().map(|u| u.0).collect();
        starts.dedup();
        assert_eq!(starts.len(), job.len(), "a start twice in one job: {job:?}");
    }
    // one below the threshold: root edges only
    assert_eq!(TraversalJob::split(fan_graph(10), 4, 11).len(), 3);
}

// ---- sizes ----

fn params(threads: usize, max_file_handles: Option<u32>) -> TraversalParams {
    TraversalParams {
        threads,
        limits: PathLimits {
            variants: 3,
            ptms: 3,
            missed_cleavages: 3,
        },
        bucket_size: 16,
        table_budget: 64 << 20,
        batch_bytes: 16 << 10,
        spill_budget: usize::MAX,
        max_file_handles,
        keep_graphs_up_to: None,
    }
}

#[test]
fn sizes_follow_the_thread_count() {
    let s = Sizing::new(&params(4, Some(100)));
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

    let one = Sizing::new(&params(0, Some(100)));
    assert_eq!(one.threads, 1, "at least one worker");
}

#[test]
fn batch_buffers_and_shards_stay_within_their_bounds() {
    // the batch size is taken as given, whatever the thread count
    for threads in [1, 2, 64] {
        let p = TraversalParams {
            batch_bytes: 100_000,
            ..params(threads, Some(8))
        };
        assert_eq!(Sizing::new(&p).batch_bytes, 100_000);
    }
    // fewer handles than writers: still one shard each
    assert_eq!(Sizing::new(&params(8, Some(3))).n_shards, 1);
    // by default SHARDS_PER_WRITER, fewer if the spill buffers' memory is lower; given
    // handles are used as is
    let mut p = params(2, None);
    p.spill_budget = usize::MAX;
    assert_eq!(Sizing::new(&p).n_shards, SHARDS_PER_WRITER);
    p.spill_budget = 40 * SPILL_BUFFER_BYTES + 1;
    let s = Sizing::new(&p);
    assert_eq!(s.n_shards, 40 / s.n_writers);
    p.spill_budget = 0;
    assert_eq!(
        Sizing::new(&p).n_shards,
        1,
        "one shard each, even without a budget"
    );
    p.max_file_handles = Some(1000);
    assert_eq!(
        Sizing::new(&p).n_shards,
        1000 / s.n_writers,
        "given handles win"
    );
}

#[test]
fn pass_reports_sum_their_writers() {
    let file = |name: &str, records| ShardFile {
        path: name.into(),
        compressed: 1,
        raw: 2,
        records,
    };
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
        writer(Vec::new(), 5, 10),
        writer(vec![file("a", 3), file("b", 1)], 3, 4),
        writer(Vec::new(), 0, 0),
        writer(vec![file("c", 2)], 0, 0),
    ] {
        report.add(w);
    }
    assert_eq!(
        report.spilled,
        [file("a", 3), file("b", 1), file("c", 2)],
        "every writer's files"
    );
    assert_eq!(report.direct, 8);
    assert_eq!(
        report.stats,
        TableStats {
            inserted: 14,
            hits: 4,
            evicted: 7,
            evicted_heap: 4
        }
    );
}

/// Largest relative deviation of `counts` from their mean.
fn max_skew(counts: &[u32]) -> f64 {
    let mean = counts.iter().sum::<u32>() as f64 / counts.len() as f64;
    counts
        .iter()
        .map(|&c| (c as f64 - mean).abs() / mean)
        .fold(0.0, f64::max)
}

/// The passes share the sequences evenly, and within each pass the writers and table
/// buckets stay evenly used: the pass must not be taken from the hash bits the routing
/// uses (low bits for the writer, top bits for the bucket).
#[test]
fn passes_split_the_hashes_independently_of_writers_and_buckets() {
    // hashes as `route` makes them
    let hashes: Vec<u64> = (0..200_000u64)
        .map(|i| xxhash_rust::xxh64::xxh64(&i.to_le_bytes(), crate::config::defaults::SEED))
        .collect();
    // bucket as the dedup table picks it: top bits scaled to the bucket count
    let bucket = |hash: u64, n: usize| ((hash as u128 * n as u128) >> 64) as usize;

    for count in [2, 3, 4, 8] {
        let mut per_pass = vec![0u32; count];
        // writers: a power of two and not; buckets: few, so each holds enough hashes
        let (n_writers, n_buckets) = (if count == 3 { 6 } else { 8 }, 16);
        let mut writers = vec![vec![0u32; n_writers]; count];
        let mut buckets = vec![vec![0u32; n_buckets]; count];
        for &h in &hashes {
            let p = pass_of(h, count);
            per_pass[p] += 1;
            writers[p][writer_of(h, n_writers)] += 1;
            buckets[p][bucket(h, n_buckets)] += 1;
        }
        assert!(max_skew(&per_pass) < 0.03, "{count} passes: {per_pass:?}");
        for p in 0..count {
            assert!(
                max_skew(&writers[p]) < 0.1,
                "{count} passes, pass {p}: writers {:?}",
                writers[p]
            );
            assert!(
                max_skew(&buckets[p]) < 0.15,
                "{count} passes, pass {p}: buckets {:?}",
                buckets[p]
            );
        }
    }
    assert!((0..1000).all(|h| pass_of(h, 1) == 0));
}

/// With room to keep the graphs, only the first pass reads the input: a second pass still
/// runs after the file is gone, and finds the same graphs. Without room (none, or less than
/// the graphs need), it has to read the file again.
#[test]
fn kept_graphs_spare_later_passes_the_input() {
    use crate::{
        input::open_graphs,
        model::Interval,
        output::OutputSink,
        test_common::fixture::{random_graph, write_bpcsr},
        traversal::{PassFilter, Traversal},
    };
    use rand::{SeedableRng, rngs::StdRng};

    let mut rng = StdRng::seed_from_u64(5);
    let graphs: Vec<_> = (0..6).map(|_| random_graph(&mut rng, 20, 3)).collect();
    let intervals = [Interval {
        lower: 0,
        upper: 1000,
    }];
    for (keep_graphs_up_to, kept) in [(Some(usize::MAX), true), (None, false), (Some(1000), false)]
    {
        let dir = tempfile::tempdir().unwrap();
        let input = dir.path().join("database.bpcsr");
        std::fs::write(&input, write_bpcsr(&graphs)).unwrap();
        let sink = OutputSink::spawn(&dir.path().join("out"), None).unwrap();
        let params = TraversalParams {
            keep_graphs_up_to,
            ..params(2, Some(8))
        };
        let mut traversal = Traversal::new(
            &params,
            open_graphs(&input).unwrap(),
            &dir.path().join("tmp"),
            sink.sender(),
        )
        .unwrap();
        let filter = |index| Some(PassFilter { index, count: 2 });

        let first = traversal.run_pass(&intervals, filter(0)).unwrap();
        assert_eq!(first.graphs, 6);
        std::fs::remove_file(&input).unwrap();
        let second = traversal.run_pass(&intervals, filter(1));
        if kept {
            assert_eq!(second.unwrap().graphs, 6);
        } else {
            assert!(second.is_err(), "the second pass reads the input again");
        }
        traversal.finish(true);
        sink.finish().unwrap();
    }
}

/// Set in the child process of `a_writer_that_cannot_spill_exits_with_the_reason`.
const CHILD_DIR: &str = "TRAVERSAL_TEST_CHILD_DIR";

/// A writer that can't spill (no write permission for the spill directory's parent) must
/// end the process with its reason on stderr instead of hanging the pass. The failure exits
/// the process, so the pass runs in a child: this test binary, started again for this test
/// only. (Through `run()` the spill sits in the fresh staging directory, which a test can't
/// make unwritable, hence the traversal directly.)
#[cfg(unix)]
#[test]
fn a_writer_that_cannot_spill_exits_with_the_reason() {
    use std::{fs, os::unix::fs::PermissionsExt, path::Path, process::Command};

    use crate::{
        input::open_graphs,
        model::Interval,
        output::OutputSink,
        test_common::fixture::{random_graph, write_bpcsr},
        traversal::Traversal,
    };
    use rand::{SeedableRng, rngs::StdRng};

    if let Ok(dir) = std::env::var(CHILD_DIR) {
        let dir = Path::new(&dir);
        let sink = OutputSink::spawn(&dir.join("out"), None).unwrap();
        // tables too small for anything: every peptide is evicted to the spill
        let params = TraversalParams {
            table_budget: 0,
            bucket_size: 1,
            ..params(1, Some(8))
        };
        let graphs = open_graphs(&dir.join("database.bpcsr")).unwrap();
        let tmp = dir.join("locked/tmp");
        let mut traversal = Traversal::new(&params, graphs, &tmp, sink.sender()).unwrap();
        let intervals = [Interval {
            lower: 0,
            upper: 1000,
        }];
        let result = traversal
            .run_pass(&intervals, None)
            .map(|r| r.spilled.len());
        panic!("the pass returned instead of exiting: {result:?}");
    }

    let mut rng = StdRng::seed_from_u64(5);
    let graphs: Vec<_> = (0..6).map(|_| random_graph(&mut rng, 20, 3)).collect();
    let dir = tempfile::tempdir().unwrap();
    fs::write(dir.path().join("database.bpcsr"), write_bpcsr(&graphs)).unwrap();
    let locked = dir.path().join("locked");
    fs::create_dir(&locked).unwrap();
    let set_mode = |mode| fs::set_permissions(&locked, fs::Permissions::from_mode(mode)).unwrap();
    set_mode(0o555);
    if fs::create_dir(locked.join("probe")).is_ok() {
        set_mode(0o755);
        eprintln!("skipped: permissions are not enforced (running as root?)");
        return;
    }

    let child = Command::new(std::env::current_exe().unwrap())
        .args([
            "traversal::tests::a_writer_that_cannot_spill_exits_with_the_reason",
            "--exact",
            "--nocapture",
        ])
        .env(CHILD_DIR, dir.path())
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
