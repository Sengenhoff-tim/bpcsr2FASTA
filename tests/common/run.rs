//! Runs on random fixture input, and the reference to compare their output with. Shared by
//! the test crates; each uses a part of it.
#![allow(dead_code)]

use std::{
    collections::HashMap,
    fs,
    io::{Read, Write},
    path::Path,
};

use flate2::read::MultiGzDecoder;
use rand::{RngExt, SeedableRng, rngs::StdRng};

use bpcsr_to_fasta::{
    config::RunParams,
    graph::PathLimits,
    model::{ACC_BYTES, Interval, WEIGHT_FACTOR, decode_accs, merge_intervals},
    output::{ACCESSIONS_FILE, METADATA_FILE, PEPTIDES_FILE, output_path},
    traversal::TraversalParams,
};

use super::fixture::{
    TestGraph, make_consistent, peptides_by_mass, random_graph, reference_peptides, write_bpcsr,
};

/// Limits of all runs: variants at the CLI default, modifications below it (so that they
/// prune the fixture's qualifiers).
pub const LIMITS: PathLimits = PathLimits {
    variants: 3,
    ptms: 1,
    missed_cleavages: 2,
};

/// (sequence, sorted accession names), sorted
pub type Peptides = Vec<(String, Vec<String>)>;

/// Parameters of a library run with [`LIMITS`].
pub fn params(
    outdir: &Path,
    zip: bool,
    threads: usize,
    table_budget: usize,
    bucket_size: usize,
) -> RunParams {
    RunParams {
        outdir: outdir.to_path_buf(),
        zip: zip.then_some(3),
        passes: 1,
        keep_graphs: true,
        exit_after_run: false,
        traversal: TraversalParams {
            threads,
            limits: LIMITS,
            bucket_size,
            table_budget,
            batch_budget: 0,
            spill_budget: usize::MAX,
            max_file_handles: Some(8),
            keep_graphs_up_to: None,
        },
        memory: table_budget as u64 + (64 << 20),
        dedup_budget: 64 << 20,
    }
}

/// The file's bytes, decompressed if `zip`.
pub fn read_file(path: &Path, zip: bool) -> Vec<u8> {
    let raw = fs::read(path).unwrap_or_else(|e| panic!("{}: {e}", path.display()));
    if !zip {
        return raw;
    }
    let mut out = Vec::new();
    MultiGzDecoder::new(&raw[..]).read_to_end(&mut out).unwrap();
    out
}

/// Parses the three output files and checks their internal consistency.
pub fn read_output(outdir: &Path, zip: bool) -> Peptides {
    let fasta =
        String::from_utf8(read_file(&output_path(outdir, PEPTIDES_FILE, zip), zip)).unwrap();
    let meta = read_file(&output_path(outdir, METADATA_FILE, zip), zip);
    let accessions: Vec<String> =
        String::from_utf8(read_file(&output_path(outdir, ACCESSIONS_FILE, zip), zip))
            .unwrap()
            .lines()
            .skip(1)
            .enumerate()
            .map(|(i, line)| {
                let (id, acc) = line.split_once(',').unwrap();
                assert_eq!(id.parse::<usize>().unwrap(), i);
                acc.to_string()
            })
            .collect();

    assert_eq!(meta[0] as usize, ACC_BYTES, "id width byte");
    let ids: Vec<u32> = decode_accs(&meta[1..]).collect();
    assert_eq!((meta.len() - 1) % ACC_BYTES, 0);

    let mut next_start = 0usize;
    let mut out = Vec::new();
    for record in fasta.split('>').skip(1) {
        let mut lines = record.lines();
        let header = lines.next().unwrap();
        let (start, count) = header.strip_prefix("pg|").unwrap().split_once(':').unwrap();
        let (start, count) = (
            start.parse::<usize>().unwrap(),
            count.parse::<usize>().unwrap() + 1,
        );
        assert_eq!(start, next_start, "id ranges must be contiguous");
        next_start += count;
        let seq: String = lines.collect();
        let mut accs: Vec<String> = ids[start..start + count]
            .iter()
            .map(|&id| accessions[id as usize].clone())
            .collect();
        accs.sort();
        out.push((seq, accs));
    }
    assert_eq!(
        next_start,
        ids.len(),
        "metadata holds ids no peptide refers to"
    );
    out.sort();
    out
}

/// The header ids `s` of `>pg|s:c` in the output's `peptides.fasta`, in file order.
pub fn header_ids(outdir: &Path, zip: bool) -> Vec<u64> {
    let fasta =
        String::from_utf8(read_file(&output_path(outdir, PEPTIDES_FILE, zip), zip)).unwrap();
    fasta
        .lines()
        .filter_map(|l| l.strip_prefix(">pg|"))
        .map(|h| h.split_once(':').unwrap().0.parse().unwrap())
        .collect()
}

/// Reference: per interval, every matching path maps its sequence to its graph's
/// accession; sequences are unique within an interval, mappings are unique.
pub fn expected(graphs: &[TestGraph], intervals: &[Interval]) -> Peptides {
    expected_with(graphs, intervals, LIMITS)
}

/// [`expected`] with other limits.
pub fn expected_with(graphs: &[TestGraph], intervals: &[Interval], limits: PathLimits) -> Peptides {
    group(graphs, |g| {
        reference_peptides(
            g,
            intervals,
            limits.variants,
            limits.ptms,
            limits.missed_cleavages,
        )
    })
}

/// Like [`expected`] from the oracle that ignores the pdbs ([`peptides_by_mass`]): exact
/// for graphs whose pdbs cover their remaining weights.
pub fn expected_by_mass(
    graphs: &[TestGraph],
    intervals: &[Interval],
    limits: PathLimits,
) -> Peptides {
    group(graphs, |g| {
        peptides_by_mass(
            g,
            intervals,
            limits.variants,
            limits.ptms,
            limits.missed_cleavages,
        )
    })
}

/// Maps each sequence that `peptides` finds in a graph to the graph's accessions, sorted
/// and unique.
fn group(graphs: &[TestGraph], peptides: impl Fn(&TestGraph) -> Vec<String>) -> Peptides {
    let mut groups: HashMap<String, Vec<String>> = HashMap::new();
    for g in graphs {
        for seq in peptides(g) {
            groups.entry(seq).or_default().push(g.accessions[0].clone());
        }
    }
    let mut out: Peptides = groups
        .into_iter()
        .map(|(seq, mut accs)| {
            accs.sort();
            accs.dedup();
            (seq, accs)
        })
        .collect();
    out.sort();
    out
}

pub struct Case {
    pub graphs: Vec<TestGraph>,
    /// sorted and merged
    pub intervals: Vec<Interval>,
}

pub fn random_case(seed: u64) -> Case {
    random_case_with(seed, 1..5, 50..300)
}

/// Like `random_case`, with `n_intervals` intervals of width `width` before merging.
pub fn random_case_with(
    seed: u64,
    n_intervals: std::ops::Range<usize>,
    width: std::ops::Range<i64>,
) -> Case {
    let mut rng = StdRng::seed_from_u64(seed);
    let graphs = (0..rng.random_range(3..10))
        .map(|_| {
            let (n, p) = (rng.random_range(5..40), rng.random_range(2..5));
            let mut g = random_graph(&mut rng, n, p);
            // shared accessions across graphs
            g.accessions[0] = format!("P{}", rng.random_range(0..4));
            g
        })
        .collect();
    let intervals = (0..rng.random_range(n_intervals))
        .map(|_| {
            let lower = rng.random_range(0..700);
            Interval {
                lower,
                upper: lower + rng.random_range(width.clone()),
            }
        })
        .collect();
    let intervals = merge_intervals(intervals).into_vec();
    Case { graphs, intervals }
}

/// A case for several passes: graphs consistent like real data (see `make_consistent`)
/// and many narrow intervals, so the split has something to partition.
pub fn multi_pass_case(seed: u64) -> Case {
    let case = random_case_with(seed, 6..12, 5..40);
    Case {
        graphs: case.graphs.into_iter().map(make_consistent).collect(),
        ..case
    }
}

/// Writes the graphs as a `.bpcsr`, gzipped if `gzip` (in two members, as `cat`ing
/// gzipped parts would).
pub fn write_input(path: &Path, graphs: &[TestGraph], gzip: bool) {
    let bytes = write_bpcsr(graphs);
    if !gzip {
        fs::write(path, bytes).unwrap();
        return;
    }
    let mut out = Vec::new();
    let half = bytes.len() / 2;
    for part in [&bytes[..half], &bytes[half..]] {
        let mut gz = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::fast());
        gz.write_all(part).unwrap();
        out.extend(gz.finish().unwrap());
    }
    fs::write(path, out).unwrap();
}

/// Writes the intervals as a query CSV (Da, with a header line), for the binaries.
pub fn write_queries(path: &Path, intervals: &[Interval]) {
    let da = |units: i64| units as f64 / WEIGHT_FACTOR as f64;
    let mut csv = String::from("lower,upper\n");
    for i in intervals {
        csv += &format!("{},{}\n", da(i.lower), da(i.upper));
    }
    fs::write(path, csv).unwrap();
}
