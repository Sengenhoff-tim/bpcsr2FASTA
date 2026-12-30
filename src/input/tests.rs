//! .bpcsr reading, accession interning and the graph source.

use std::{
    fs,
    io::{self, BufRead, Cursor, Read, Write},
};

use flate2::{Compression, write::GzEncoder};
use rand::{SeedableRng, rngs::StdRng};
use tempfile::tempdir;

use super::format::{CountingReader, GraphScratch, read_single_graph_with};
use crate::{
    graph::ProteinGraph,
    input::{
        AccessionNames, AccessionTable, BpcsrFile, BpcsrGraphs, GraphIndex, GraphLocation,
        GraphReader, ReadAhead, count_varmods, first_location, is_gzip, open_bpcsr, open_graphs,
        read_full_graph, read_single_graph,
    },
    test_common::fixture::{PDB_SENTINEL, TestGraph, ptm_count, random_graph, write_bpcsr},
};

/// Reads every graph of an in-memory .bpcsr with the production reader.
fn read_all(bytes: &[u8]) -> anyhow::Result<(Vec<ProteinGraph>, AccessionTable)> {
    let mut cur = Cursor::new(bytes);
    let mut table = AccessionTable::default();
    let mut out = Vec::new();
    while (cur.position() as usize) < bytes.len() {
        let mut n_acc = [0u8; 4];
        std::io::Read::read_exact(&mut cur, &mut n_acc)?;
        out.push(read_single_graph(
            u32::from_be_bytes(n_acc),
            &mut cur,
            &mut table,
        )?);
    }
    Ok((out, table))
}

fn same(a: &ProteinGraph, b: &ProteinGraph) -> bool {
    a.acc_id() == b.acc_id() && a.terminal() == b.terminal() && a.arena() == b.arena()
}

#[test]
fn reader_keeps_first_accession_and_skips_start_end_sequences() {
    let mut rng = StdRng::seed_from_u64(1);
    let tg = random_graph(&mut rng, 12, 3);
    let (graphs, table) = read_all(&write_bpcsr(std::slice::from_ref(&tg))).unwrap();
    let g = &graphs[0];

    assert_eq!(table.names(), &tg.accessions[..1]);
    assert_eq!(g.acc_id(), 0);
    assert_eq!(g.node(0).seq().count(), 0);
    assert_eq!(g.node(g.terminal()).seq().count(), 0);

    // every edge of the root keeps its flags, sentinel pdbs are dropped and the rest sorted
    let root = g.node(0);
    for (e, i) in root.edges().zip(tg.edges_of(0)) {
        assert_eq!(e.variants(), tg.vc[i] as u16);
        assert_eq!(e.ptms(), ptm_count(&tg.qualifiers[i]));
        assert_eq!(e.cleaved(), tg.cleaved[i] != 0);
        let target = g.node(e.target());
        assert_eq!(target.mono_weight(), tg.weights[tg.targets[i] as usize]);

        let mut expected: Vec<_> = tg.pdbs[tg.targets[i] as usize]
            .iter()
            .copied()
            .filter(|&p| p != PDB_SENTINEL)
            .collect();
        expected.sort_by_key(|&(lo, _)| lo);
        let got: Vec<_> = target.pdbs().map(|p| p.0).collect();
        assert_eq!(got, expected.iter().map(|p| p.0).collect::<Vec<_>>());
    }
}

/// protgraph writes unused pdb slots as NaN, 8 bytes of `0xff`, read as (-1, -1): they
/// are dropped, not kept as an interval that lets masses 1e-9 Da beyond a query pass. Any
/// other negative bound, or an upper bound below the lower one, is a broken file.
#[test]
fn unused_pdb_slots_are_dropped_and_broken_ones_refused() {
    let mut rng = StdRng::seed_from_u64(9);
    let mut g = random_graph(&mut rng, 4, 3);
    for slots in &mut g.pdbs {
        *slots = vec![(5, 9), PDB_SENTINEL, (0, 0)];
    }
    let (graphs, _) = read_all(&write_bpcsr(std::slice::from_ref(&g))).unwrap();
    let graph = &graphs[0];
    let mut seen = 0;
    for edge in graph.node(0).edges() {
        let pdbs: Vec<_> = graph.node(edge.target()).pdbs().collect();
        assert_eq!(pdbs, [(0, 0), (5, 9)]);
        seen += 1;
    }
    assert!(seen > 0);

    for (slot, reason) in [
        ((-2, 9), "negative remaining weight"),
        ((-1, 9), "negative remaining weight"),
        ((9, 5), "upper bound below lower bound"),
    ] {
        g.pdbs[1][1] = slot;
        let Err(err) = read_all(&write_bpcsr(std::slice::from_ref(&g))) else {
            panic!("{slot:?} accepted");
        };
        let err = format!("{err:#}");
        assert!(err.contains(reason), "{slot:?}: {err}");
    }
}

#[test]
fn accessions_are_interned_in_order_of_appearance() {
    let mut rng = StdRng::seed_from_u64(5);
    let mut graphs: Vec<_> = (0..4).map(|_| random_graph(&mut rng, 5, 1)).collect();
    for (g, acc) in graphs.iter_mut().zip(["B", "A", "B", "C"]) {
        g.accessions[0] = acc.into();
    }
    let (read, table) = read_all(&write_bpcsr(&graphs)).unwrap();
    assert_eq!(
        read.iter().map(|g| g.acc_id()).collect::<Vec<_>>(),
        [0, 1, 0, 2]
    );
    assert_eq!(table.names(), ["B", "A", "C"]);
}

#[test]
fn reader_rejects_bad_input() {
    let mut rng = StdRng::seed_from_u64(2);
    let base = random_graph(&mut rng, 6, 2);

    let mut bad_residue = base.clone();
    bad_residue.seqs[2] = "AC#D".into();

    let mut bad_target = base.clone();
    bad_target.targets[0] = 99;

    let mut bad_offsets = base.clone();
    bad_offsets.edge_ends[1] = bad_offsets.targets.len() as u32 + 1;

    let mut bad_pdb = base.clone();
    bad_pdb.pdbs[1][0] = (10, 5);

    for g in [bad_residue, bad_target, bad_offsets, bad_pdb] {
        assert!(read_all(&write_bpcsr(&[g])).is_err());
    }

    // large variant counts are capped, not rejected
    let mut many_features = base.clone();
    many_features.vc[0] = 200;
    assert!(read_all(&write_bpcsr(&[many_features])).is_ok());

    // truncated file
    let bytes = write_bpcsr(&[base]);
    assert!(read_all(&bytes[..bytes.len() - 3]).is_err());
}

/// Graphs with repeated accessions, so interning order matters.
fn shared_accession_graphs(seed: u64) -> Vec<crate::test_common::fixture::TestGraph> {
    let mut rng = StdRng::seed_from_u64(seed);
    (0..8)
        .map(|i| {
            let mut g = random_graph(&mut rng, 5 + 3 * i, 2 + i % 3);
            g.accessions[0] = format!("P{}", (i * 5) % 3);
            g
        })
        .collect()
}

#[test]
fn bpcsr_source_streams_the_same_graphs_in_every_pass() {
    let dir = tempdir().unwrap();
    let bytes = write_bpcsr(&shared_accession_graphs(6));
    let input = dir.path().join("database.bpcsr");
    fs::write(&input, &bytes).unwrap();
    let (expected, table) = read_all(&bytes).unwrap();

    let source = BpcsrFile::open(&input).unwrap();
    assert!(source.accessions().known().is_empty());
    for _pass in 0..2 {
        let mut graphs = source.graphs().unwrap();
        for g in &expected {
            assert!(same(g, &graphs.next_graph().unwrap().unwrap()));
        }
        assert!(graphs.next_graph().unwrap().is_none());
        // names are learned while reading, the same ids in every pass
        assert_eq!(source.accessions().known(), table.names());
    }
}

#[test]
fn open_graphs_streams_the_bpcsr_and_writes_nothing() {
    let dir = tempdir().unwrap();
    let bytes = write_bpcsr(&shared_accession_graphs(7));
    let input = dir.path().join("database.bpcsr");
    fs::write(&input, &bytes).unwrap();
    let (expected, table) = read_all(&bytes).unwrap();

    let source = open_graphs(&input).unwrap();
    assert!(
        source.accessions().known().is_empty(),
        "learned while reading"
    );
    let mut graphs = source.graphs().unwrap();
    for g in &expected {
        assert!(same(g, &graphs.next_graph().unwrap().unwrap()));
    }
    assert!(graphs.next_graph().unwrap().is_none());
    assert_eq!(source.accessions().known(), table.names());
    assert_eq!(
        fs::read_dir(dir.path()).unwrap().count(),
        1,
        "only the input"
    );
}

// ---- qualifiers (QU) ----

#[test]
fn first_location_of_a_located_feature() {
    let loc = |s: &str| first_location(s.as_bytes());
    assert_eq!(loc("VARIANT[69:69,V -> M, VAR_062028]"), Some(69));
    assert_eq!(loc("VARMOD[5:5,M:16]&MUTAGEN[143:144,RW->A]"), Some(143));
    assert_eq!(loc("CONFLICT[7:7,A -> C]&VARIANT[9:9,C -> D]"), Some(7));
    assert_eq!(loc("VARIANT[?:12,Missing]"), None);
    assert_eq!(loc("OR[VARIANT[1:1,A -> C]|VARIANT[2:2,A -> D]]"), None);
    assert_eq!(loc("SIGNAL[1:22]"), None);
    assert_eq!(loc(""), None);
}

fn varmods(s: &str) -> u32 {
    count_varmods(s.as_bytes())
}

#[test]
fn plain_features() {
    assert_eq!(varmods(""), 0);
    assert_eq!(varmods("None"), 0);
    assert_eq!(varmods("VARIANT[143:143,R -> W, VAR_1]"), 0);
    assert_eq!(varmods("VARMOD[5:5,M:15.994915]"), 1);
    assert_eq!(
        varmods("VARIANT[3:3,A -> C, VAR_2]&VARMOD[5:5,M:15.994915]&VARMOD[1:1,NPEPTERM:42.0]"),
        2
    );
    // the type must match exactly
    assert_eq!(varmods("FIXMOD[5:5,C:57.021464]&XVARMOD[1:1,x]"), 0);
}

#[test]
fn or_takes_the_smallest_alternative() {
    assert_eq!(
        varmods("OR[VARMOD[1:1,S:79.9],VARMOD[2:2,S:79.9]|VARMOD[3:3,T:79.9]]"),
        1
    );
    assert_eq!(
        varmods("OR[VARMOD[1:1,S:79.9]|VARIANT[2:2,A -> C, VAR_3]]"),
        0
    );
    assert_eq!(
        varmods(
            "OR[VARMOD[1:1,S:79.9],VARMOD[2:2,S:79.9]|VARMOD[3:3,T:79.9],VARMOD[4:4,T:79.9]]&VARMOD[5:5,M:16]"
        ),
        3
    );
    // an empty alternative (VAR_SEQ is not written) counts 0
    assert_eq!(varmods("OR[|VARMOD[1:1,M:16]]"), 0);
    // nested
    assert_eq!(
        varmods(
            "OR[OR[VARMOD[1:1,a]|VARMOD[2:2,b],VARMOD[3:3,c]],VARMOD[4:4,d]|VARMOD[5:5,e],VARMOD[6:6,f],VARMOD[7:7,g]]"
        ),
        2
    );
}

#[test]
fn separators_inside_feature_texts_are_ignored() {
    assert_eq!(
        varmods("OR[VARIANT[1:1,A -> C | D, VAR_1],VARMOD[2:2,M:16]]"),
        1
    );
    assert_eq!(varmods("VARIANT[1:1,a&b]&VARMOD[2:2,M:16]"), 1);
}

// ---- byte readers ----

#[test]
fn counting_reader_counts_read_and_consumed_bytes() {
    let mut r = CountingReader::new(Cursor::new(b"abcdefgh".to_vec()));
    let mut buf = [0u8; 3];
    r.read_exact(&mut buf).unwrap();
    assert_eq!(r.position(), 3);
    assert_eq!(r.fill_buf().unwrap(), b"defgh");
    assert_eq!(r.position(), 3, "looking does not count");
    r.consume(2);
    assert_eq!(r.position(), 5);
    let mut rest = Vec::new();
    r.read_to_end(&mut rest).unwrap();
    assert_eq!((rest.as_slice(), r.position()), (&b"fgh"[..], 8));
}

fn read_ahead_all(data: Vec<u8>) -> Vec<u8> {
    let mut out = Vec::new();
    ReadAhead::new(Cursor::new(data))
        .unwrap()
        .read_to_end(&mut out)
        .unwrap();
    out
}

#[test]
fn read_ahead_yields_the_input_unchanged() {
    assert!(read_ahead_all(Vec::new()).is_empty());
    assert_eq!(read_ahead_all(b"short".to_vec()), b"short");
    // spans several read-ahead blocks (4 MiB each), the last one partial
    let long: Vec<u8> = (0..9 << 20).map(|i: u32| (i * 7 % 251) as u8).collect();
    assert_eq!(read_ahead_all(long.clone()), long);
}

/// Yields `ok` bytes, then fails.
struct FailingReader {
    ok: usize,
}

impl Read for FailingReader {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        if self.ok == 0 {
            return Err(io::Error::other("disk on fire"));
        }
        let n = buf.len().min(self.ok);
        buf[..n].fill(1);
        self.ok -= n;
        Ok(n)
    }
}

#[test]
fn read_ahead_passes_on_a_read_error() {
    let mut out = Vec::new();
    let err = ReadAhead::new(FailingReader { ok: 10 })
        .unwrap()
        .read_to_end(&mut out)
        .unwrap_err();
    assert!(err.to_string().contains("disk on fire"), "{err}");
}

// ---- plain and gzipped input ----

/// `bytes` as gzip, in `members` concatenated members (as pigz and bgzip write them).
fn gzip(bytes: &[u8], members: usize) -> Vec<u8> {
    let mut out = Vec::new();
    for chunk in bytes.chunks(bytes.len().div_ceil(members).max(1)) {
        let mut enc = GzEncoder::new(Vec::new(), Compression::fast());
        enc.write_all(chunk).unwrap();
        out.extend(enc.finish().unwrap());
    }
    out
}

#[test]
fn gzipped_input_is_detected_and_read_across_members() {
    let dir = tempdir().unwrap();
    let bytes = write_bpcsr(&shared_accession_graphs(8));
    let (plain, zipped) = (dir.path().join("plain"), dir.path().join("zipped"));
    fs::write(&plain, &bytes).unwrap();
    fs::write(&zipped, gzip(&bytes, 3)).unwrap();

    assert!(!is_gzip(&plain).unwrap());
    assert!(is_gzip(&zipped).unwrap());
    for path in [&plain, &zipped] {
        let mut read = Vec::new();
        open_bpcsr(path).unwrap().read_to_end(&mut read).unwrap();
        assert_eq!(read, bytes, "{}", path.display());
    }
    assert!(is_gzip(&dir.path().join("missing")).is_err());
}

/// The graphs of `bytes` and where each starts.
fn locations(bytes: &[u8]) -> Vec<GraphLocation> {
    let mut graphs = BpcsrGraphs::new(Cursor::new(bytes));
    while graphs.next_graph().unwrap().is_some() {}
    graphs.take_locations()
}

#[test]
fn graph_reader_reads_graphs_at_their_offsets() {
    let dir = tempdir().unwrap();
    let tgs = shared_accession_graphs(9);
    let bytes = write_bpcsr(&tgs);
    let locs = locations(&bytes);
    let (plain, zipped) = (dir.path().join("plain"), dir.path().join("zipped"));
    fs::write(&plain, &bytes).unwrap();
    fs::write(&zipped, gzip(&bytes, 2)).unwrap();

    // plain input seeks in both directions
    let mut reader = GraphReader::open(&plain).unwrap();
    for i in [3, 0, 7, 3] {
        let g = reader.graph_at(locs[i].offset).unwrap();
        assert_eq!(g.accessions, tgs[i].accessions);
    }

    // gzipped input only forward
    let mut reader = GraphReader::open(&zipped).unwrap();
    for i in [1, 4, 7] {
        assert_eq!(
            reader.graph_at(locs[i].offset).unwrap().accessions,
            tgs[i].accessions
        );
    }
    let err = reader.graph_at(locs[2].offset).unwrap_err().to_string();
    assert!(err.contains("only be read forward"), "{err}");
}

// ---- graphs.idx ----

#[test]
fn graph_index_roundtrips_and_refuses_damaged_files() {
    let dir = tempdir().unwrap();
    let bytes = write_bpcsr(&shared_accession_graphs(10));
    let source = dir.path().join("database.bpcsr");
    fs::write(&source, &bytes).unwrap();
    let index = GraphIndex::new(&source, locations(&bytes)).unwrap();
    assert!(index.source.is_absolute());
    assert_eq!(index.source_len, bytes.len() as u64);

    let path = dir.path().join("graphs.idx");
    index.write(&path).unwrap();
    assert_eq!(GraphIndex::read(&path).unwrap(), index);

    let written = fs::read(&path).unwrap();
    let mut wrong_magic = written.clone();
    wrong_magic[5] = 9; // the version byte
    let mut trailing = written.clone();
    trailing.push(0);
    for (bad, what) in [
        (wrong_magic, "not a graph index"),
        (trailing, "trailing bytes"),
        (written[..written.len() - 1].to_vec(), ""),
    ] {
        fs::write(&path, bad).unwrap();
        let err = format!("{:#}", GraphIndex::read(&path).unwrap_err());
        assert!(err.contains(what), "{err}");
    }

    // an entry count beyond the file: fails at its end (nothing is sized by the count)
    let n = index.graphs.len();
    let at = written.len() - n * 12 - 8; // n: u64 before the n entries of 12 bytes
    assert_eq!(
        written[at..at + 8],
        (n as u64).to_le_bytes(),
        "layout changed"
    );
    let mut lying = written.clone();
    lying[at..at + 8].copy_from_slice(&u64::MAX.to_le_bytes());
    fs::write(&path, lying).unwrap();
    let err = format!("{:#}", GraphIndex::read(&path).unwrap_err());
    assert!(
        err.contains(&format!("entry {} of {}", n + 1, u64::MAX)) && err.contains("end of file"),
        "{err}"
    );
}

// ---- accession names ----

#[test]
fn accession_names_are_learned_in_order() {
    let names = AccessionNames::default();
    names.learn(0, "P1").unwrap();
    names.learn(1, "P2").unwrap();
    names.learn(0, "ignored, already known").unwrap();
    assert!(names.learn(3, "P4").is_err(), "id 2 is missing");
    assert_eq!(names.known(), ["P1", "P2"]);
    assert_eq!(names.display(1), "P2");
    assert_eq!(names.display(5), "#5");
}

// ---- header sections ----

#[test]
fn non_utf8_accessions_get_the_same_name_in_both_readers() {
    let mut rng = StdRng::seed_from_u64(11);
    let mut tg = random_graph(&mut rng, 6, 2);
    tg.accessions = vec!["PXX1".into(), "PXX1-2".into()];
    let mut bytes = write_bpcsr(std::slice::from_ref(&tg));
    let at = bytes.windows(4).position(|w| w == b"PXX1").unwrap();
    bytes[at + 1] = 0xff; // not utf-8

    let (_, table) = read_all(&bytes).unwrap();
    let full = read_full_graph(&mut Cursor::new(&bytes)).unwrap();
    assert_eq!(table.names()[0], "P\u{fffd}X1");
    assert_eq!(full.accessions[0], table.names()[0]);
    assert_eq!(full.accessions[1], "PXX1-2");
}

#[test]
fn graphs_without_nodes_are_refused() {
    // accession count, then node, edge and pdb counts, all 0
    let bytes = [0u8; 16];
    let Err(err) = read_all(&bytes) else {
        panic!("a graph without nodes was read")
    };
    assert!(format!("{err:#}").contains("no nodes"), "{err:#}");
    let err = format!(
        "{:#}",
        read_full_graph(&mut Cursor::new(&bytes)).unwrap_err()
    );
    assert!(err.contains("no nodes"), "{err}");
}

#[test]
fn full_graph_keeps_every_section() {
    let mut rng = StdRng::seed_from_u64(12);
    let tg: TestGraph = random_graph(&mut rng, 9, 3);
    let g = read_full_graph(&mut Cursor::new(write_bpcsr(std::slice::from_ref(&tg)))).unwrap();
    assert_eq!(g.accessions, tg.accessions);
    assert_eq!(g.edge_ends, tg.edge_ends);
    assert_eq!(g.targets, tg.targets);
    assert_eq!(g.mono_weight, tg.weights);
    assert_eq!(g.qualifiers, tg.qualifiers);
    assert_eq!(g.var_count, tg.vc);
    assert_eq!(
        g.cleaved,
        tg.cleaved.iter().map(|&c| c != 0).collect::<Vec<_>>()
    );
    // root and terminal carry markers, not residues
    assert!(g.residues(0).is_empty() && g.residues(g.terminal()).is_empty());
    assert_eq!(g.residues(1), tg.seqs[1].as_bytes());
}

// ---- untrusted counts, the reused scratch ----

/// Reads every graph of an in-memory .bpcsr with one scratch for all of them.
fn read_all_with(bytes: &[u8], scratch: &mut GraphScratch) -> anyhow::Result<Vec<ProteinGraph>> {
    let mut cur = Cursor::new(bytes);
    let mut table = AccessionTable::default();
    let mut out = Vec::new();
    while (cur.position() as usize) < bytes.len() {
        let mut n_acc = [0u8; 4];
        cur.read_exact(&mut n_acc)?;
        out.push(read_single_graph_with(
            u32::from_be_bytes(n_acc),
            &mut cur,
            &mut table,
            scratch,
        )?);
    }
    Ok(out)
}

/// The scratch keeps the sections of the previous graph: every graph must come out as if
/// read alone, small graphs after large ones included.
#[test]
fn graphs_read_with_one_scratch_are_the_graphs_read_alone() {
    let mut rng = StdRng::seed_from_u64(7);
    let graphs: Vec<TestGraph> = [40, 3, 25, 4, 60, 5]
        .into_iter()
        .map(|n| random_graph(&mut rng, n, 1 + n % 3))
        .collect();
    let bytes = write_bpcsr(&graphs);
    let (alone, _) = read_all(&bytes).unwrap();
    let mut scratch = GraphScratch::default();
    let reused = read_all_with(&bytes, &mut scratch).unwrap();
    assert_eq!(alone.len(), reused.len());
    for (a, b) in alone.iter().zip(&reused) {
        assert!(same(a, b));
    }
    assert!(scratch.bytes() > 0, "the scratch keeps its capacity");
}

/// A count in a graph's header far beyond what the file holds (a damaged or wrong file)
/// fails at the end of the input, having allocated about what the file held: vectors grow
/// with the data read, never with a count.
#[test]
fn counts_beyond_the_file_fail_at_its_end_without_allocating_them() {
    let mut rng = StdRng::seed_from_u64(8);
    let bytes = write_bpcsr(&[random_graph(&mut rng, 20, 2)]);
    // header: accession count, node count, edge count, pdb slot count (u32, big endian)
    for (field, what) in [(0, "accessions"), (4, "nodes"), (8, "edges"), (12, "pdbs")] {
        let mut lying = bytes.clone();
        lying[field..field + 4].copy_from_slice(&u32::MAX.to_be_bytes());
        let mut scratch = GraphScratch::default();
        let err = read_all_with(&lying, &mut scratch).expect_err(what);
        // u32::MAX values of 4-8 bytes would be 16-32 GiB
        assert!(
            scratch.bytes() < 4 << 20,
            "{what}: {} bytes of scratch for {} bytes of input ({err:#})",
            scratch.bytes(),
            lying.len()
        );
    }
}

/// Counts one beyond what the file holds: both readers fail instead of reading garbage as a
/// graph. One more pdb slot (the last section) runs into the end of the file; one more
/// accession, node or edge shifts what is read after it, which a check of the misread offsets
/// or targets refuses first.
#[test]
fn counts_one_beyond_the_file_fail_in_both_readers() {
    let mut rng = StdRng::seed_from_u64(9);
    let bytes = write_bpcsr(&[random_graph(&mut rng, 20, 2)]);
    let ends = |err: anyhow::Error| format!("{err:#}").contains("end of file");
    for (field, what) in [(0, "accessions"), (4, "nodes"), (8, "edges"), (12, "pdbs")] {
        let mut lying = bytes.clone();
        let count = u32::from_be_bytes(lying[field..field + 4].try_into().unwrap());
        lying[field..field + 4].copy_from_slice(&(count + 1).to_be_bytes());
        // as a run reads, which notes a truncation as such
        let err = BpcsrGraphs::new(Cursor::new(&lying[..]))
            .next_graph()
            .expect_err(what);
        let full = read_full_graph(&mut Cursor::new(&lying)).expect_err(what);
        if what == "pdbs" {
            assert!(ends(err), "{what}");
            assert!(ends(full), "{what}");
        }
    }
}

/// A gzipped input with a lying node count fails at the end of the decompressed data, with
/// no more scratch than an honest graph needs.
#[test]
fn a_gzipped_input_with_a_lying_count_fails_at_its_end() {
    let dir = tempdir().unwrap();
    let mut rng = StdRng::seed_from_u64(10);
    let mut bytes = write_bpcsr(&[random_graph(&mut rng, 20, 2)]);
    bytes[4..8].copy_from_slice(&u32::MAX.to_be_bytes()); // nodes
    let path = dir.path().join("lying.bpcsr.gz");
    fs::write(&path, gzip(&bytes, 2)).unwrap();
    let mut graphs = BpcsrGraphs::new(std::io::BufReader::new(open_bpcsr(&path).unwrap()));
    let err = graphs
        .next_graph()
        .expect_err("u32::MAX nodes in a small file");
    assert!(format!("{err:#}").contains("end of file"), "{err:#}");
    assert!(
        graphs.scratch_bytes() < 4 << 20,
        "{} bytes of scratch",
        graphs.scratch_bytes()
    );
}

/// A FASTA file given as the graph file: its first bytes read as a billion accessions and
/// garbage counts. It must fail with an error, quickly and without allocating for them.
#[test]
fn a_fasta_file_is_refused_as_graph_input() {
    let fasta =
        b">sp|P12345|TEST_HUMAN Test protein OS=Homo sapiens\nMKVLAAGIVGLLLAGCSS\nPEPTIDE\n";
    let mut graphs = BpcsrGraphs::new(Cursor::new(&fasta[..]));
    let err = graphs.next_graph().expect_err("a FASTA file is no .bpcsr");
    assert!(format!("{err:#}").contains("end of file"), "{err:#}");
}

// ---- errors that name their file ----

/// A full disk while writing `graphs.idx` (`/dev/full` under its name): the error names the
/// file.
#[cfg(target_os = "linux")]
#[test]
fn a_failing_graph_index_write_names_the_file() {
    let dir = tempdir().unwrap();
    let bytes = write_bpcsr(&shared_accession_graphs(10));
    let source = dir.path().join("database.bpcsr");
    fs::write(&source, &bytes).unwrap();
    let index = GraphIndex::new(&source, locations(&bytes)).unwrap();
    let path = dir.path().join("graphs.idx");
    std::os::unix::fs::symlink("/dev/full", &path).unwrap();
    let err = format!("{:#}", index.write(&path).unwrap_err());
    assert!(
        err.contains(&format!("writing {}", path.display())) && err.contains("No space left"),
        "{err}"
    );
}

/// `graphs.idx` records the input path as UTF-8: an input path that isn't is refused when
/// the input is opened, not at the end of the run (which would lose its output).
#[cfg(unix)]
#[test]
fn an_input_path_that_is_not_utf8_is_refused_at_once() {
    use std::{ffi::OsStr, os::unix::ffi::OsStrExt};

    let dir = tempdir().unwrap();
    let path = dir.path().join(OsStr::from_bytes(b"graphs\xff.bpcsr"));
    fs::write(&path, write_bpcsr(&shared_accession_graphs(1))).unwrap();
    let err = open_graphs(&path).expect_err("a path that is not UTF-8");
    assert!(format!("{err:#}").contains("not valid UTF-8"), "{err:#}");
}
