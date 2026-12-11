//! .bpcsr reading, accession interning and the graph source.

use std::{fs, io::Cursor};

use rand::{SeedableRng, rngs::StdRng};
use tempfile::tempdir;

use super::fixture::{ptm_count, random_graph, write_bpcsr};
use crate::{
    convert_graphs::{
        BpcsrFile, open_graphs,
        {AccessionTable, bpcsr_reader::read_single_graph},
    },
    process_graphs::{graph::ProteinGraph, io::GraphSource},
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
        assert_eq!(e.cleaves(), (tg.cleaved[i] != 0) as u16);
        let target = g.node(e.target());
        assert_eq!(target.mono_weight(), tg.weights[tg.targets[i] as usize]);

        let mut expected: Vec<_> = tg.pdbs[tg.targets[i] as usize]
            .iter()
            .copied()
            .filter(|&(lo, _)| lo != i64::MAX)
            .collect();
        expected.sort_by_key(|&(lo, _)| lo);
        let got: Vec<_> = target.pdbs().map(|p| p.0).collect();
        assert_eq!(got, expected.iter().map(|p| p.0).collect::<Vec<_>>());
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
fn shared_accession_graphs(seed: u64) -> Vec<super::fixture::TestGraph> {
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
