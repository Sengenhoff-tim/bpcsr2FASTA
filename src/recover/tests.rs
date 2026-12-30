//! Graph locations, full graph reading and path recovery (`recover`).

use std::{
    collections::BTreeSet,
    fs,
    io::{Cursor, Seek, SeekFrom},
    path::Path,
};

use rand::{SeedableRng, rngs::StdRng};
use tempfile::tempdir;

use crate::{
    graph::PathLimits,
    input::{BpcsrGraphs, FullGraph, NO_POSITION, read_full_graph},
    model::{Interval, encode_acc},
    output::{ACCESSIONS_FILE, OutputBatch, OutputSink, output_path, write_accessions},
    recover::{Construction, EmitRules, Recovered, Recovery, RunOutput, describe, find_paths},
    test_common::{
        fixture::{random_graph, write_bpcsr},
        packed,
    },
};

#[test]
fn every_indexed_offset_starts_its_graph_with_all_sections() {
    let mut rng = StdRng::seed_from_u64(11);
    let mut graphs: Vec<_> = (0..6)
        .map(|i| random_graph(&mut rng, 3 + 9 * i, 1 + i % 3))
        .collect();
    for (k, g) in graphs.iter_mut().enumerate() {
        for (e, q) in g.qualifiers.iter_mut().enumerate() {
            *q = match (k + e) % 3 {
                0 => String::new(),
                1 => format!("VARIANT[{e}:{e},A -> C, VAR_{k}]"),
                _ => format!("VARMOD[{e}:{e},M:15.994915]&VARIANT[{e}:{e},Missing, VAR_{k}]"),
            };
        }
    }
    graphs[3].accessions[0] = graphs[1].accessions[0].clone(); // one accession, two graphs
    let bytes = write_bpcsr(&graphs);

    let mut reader = BpcsrGraphs::new(Cursor::new(&bytes[..]));
    let mut acc_ids = Vec::new();
    while let Some(g) = reader.next_graph().unwrap() {
        acc_ids.push(g.acc_id());
    }
    let locations = reader.take_locations();
    assert_eq!(locations.len(), graphs.len());
    assert_eq!(locations[0].offset, 0);
    assert_eq!(
        locations.iter().map(|l| l.acc_id).collect::<Vec<_>>(),
        acc_ids
    );
    assert_eq!(acc_ids[3], acc_ids[1]);

    let mut cur = Cursor::new(&bytes[..]);
    // read out of order, as recovery does
    for (l, tg) in locations.iter().zip(&graphs).rev() {
        cur.seek(SeekFrom::Start(l.offset)).unwrap();
        let g = read_full_graph(&mut cur).unwrap();
        let n = tg.n_nodes();
        assert_eq!(g.accessions, tg.accessions);
        assert_eq!(g.edge_ends, tg.edge_ends);
        assert_eq!(g.targets, tg.targets);
        assert_eq!(
            g.seqs,
            tg.seqs
                .iter()
                .map(|s| s.as_bytes().to_vec())
                .collect::<Vec<_>>()
        );
        assert_eq!(g.mono_weight, tg.weights);
        assert_eq!(
            g.cleaved,
            tg.cleaved.iter().map(|&c| c != 0).collect::<Vec<_>>()
        );
        assert_eq!(g.qualifiers, tg.qualifiers);
        assert_eq!(g.var_count, tg.vc);
        // the fixture writes position i and isoform position i + 7
        assert_eq!(g.position, (0..n as u16).collect::<Vec<_>>());
        assert_eq!(g.iso_position, (7..n as u16 + 7).collect::<Vec<_>>());
    }
}

/// root ─┬─ "" (N-term mod) ─┐
///       └──────────────────┴─ PEP ─┬─ TI ─┬─ DE ─ end
///                                  └─ W ──┘          (W: variant on isoform 1, no position)
fn hand_graph() -> FullGraph {
    let seqs = ["__start__", "", "PEP", "TI", "W", "DE", "__end__"];
    // edges: 0→1 0→2 | 1→2 | 2→3 2→4 | 3→5 | 4→5 | 5→6
    let targets = vec![1, 2, 2, 3, 4, 5, 5, 6];
    let qualifiers = [
        "VARMOD[1:1,NPEPTERM:42.0]",
        "",
        "",
        "",
        "VARIANT[4:5,TI -> W, VAR_1]",
        "",
        "",
        "",
    ];
    FullGraph {
        accessions: vec!["P1".into(), "P1-2".into()],
        edge_ends: vec![2, 3, 5, 6, 7, 8, 8],
        targets,
        seqs: seqs.iter().map(|s| s.as_bytes().to_vec()).collect(),
        position: vec![NO_POSITION, NO_POSITION, 1, 4, NO_POSITION, 6, NO_POSITION],
        iso_index: vec![0, 0, 0, 0, 1, 0, 0],
        iso_position: vec![NO_POSITION; 7],
        mono_weight: vec![0, 42, 300, 200, 186, 240, 0],
        cleaved: vec![false, false, false, true, true, false, false, false],
        qualifiers: qualifiers.iter().map(|s| s.to_string()).collect(),
        var_count: vec![0, 0, 0, 0, 1, 0, 0, 0],
    }
}

#[test]
fn paths_spell_the_peptide_and_describe_its_construction() {
    let g = hand_graph();

    // with and without the residue-less N-term node
    let paths = find_paths(&g, b"PEPTIDE");
    assert_eq!(paths.len(), 2);
    let mut found: Vec<_> = paths.iter().map(|p| describe(&g, p)).collect();
    found.sort_by_key(|c| c.ptms);
    let (plain, modified) = (&found[0], &found[1]);
    assert_eq!(plain.accession, "P1");
    assert_eq!((plain.start, plain.end), (Some(1), Some(7)));
    assert_eq!(plain.missed_cleavages, 1);
    assert_eq!((plain.variants, plain.ptms), (0, 0));
    assert_eq!(plain.mass, 740);
    assert!(plain.qualifiers.is_empty());
    assert_eq!(modified.ptms, 1);
    assert_eq!(modified.mass, 782);
    assert_eq!(modified.qualifiers, ["VARMOD[1:1,NPEPTERM:42.0]"]);

    // through the variant node: isoform accession, its qualifier, VC
    let paths = find_paths(&g, b"PEPWDE");
    let c: Vec<_> = paths.iter().map(|p| describe(&g, p)).collect();
    assert_eq!(c.len(), 2);
    for c in &c {
        assert_eq!(c.accession, "P1-2");
        assert_eq!(c.variants, 1);
        assert_eq!((c.start, c.end), (Some(1), Some(7)));
        assert!(
            c.qualifiers
                .contains(&"VARIANT[4:5,TI -> W, VAR_1]".to_string())
        );
    }

    // a path must end at the terminal with the whole peptide used
    assert!(find_paths(&g, b"PEPTI").is_empty());
    assert!(find_paths(&g, b"PEPTIDEX").is_empty());
    assert!(find_paths(&g, b"").is_empty());
}

#[test]
fn nodes_without_position_take_the_location_of_their_in_edge_feature() {
    // PEP and DE lose their positions; the edges entering them carry located features
    let mut g = hand_graph();
    g.position[2] = NO_POSITION;
    g.position[5] = NO_POSITION;
    g.qualifiers[1] = "VARIANT[1:3,ABC -> PEP, VAR_9]".into(); // root -> PEP
    g.qualifiers[6] = "VARMOD[5:5,M:16]&CONFLICT[6:7,DE -> DE]".into(); // W -> DE
    // the path that enters PEP straight from the root (edge 1)
    let paths = find_paths(&g, b"PEPWDE");
    let direct = paths.iter().find(|p| p[0] == 1).unwrap();
    let c = describe(&g, direct);
    assert_eq!((c.start, c.end), (Some(1), Some(7)));
}

#[test]
fn a_first_residue_node_without_position_gives_an_unknown_start() {
    // variant nodes have no position in protgraph's export; here the start node lacks one
    // and its in-edge carries no located feature
    let mut g = hand_graph();
    g.position[2] = NO_POSITION;
    let c = describe(&g, &find_paths(&g, b"PEPWDE")[0]);
    assert_eq!(c.start, None);
}

// ---- which paths the run emitted ----

fn construction(variants: u32, ptms: u32, missed_cleavages: u32, mass: i64) -> Construction {
    Construction {
        accession: "P1".into(),
        start: Some(3),
        end: None,
        missed_cleavages,
        variants,
        ptms,
        mass,
        qualifiers: Vec::new(),
    }
}

#[test]
fn emitted_checks_every_limit_and_inclusive_query_bounds() {
    let intervals = [
        Interval {
            lower: 100,
            upper: 200,
        },
        Interval {
            lower: 300,
            upper: 300,
        },
    ];
    let rules = EmitRules {
        limits: PathLimits {
            variants: 2,
            ptms: 1,
            missed_cleavages: 3,
        },
        intervals: &intervals,
    };
    let emitted = |v, p, c, m| construction(v, p, c, m).emitted(&rules);
    assert!(
        emitted(2, 1, 3, 100),
        "every count at its limit, mass at a lower bound"
    );
    assert!(
        emitted(0, 0, 0, 200) && emitted(0, 0, 0, 300),
        "upper bounds count"
    );
    assert!(!emitted(3, 0, 0, 150), "variants");
    assert!(!emitted(0, 2, 0, 150), "modifications");
    assert!(!emitted(0, 0, 4, 150), "missed cleavages");
    assert!(!emitted(0, 0, 0, 99) && !emitted(0, 0, 0, 250) && !emitted(0, 0, 0, 301));
}

#[test]
fn csv_has_one_row_per_path() {
    let mut with_qualifiers = construction(1, 1, 0, 1_234_500_000_001);
    with_qualifiers.end = Some(9);
    with_qualifiers.qualifiers = vec!["VARIANT[4:4,A -> C]".into(), "VARMOD[5:5,M:16]".into()];
    let recovery = Recovery {
        rows: vec![
            Recovered {
                peptide: 7,
                construction: construction(0, 0, 2, 500_000_000_000),
            },
            Recovered {
                peptide: 7,
                construction: with_qualifiers,
            },
        ],
        unexplained: Vec::new(),
    };
    let csv = |rules: Option<&EmitRules>| {
        let mut out = Vec::new();
        recovery.write_csv(&mut out, rules).unwrap();
        String::from_utf8(out).unwrap()
    };
    assert_eq!(
        csv(None),
        "ID,ACC,SPOS,EPOS,MSSCLVG,VARS,PTMS,MASS,EMITTED,QUALIFIERS\n\
         7,P1,3,?,2,0,0,500.000000000,,\n\
         7,P1,3,9,0,1,1,1234.500000001,,\"VARIANT[4:4,A -> C]|VARMOD[5:5,M:16]\"\n",
        "a field with commas is quoted"
    );
    let intervals = [Interval {
        lower: 0,
        upper: 600_000_000_000,
    }];
    let rules = EmitRules {
        limits: PathLimits {
            variants: 3,
            ptms: 3,
            missed_cleavages: 3,
        },
        intervals: &intervals,
    };
    let rows: Vec<String> = csv(Some(&rules))
        .lines()
        .skip(1)
        .map(String::from)
        .collect();
    assert!(
        rows[0].contains(",true,") && rows[1].contains(",false,"),
        "{rows:?}"
    );
}

// ---- reading a run's output back ----

/// Writes an output directory with peptides `seqs[k]` owning `accs[k]`.
fn write_output(outdir: &Path, zip: bool, seqs: &[&str], accs: &[&[u32]]) {
    let sink = OutputSink::spawn(outdir, zip.then_some(3)).unwrap();
    let sender = sink.sender();
    // two batches, so a zipped output has more than one gzip member
    for half in [0..seqs.len() / 2, seqs.len() / 2..seqs.len()] {
        let mut batch = OutputBatch::default();
        for k in half {
            let ids: Vec<u8> = accs[k].iter().flat_map(|&a| encode_acc(a)).collect();
            batch.push(&packed(seqs[k]), &ids);
        }
        sender.send(batch).unwrap();
    }
    drop(sender);
    sink.finish().unwrap();
    let names: Vec<String> = (0..4).map(|i| format!("P{i}")).collect();
    write_accessions(outdir, &names, zip.then_some(3)).unwrap();
}

#[test]
fn run_output_reads_plain_and_zipped_output_alike() {
    let seqs = [
        "PEPTIDE",
        "ACDK",
        "KLMNPQRSTVWYACDEFGHIKLMNPQRSTVWYACDEFGHIKLMNPQRSTVWYACDEFGHIK",
        "WW",
    ];
    let accs: [&[u32]; 4] = [&[0], &[1, 3], &[2], &[0, 1, 2]];
    let dir = tempdir().unwrap();
    for zip in [false, true] {
        let outdir = dir.path().join(format!("zip_{zip}"));
        write_output(&outdir, zip, &seqs, &accs);
        let output = RunOutput::open(&outdir).unwrap();
        assert_eq!(output.accessions().unwrap(), ["P0", "P1", "P2", "P3"]);

        // header ids are the positions of the first accession: 0, 1, 3, 4
        let got = output.peptides(&BTreeSet::from([4, 0, 3])).unwrap();
        let summary: Vec<_> = got
            .iter()
            .map(|p| {
                (
                    p.id,
                    String::from_utf8(p.seq.clone()).unwrap(),
                    p.acc_ids.clone(),
                )
            })
            .collect();
        assert_eq!(
            summary,
            [
                (0, seqs[0].to_string(), vec![0]),
                (3, seqs[2].to_string(), vec![2]),
                (4, seqs[3].to_string(), vec![0, 1, 2]),
            ],
            "zip {zip}"
        );

        let err = output
            .peptides(&BTreeSet::from([2]))
            .unwrap_err()
            .to_string();
        assert!(err.contains("2 is not a peptide id"), "{err}");
    }
}

#[test]
fn run_output_refuses_incomplete_directories() {
    let dir = tempdir().unwrap();
    let err = RunOutput::open(dir.path()).err().unwrap().to_string();
    assert!(err.contains("no peptides.fasta"), "{err}");

    write_output(dir.path(), false, &["ACDK", "PEPTIDE"], &[&[0], &[1]]);
    let accessions = output_path(dir.path(), ACCESSIONS_FILE, false);
    fs::write(&accessions, "id,accession\n0,P0\n2,P2\n").unwrap();
    let err = RunOutput::open(dir.path())
        .unwrap()
        .accessions()
        .unwrap_err()
        .to_string();
    assert!(err.contains("ids must count up from 0"), "{err}");
}
