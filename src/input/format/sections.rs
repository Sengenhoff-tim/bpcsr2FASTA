//! Readers for the sections of one .bpcsr graph that need validation or reshaping.

use std::io::BufRead;

use anyhow::{Context, Result, bail, ensure};
use byteorder::{BigEndian, ReadBytesExt};

use super::binary_read::{read_cstring_into, read_u32s_into};
use crate::model::{Interval, encode_residue};

/// The counts after a graph's accession count.
pub struct Counts {
    pub n_nodes: usize,
    pub n_edges: usize,
    /// pdb slots per node
    pub n_pdbs: usize,
}

/// Reads the node, edge and pdb counts of a graph.
pub fn read_counts<R: BufRead>(reader: &mut R) -> Result<Counts> {
    let mut count = |what: &str| -> Result<usize> {
        Ok(reader
            .read_u32::<BigEndian>()
            .with_context(|| format!("reading {what} count"))? as usize)
    };
    let counts = Counts {
        n_nodes: count("node")?,
        n_edges: count("edge")?,
        n_pdbs: count("pdb")?,
    };
    ensure!(counts.n_nodes > 0, "graph has no nodes");
    Ok(counts)
}

/// Accessions (AC): `num_acc` NUL-terminated strings, the canonical accession first.
/// Decoded lossily, so the traversal and the recovery see the same names.
pub fn read_accessions<R: BufRead>(
    reader: &mut R,
    num_acc: u32,
    scratch: &mut Vec<u8>,
) -> Result<Vec<String>> {
    (0..num_acc)
        .map(|_| {
            read_cstring_into(reader, scratch).context("reading accession")?;
            Ok(String::from_utf8_lossy(scratch).into_owned())
        })
        .collect()
}

/// The canonical accession (the first of `num_acc`), the others read and dropped: unlike
/// [`read_accessions`], nothing grows with the count.
pub fn read_first_accession<R: BufRead>(
    reader: &mut R,
    num_acc: u32,
    scratch: &mut Vec<u8>,
) -> Result<Option<String>> {
    let mut first = None;
    for i in 0..num_acc {
        read_cstring_into(reader, scratch).context("reading accession")?;
        if i == 0 {
            first = Some(String::from_utf8_lossy(scratch).into_owned());
        }
    }
    Ok(first)
}

/// Nodes (NO): cumulative end offsets into the edge list, one per node, into `ends`.
pub fn read_edge_ends<R: BufRead>(
    reader: &mut R,
    n_nodes: usize,
    n_edges: usize,
    ends: &mut Vec<u32>,
) -> Result<()> {
    read_u32s_into(reader, n_nodes, ends).context("reading nodes")?;
    let mut prev = 0;
    for &end in ends.iter() {
        ensure!(
            prev <= end && end as usize <= n_edges,
            "invalid edge offsets: {prev}..{end} of {n_edges} edges"
        );
        prev = end;
    }
    Ok(())
}

/// Edges (ED): target node index per edge, into `targets`.
pub fn read_targets<R: BufRead>(
    reader: &mut R,
    n_edges: usize,
    n_nodes: usize,
    targets: &mut Vec<u32>,
) -> Result<()> {
    read_u32s_into(reader, n_edges, targets).context("reading edges")?;
    if let Some(&t) = targets.iter().find(|&&t| t as usize >= n_nodes) {
        bail!("edge target {t} out of range for {n_nodes} nodes");
    }
    Ok(())
}

/// Sequences (SQ): one string per node, into flat residue `codes` plus cumulative end
/// offsets per node (`ends`). Root and terminal carry no residues.
pub fn read_sequences<R: BufRead>(
    reader: &mut R,
    n_nodes: usize,
    scratch: &mut Vec<u8>,
    codes: &mut Vec<u8>,
    ends: &mut Vec<usize>,
) -> Result<()> {
    codes.clear();
    ends.clear();
    for node in 0..n_nodes {
        read_cstring_into(reader, scratch).context("reading sequences")?;
        if node != 0 && node != n_nodes - 1 {
            for &c in scratch.iter() {
                let Some(code) = encode_residue(c) else {
                    bail!("invalid amino acid {:?} in node {node}", c as char);
                };
                codes.push(code);
            }
        }
        ends.push(codes.len());
    }
    Ok(())
}

/// An unused pdb slot: protgraph writes NaN as 8 bytes of `0xff`, which read as -1 in both
/// bounds. Real bounds are remaining weights, never negative.
const EMPTY_PDB: (i64, i64) = (-1, -1);

/// PDBs: `n_pdbs` (lower, upper) slots per node, into the flat, per node sorted intervals
/// without the unused slots ([`EMPTY_PDB`], `all`) plus cumulative end offsets per node
/// (`ends`).
pub fn read_pdbs<R: BufRead>(
    reader: &mut R,
    n_nodes: usize,
    n_pdbs: usize,
    all: &mut Vec<Interval>,
    ends: &mut Vec<usize>,
) -> Result<()> {
    all.clear();
    ends.clear();

    for node in 0..n_nodes {
        let start = all.len();
        for _slot in 0..n_pdbs {
            let lower = reader.read_i64::<BigEndian>()?;
            let upper = reader.read_i64::<BigEndian>()?;

            if (lower, upper) == EMPTY_PDB {
                continue;
            }
            if lower < 0 || upper < lower {
                bail!(
                    "pdb interval {} Da of node {node}: {}",
                    Interval { lower, upper },
                    if lower < 0 {
                        "negative remaining weight"
                    } else {
                        "upper bound below lower bound"
                    }
                );
            }
            all.push(Interval { lower, upper });
        }
        // sorted for early exit in traversal
        all[start..].sort_unstable_by_key(|iv| iv.lower);
        ends.push(all.len());
    }

    Ok(())
}
