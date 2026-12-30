//! Layout of a node block inside the graph arena.
//!
//! Every node owns one contiguous block, so all data needed when stepping onto a
//! node (weight, pdb intervals, outgoing edges) is a single random access:
//!
//! ```text
//! word 0             mono_weight (i64)
//! word 1             n_edges (bits 0..32) | n_pdbs (bits 32..64)
//! 2 * n_pdbs         pdb intervals, (lower, upper) as i64, sorted by lower
//! n_edges            edges, one per word, see [`Edge`]
//! ⌈(4 + seq_len)/8⌉  seq_len (u32), then residue codes (see `model/residues.rs`), one per byte;
//!                    bytes in little-endian order within each word
//! ```
//!
//! The sequence length sits in the sequence section, which only output building reads,
//! so traversal never touches it.

use crate::model::{Interval, QueryIndex};

use super::Edge;

/// Header words: weight, then both counts.
pub(super) const HDR_WORDS: usize = 2;
/// Bytes of the sequence length prefix.
const SEQ_LEN_BYTES: usize = 4;

/// Largest edge count of a node (the root links to every peptide start).
pub const MAX_NODE_EDGES: usize = u32::MAX as usize;
/// Largest pdb interval count of a node (scales with the edges as well).
pub const MAX_NODE_PDBS: usize = u32::MAX as usize;
/// Largest residue count of a node.
pub const MAX_NODE_RESIDUES: usize = u32::MAX as usize;

/// `n_pdbs` sits in the upper half of header word 1.
const PDBS_SHIFT: u32 = 32;

#[inline]
pub(super) const fn block_words(n_edges: usize, n_pdbs: usize, seq_len: usize) -> usize {
    HDR_WORDS + 2 * n_pdbs + n_edges + (SEQ_LEN_BYTES + seq_len).div_ceil(8)
}

/// Word 1 of a block. Counts must be within the `MAX_NODE_*` limits.
#[inline]
pub(super) const fn encode_counts(n_edges: usize, n_pdbs: usize) -> u64 {
    n_edges as u64 | (n_pdbs as u64) << PDBS_SHIFT
}

/// Words of the sequence section: the 4-byte length prefix, then the residue codes, packed
/// little-endian, 8 bytes to a word; read straight from `seq`, without a copy per node.
pub(super) fn encode_seq(seq: &[u8]) -> impl Iterator<Item = u64> + '_ {
    let len = (seq.len() as u32).to_le_bytes();
    let n = len.len() + seq.len();
    let byte = move |k: usize| {
        if k < len.len() {
            len[k]
        } else {
            seq[k - len.len()]
        }
    };
    (0..n.div_ceil(8)).map(move |w| {
        (w * 8..(w * 8 + 8).min(n))
            .fold(0u64, |word, k| word | (byte(k) as u64) << (8 * (k - w * 8)))
    })
}

/// View on a single node block.
#[derive(Clone, Copy)]
pub struct Node<'a> {
    /// the arena from this block's start on
    block: &'a [u64],
    n_edges: usize,
    n_pdbs: usize,
}

impl<'a> Node<'a> {
    /// Decodes the block starting at word `offset` of `arena`.
    #[inline]
    pub(crate) fn at(arena: &'a [u64], offset: u32) -> Self {
        let o = offset as usize;
        let counts = arena[o + 1];
        Node {
            block: &arena[o..],
            n_edges: (counts & u32::MAX as u64) as usize,
            n_pdbs: (counts >> PDBS_SHIFT) as usize,
        }
    }

    #[inline]
    pub fn mono_weight(self) -> i64 {
        self.block[0] as i64
    }

    #[inline]
    fn pdb(self, i: usize) -> Interval {
        let w = HDR_WORDS + 2 * i;
        Interval {
            lower: self.block[w] as i64,
            upper: self.block[w + 1] as i64,
        }
    }

    /// pdb intervals as (lower, upper)
    #[cfg(test)]
    pub fn pdbs(self) -> impl Iterator<Item = (i64, i64)> + 'a {
        (0..self.n_pdbs).map(move |i| {
            let iv = self.pdb(i);
            (iv.lower, iv.upper)
        })
    }

    #[inline]
    pub fn edges(self) -> impl ExactSizeIterator<Item = Edge> + 'a {
        let base = HDR_WORDS + 2 * self.n_pdbs;
        self.block[base..base + self.n_edges]
            .iter()
            .map(|&w| Edge(w))
    }

    /// Out-edge `i` of this node.
    #[inline]
    pub fn edge(self, i: usize) -> Edge {
        assert!(
            i < self.n_edges,
            "edge {i} of a node with {} edges",
            self.n_edges
        );
        Edge(self.block[HDR_WORDS + 2 * self.n_pdbs + i])
    }

    /// Residue codes of this node.
    #[inline]
    pub fn seq(self) -> impl Iterator<Item = u8> + 'a {
        let base = HDR_WORDS + 2 * self.n_pdbs + self.n_edges;
        let block = self.block;
        let byte = move |i: usize| (block[base + i / 8] >> (8 * (i % 8))) as u8;
        let len = u32::from_le_bytes([byte(0), byte(1), byte(2), byte(3)]) as usize;
        (SEQ_LEN_BYTES..SEQ_LEN_BYTES + len).map(byte)
    }

    /// True if any query interval, shifted by `offset`, overlaps a pdb interval of this node.
    /// The queries are sorted and disjoint, so they are ordered by their upper bounds as
    /// well; the node intervals are sorted by `lower`, so the first candidate query never
    /// moves backwards. The index gives each pdb's first candidate in one read (see
    /// [`QueryIndex`]); only the few queries of that bucket are stepped over.
    #[inline]
    pub fn has_overlapping_interval(self, queries: &QueryIndex, offset: i64) -> bool {
        let q = queries.intervals();
        let mut i = 0;
        for p in 0..self.n_pdbs {
            let pdb = self.pdb(p);
            // saturating: a pdb bound may be i64::MAX (no upper limit)
            i = i.max(queries.start(pdb.lower.saturating_add(offset)));
            while i < q.len() && q[i].upper - offset < pdb.lower {
                i += 1;
            }
            match q.get(i) {
                // every query ends before this pdb, so it misses every later pdb too
                None => return false,
                Some(x) if x.lower - offset <= pdb.upper => return true,
                Some(_) => {}
            }
        }
        false
    }
}
