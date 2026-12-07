//! Deduplicated peptides on their way to the output files.

use crate::process_graphs::utilities::unpack_into;

/// Residues per line of `peptides.fasta`.
pub const FASTA_LINE_LEN: usize = 60;

/// Sequences with their complete accession id lists. Every sequence in a batch is
/// final: no other batch of the run contains it.
///
/// Sequences are stored as finished fasta lines: the sending threads (writers, shard
/// dedup workers) unpack and wrap them in parallel, and the single output thread only
/// adds the headers.
#[derive(Debug, Default)]
pub struct OutputBatch {
    /// fasta sequence lines of all peptides, every line ending in `\n`
    lines: Vec<u8>,
    accs: Vec<u8>,
    /// (line byte length, accession byte length) per peptide
    groups: Vec<(u32, u32)>,
    /// residues of the peptide being pushed
    scratch: Vec<u8>,
}

impl OutputBatch {
    /// Appends a peptide given as packed sequence and stored accession ids.
    pub fn push(&mut self, packed: &[u8], accs: &[u8]) {
        unpack_into(&mut self.scratch, packed.iter().copied());
        let start = self.lines.len();
        for line in self.scratch.chunks(FASTA_LINE_LEN) {
            self.lines.extend_from_slice(line);
            self.lines.push(b'\n');
        }
        self.accs.extend_from_slice(accs);
        self.groups
            .push(((self.lines.len() - start) as u32, accs.len() as u32));
    }

    pub fn len(&self) -> usize {
        self.groups.len()
    }

    pub fn is_empty(&self) -> bool {
        self.groups.is_empty()
    }

    pub fn byte_len(&self) -> usize {
        self.lines.len() + self.accs.len() + self.groups.len() * 8
    }

    /// Yields (fasta sequence lines, accession id bytes).
    pub fn iter(&self) -> impl Iterator<Item = (&[u8], &[u8])> {
        let (mut s, mut a) = (0usize, 0usize);
        self.groups.iter().map(move |&(sl, al)| {
            let lines = &self.lines[s..s + sl as usize];
            let accs = &self.accs[a..a + al as usize];
            s += sl as usize;
            a += al as usize;
            (lines, accs)
        })
    }
}
