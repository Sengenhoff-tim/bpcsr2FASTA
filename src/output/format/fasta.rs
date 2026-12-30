//! The records of `peptides.fasta`: `>pg|{id}:{count - 1}`, then the sequence in lines of
//! [`FASTA_LINE_LEN`] residues (see `files.rs`).

use anyhow::{Result, ensure};

use super::OutputBatch;
use crate::{
    model::{ACC_BYTES, unpack_into},
    support::BUG,
};

/// Residues per line of `peptides.fasta`.
pub const FASTA_LINE_LEN: usize = 60;

/// Appends the fasta records of `batch` to `fasta`, the first with header id `first_id`.
/// Each peptide's header id is the position of its first accession id in `metadata.bin`.
pub fn push_fasta(fasta: &mut Vec<u8>, batch: &OutputBatch, first_id: u64) -> Result<()> {
    let mut residues = Vec::new();
    let mut id = first_id;
    for (packed, accs) in batch.iter() {
        let n = (accs.len() / ACC_BYTES) as u64;
        ensure!(n > 0, "peptide without accessions ({BUG})");
        // `write!` would cost ~3x as much
        fasta.extend_from_slice(b">pg|");
        push_decimal(fasta, id);
        fasta.push(b':');
        push_decimal(fasta, n - 1);
        fasta.push(b'\n');
        unpack_into(&mut residues, packed.iter().copied());
        for line in residues.chunks(FASTA_LINE_LEN) {
            fasta.extend_from_slice(line);
            fasta.push(b'\n');
        }
        id += n;
    }
    Ok(())
}

/// Two decimal digits per value 0..100.
const DIGIT_PAIRS: &[u8; 200] = b"\
    0001020304050607080910111213141516171819\
    2021222324252627282930313233343536373839\
    4041424344454647484950515253545556575859\
    6061626364656667686970717273747576777879\
    8081828384858687888990919293949596979899";

/// Appends `n` in decimal, two digits per step (~3x faster than `write!`).
pub fn push_decimal(buf: &mut Vec<u8>, mut n: u64) {
    let mut tmp = [0u8; 20];
    let mut i = tmp.len();
    while n >= 100 {
        let d = (n % 100) as usize * 2;
        n /= 100;
        i -= 2;
        tmp[i..i + 2].copy_from_slice(&DIGIT_PAIRS[d..d + 2]);
    }
    if n >= 10 {
        let d = n as usize * 2;
        i -= 2;
        tmp[i..i + 2].copy_from_slice(&DIGIT_PAIRS[d..d + 2]);
    } else {
        i -= 1;
        tmp[i] = b'0' + n as u8;
    }
    buf.extend_from_slice(&tmp[i..]);
}
