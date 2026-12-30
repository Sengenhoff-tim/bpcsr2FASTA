//! Batches of traversal results sent from workers to writers.

/// One traversal result: packed sequence, its hash and the accession id it came from.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct WorkerRecord<'a> {
    pub hash: u64,
    pub acc: u32,
    pub seq: &'a [u8],
}

/// Bytes before a record's sequence: hash (8), accession id (4), sequence length (2).
const HEADER_BYTES: usize = 8 + 4 + 2;

/// Longest packed sequence a record holds: its length is stored in 2 bytes.
pub const MAX_SEQ_BYTES: usize = u16::MAX as usize;

/// Batch of records for one writer, inline in one byte vector, each `hash | acc | len |
/// seq` (little endian). Its capacity is its size: a record that doesn't fit is the
/// signal to send the batch ([`fits`](Self::fits)), so the buffer never grows, except for
/// a record that doesn't fit into an empty one.
#[derive(Debug, Default)]
pub struct WorkerBatch {
    bytes: Vec<u8>,
    records: usize,
}

impl WorkerBatch {
    pub fn with_capacity(bytes: usize) -> Self {
        Self {
            bytes: Vec::with_capacity(bytes),
            records: 0,
        }
    }

    /// Whether a record with a sequence of `seq_len` bytes fits without growing the
    /// buffer; never for one longer than [`MAX_SEQ_BYTES`].
    #[inline]
    pub fn fits(&self, seq_len: usize) -> bool {
        seq_len <= MAX_SEQ_BYTES
            && self.bytes.len() + HEADER_BYTES + seq_len <= self.bytes.capacity()
    }

    /// Appends a record; grows the buffer if it doesn't [fit](Self::fits).
    /// `seq` must not be longer than [`MAX_SEQ_BYTES`].
    #[inline]
    pub fn push(&mut self, hash: u64, acc: u32, seq: &[u8]) {
        debug_assert!(seq.len() <= MAX_SEQ_BYTES);
        // one header write: each extend checks the capacity on its own
        let mut header = [0u8; HEADER_BYTES];
        header[..8].copy_from_slice(&hash.to_le_bytes());
        header[8..12].copy_from_slice(&acc.to_le_bytes());
        header[12..].copy_from_slice(&(seq.len() as u16).to_le_bytes());
        self.bytes.extend_from_slice(&header);
        self.bytes.extend_from_slice(seq);
        self.records += 1;
    }

    pub fn clear(&mut self) {
        self.bytes.clear();
        self.records = 0;
    }

    /// Bytes the records take.
    #[cfg(test)]
    pub fn byte_len(&self) -> usize {
        self.bytes.len()
    }

    #[cfg(test)]
    pub fn capacity(&self) -> usize {
        self.bytes.capacity()
    }

    #[cfg(test)]
    pub fn len(&self) -> usize {
        self.records
    }

    pub fn is_empty(&self) -> bool {
        self.records == 0
    }

    pub fn iter(&self) -> impl Iterator<Item = WorkerRecord<'_>> {
        let mut rest = self.bytes.as_slice();
        std::iter::from_fn(move || {
            let (header, tail) = rest.split_first_chunk::<HEADER_BYTES>()?;
            let hash = u64::from_le_bytes(header[..8].try_into().unwrap());
            let acc = u32::from_le_bytes(header[8..12].try_into().unwrap());
            let len = u16::from_le_bytes(header[12..].try_into().unwrap()) as usize;
            let (seq, tail) = tail.split_at(len);
            rest = tail;
            Some(WorkerRecord { hash, acc, seq })
        })
    }
}
