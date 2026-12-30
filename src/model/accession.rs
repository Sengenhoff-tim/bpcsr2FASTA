//! Accession ids are `u32`, stored as 4 little-endian bytes. Lists of ids are plain byte
//! slices of `n * ACC_BYTES` bytes and are used unchanged in memory, in shard files and
//! in the metadata output.

/// Bytes per stored accession id.
pub const ACC_BYTES: usize = 4;

/// Stored bytes of `id`.
#[inline]
pub fn encode_acc(id: u32) -> [u8; ACC_BYTES] {
    id.to_le_bytes()
}

/// Decodes a list of stored ids.
pub fn decode_accs(bytes: &[u8]) -> impl Iterator<Item = u32> + '_ {
    bytes
        .as_chunks::<ACC_BYTES>()
        .0
        .iter()
        .map(|&c| u32::from_le_bytes(c))
}

/// Sorts a list of stored ids and removes repeats, in place. `ids` is scratch space.
pub fn dedup_accs(accs: &mut Vec<u8>, ids: &mut Vec<u32>) {
    ids.clear();
    ids.extend(decode_accs(accs));
    ids.sort_unstable();
    ids.dedup();
    accs.clear();
    for &id in ids.iter() {
        accs.extend_from_slice(&encode_acc(id));
    }
}
