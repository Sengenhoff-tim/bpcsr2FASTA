//! The bucketed table itself (see the module docs), its geometry ([`TableConfig`]) and
//! counters ([`TableStats`]).

use std::mem;

use anyhow::Result;

use super::{AccBytes, Entry, SeqBytes, table_entry::contains_acc};
use crate::{config::defaults::FIXED_SHARE_PERCENT, model::encode_acc, support::huge_page_slice};

pub struct DedupTable {
    cfg: TableConfig,
    /// 16 bits of each entry's hash, compared before the sequence
    tags: Box<[u16]>,
    entries: Box<[Entry]>,
    counts: Box<[u8]>,
    evicted: Box<[bool]>,
    /// buckets that became non-empty since the last drain (may contain repeats)
    touched: Vec<u32>,
    heap: usize,
    cursor: usize,
    stats: TableStats,
}

impl DedupTable {
    pub fn new(cfg: TableConfig) -> Self {
        assert!(cfg.bucket_size >= 1 && cfg.bucket_size <= u8::MAX as usize);
        assert!(cfg.n_buckets >= 1);
        let slots = cfg.n_buckets * cfg.bucket_size;
        Self {
            cfg,
            // the two large arrays, accessed at random (see `huge_page_slice`)
            tags: huge_page_slice(slots, || 0),
            entries: huge_page_slice(slots, Entry::default),
            counts: vec![0; cfg.n_buckets].into_boxed_slice(),
            evicted: vec![false; cfg.n_buckets].into_boxed_slice(),
            touched: Vec::new(),
            heap: 0,
            cursor: 0,
            stats: TableStats::default(),
        }
    }

    #[cfg(test)]
    pub fn config(&self) -> TableConfig {
        self.cfg
    }

    pub fn stats(&self) -> TableStats {
        self.stats
    }

    pub fn heap_bytes(&self) -> usize {
        self.heap
    }

    /// Bucket of a hash: the top bits, scaled to the bucket count (any count, no modulo).
    #[inline]
    fn bucket(&self, hash: u64) -> usize {
        ((hash as u128 * self.cfg.n_buckets as u128) >> 64) as usize
    }

    /// Tag of a hash. The writer is chosen by the low bits (`hash % n_writers`) and the
    /// bucket by the top bits, so the tag uses bits 16..32, independent of both.
    #[inline]
    fn tag(hash: u64) -> u16 {
        (hash >> 16) as u16
    }

    /// Slot a new sequence replaces in its full bucket: bits 8..16 of its hash, independent
    /// of writer, bucket and tag. As good as LRU for unordered input, and needs no state.
    #[inline]
    fn victim(&self, hash: u64) -> usize {
        (hash >> 8) as u8 as usize % self.cfg.bucket_size
    }

    /// Adds the mapping `seq → acc` (a no-op if it exists). Evicted entries are handed to
    /// `evict` together with their bucket index.
    pub fn insert<F>(&mut self, hash: u64, seq: &[u8], acc: u32, evict: &mut F) -> Result<()>
    where
        F: FnMut(usize, Entry) -> Result<()>,
    {
        let acc = &encode_acc(acc);
        let b = self.bucket(hash);
        let tag = Self::tag(hash);

        match self.find(b, tag, seq) {
            Some(i) => self.add_acc(b, i, acc),
            None if (self.counts[b] as usize) < self.cfg.bucket_size => {
                self.insert_new(b, tag, seq, acc)
            }
            None => self.replace(b, self.victim(hash), tag, seq, acc, evict)?,
        }
        self.enforce_heap_budget(evict)
    }

    /// Position of `seq` within bucket `b`.
    #[inline]
    fn find(&self, b: usize, tag: u16, seq: &[u8]) -> Option<usize> {
        let base = b * self.cfg.bucket_size;
        (0..self.counts[b] as usize)
            .find(|&i| self.tags[base + i] == tag && self.entries[base + i].seq.as_slice() == seq)
    }

    /// Hit: records `acc` if new.
    fn add_acc(&mut self, b: usize, i: usize, acc: &[u8]) {
        let entry = &mut self.entries[b * self.cfg.bucket_size + i];
        if !contains_acc(&entry.accs, acc) {
            let before = entry.heap_bytes();
            entry.accs.extend_from_slice(acc);
            self.heap += entry.heap_bytes() - before;
        }
        self.stats.hits += 1;
    }

    fn new_entry(seq: &[u8], acc: &[u8]) -> Entry {
        Entry {
            seq: SeqBytes::from_slice(seq),
            accs: AccBytes::from_slice(acc),
        }
    }

    /// New sequence in the next free slot of bucket `b`.
    fn insert_new(&mut self, b: usize, tag: u16, seq: &[u8], acc: &[u8]) {
        let n = self.counts[b] as usize;
        let slot = b * self.cfg.bucket_size + n;
        self.tags[slot] = tag;
        self.entries[slot] = Self::new_entry(seq, acc);
        self.heap += self.entries[slot].heap_bytes();
        if n == 0 {
            self.touched.push(b as u32);
        }
        self.counts[b] += 1;
        self.stats.inserted += 1;
    }

    /// New sequence in place of entry `i` of the full bucket `b`, which is evicted.
    fn replace<F>(
        &mut self,
        b: usize,
        i: usize,
        tag: u16,
        seq: &[u8],
        acc: &[u8],
        evict: &mut F,
    ) -> Result<()>
    where
        F: FnMut(usize, Entry) -> Result<()>,
    {
        let slot = b * self.cfg.bucket_size + i;
        let new = Self::new_entry(seq, acc);
        self.heap += new.heap_bytes();
        let old = mem::replace(&mut self.entries[slot], new);
        self.tags[slot] = tag;
        self.heap -= old.heap_bytes();
        self.evicted[b] = true;
        self.stats.inserted += 1;
        self.stats.evicted += 1;
        evict(b, old)
    }

    /// Removes entry `i` of bucket `b` for the heap budget: the bucket's last entry fills
    /// the gap. Marks the bucket and hands the entry to `evict`.
    fn evict_for_heap<F>(&mut self, b: usize, i: usize, evict: &mut F) -> Result<()>
    where
        F: FnMut(usize, Entry) -> Result<()>,
    {
        let base = b * self.cfg.bucket_size;
        let (slot, last) = (base + i, base + self.counts[b] as usize - 1);
        self.entries.swap(slot, last);
        self.tags.swap(slot, last);
        let entry = mem::take(&mut self.entries[last]);
        self.heap -= entry.heap_bytes();
        self.counts[b] -= 1;
        self.evicted[b] = true;
        self.stats.evicted += 1;
        self.stats.evicted_heap += 1;
        evict(b, entry)
    }

    /// Evicts entries with heap storage, bucket by bucket, until the heap fits the budget.
    fn enforce_heap_budget<F>(&mut self, evict: &mut F) -> Result<()>
    where
        F: FnMut(usize, Entry) -> Result<()>,
    {
        while self.heap > self.cfg.heap_budget {
            let b = self.cursor;
            let base = b * self.cfg.bucket_size;
            match (0..self.counts[b] as usize)
                .rev()
                .find(|&i| self.entries[base + i].heap_bytes() > 0)
            {
                Some(i) => self.evict_for_heap(b, i, evict)?,
                None => self.cursor = (self.cursor + 1) % self.cfg.n_buckets,
            }
        }
        Ok(())
    }

    /// Empties the table. `out` receives every entry with its bucket index and whether its
    /// bucket evicted since the last drain: entries of such buckets may have copies outside
    /// the table, all others are complete.
    pub fn drain<F>(&mut self, mut out: F) -> Result<()>
    where
        F: FnMut(usize, Entry, bool) -> Result<()>,
    {
        let k = self.cfg.bucket_size;
        for b in mem::take(&mut self.touched) {
            let b = b as usize;
            let base = b * k;
            let evicted = self.evicted[b];
            for slot in base..base + self.counts[b] as usize {
                out(b, mem::take(&mut self.entries[slot]), evicted)?;
            }
            self.counts[b] = 0;
            self.evicted[b] = false;
        }
        self.heap = 0;
        self.cursor = 0;
        Ok(())
    }
}

/// Table geometry derived from a memory budget.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct TableConfig {
    pub n_buckets: usize,
    pub bucket_size: usize,
    pub heap_budget: usize,
}

impl TableConfig {
    /// Memory of one slot: 16-bit tag plus entry.
    pub const SLOT_BYTES: usize = size_of::<u16>() + size_of::<Entry>();

    /// Memory of one bucket besides its slots: its entry count, its eviction flag and its
    /// place in the list of buckets to drain. That list grows by doubling, so it is counted
    /// at twice an entry per bucket. It can outgrow even that only by repeats, which take
    /// a heap eviction that empties a bucket (production has none).
    pub const BUCKET_BYTES: usize = size_of::<u8>() + size_of::<bool>() + 2 * size_of::<u32>();

    /// Derives the bucket count from a memory budget: [`FIXED_SHARE_PERCENT`] for the
    /// buckets (slots and per-bucket state), the remainder for heap overflow.
    pub fn from_budget(budget: usize, bucket_size: usize) -> Self {
        let bucket_size = bucket_size.clamp(1, u8::MAX as usize);
        let fixed = budget / 100 * FIXED_SHARE_PERCENT;
        Self {
            n_buckets: (fixed / Self::bytes_per_bucket(bucket_size)).max(1),
            bucket_size,
            heap_budget: budget - fixed,
        }
    }

    fn bytes_per_bucket(bucket_size: usize) -> usize {
        bucket_size * Self::SLOT_BYTES + Self::BUCKET_BYTES
    }

    /// Memory of the buckets: the slot arrays and the per-bucket state.
    pub fn fixed_bytes(&self) -> usize {
        self.n_buckets * Self::bytes_per_bucket(self.bucket_size)
    }
}

/// Insert, hit and eviction counts of a table.
#[derive(Debug, Default, Clone, Copy, PartialEq, Eq)]
pub struct TableStats {
    pub inserted: u64,
    pub hits: u64,
    /// all evictions
    pub evicted: u64,
    /// evictions for the heap budget (part of `evicted`); the rest replaced an entry of a
    /// full bucket
    pub evicted_heap: u64,
}

impl TableStats {
    /// Adds `other` field by field.
    pub fn add(&mut self, other: TableStats) {
        self.inserted += other.inserted;
        self.hits += other.hits;
        self.evicted += other.evicted;
        self.evicted_heap += other.evicted_heap;
    }

    /// The counts since `before`.
    pub fn since(&self, before: TableStats) -> TableStats {
        TableStats {
            inserted: self.inserted - before.inserted,
            hits: self.hits - before.hits,
            evicted: self.evicted - before.evicted,
            evicted_heap: self.evicted_heap - before.evicted_heap,
        }
    }
}
