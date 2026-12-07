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
