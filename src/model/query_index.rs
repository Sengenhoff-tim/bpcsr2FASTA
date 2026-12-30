//! The query intervals of a pass with a mass index, so the overlap check of a node finds
//! its first candidate query by one table read instead of a binary search.

use super::{Interval, WEIGHT_FACTOR};

/// Most index entries; wider buckets beyond that. 64k entries (256 KiB) cover queries up
/// to 65 kDa at 1 Da per bucket, well past any peptide bound in use.
const MAX_BUCKETS: i64 = 1 << 16;

/// Sorted, merged query intervals plus `first[b]`: the index of the first query whose
/// upper bound is at least `b * bucket`. A lookup for mass `m` starts at
/// `first[m / bucket]`: every query before it ends below `m`.
///
/// Why: with the production query file (14k narrow merged ranges) the binary search over
/// the queries was 33% of the workers' time. At 1 Da per bucket the index has ~10k
/// entries (fits in cache) and leaves ~3 queries per bucket to step over.
#[derive(Debug, Clone)]
pub struct QueryIndex {
    intervals: Box<[Interval]>,
    first: Box<[u32]>,
    bucket: i64,
}

impl QueryIndex {
    /// `intervals` must be sorted and disjoint (as produced by [`merge_intervals`](super::merge_intervals)).
    pub fn new(intervals: Box<[Interval]>) -> Self {
        let max_upper = intervals.last().map_or(0, |iv| iv.upper.max(0));
        let bucket = WEIGHT_FACTOR.max(max_upper / MAX_BUCKETS + 1);
        Self::with_bucket(intervals, bucket)
    }

    /// Same with an explicit bucket width (1e-9 Da).
    pub fn with_bucket(intervals: Box<[Interval]>, bucket: i64) -> Self {
        assert!(bucket > 0);
        debug_assert!(intervals.windows(2).all(|w| w[0].upper < w[1].lower));
        assert!(
            intervals.len() < u32::MAX as usize,
            "too many query intervals"
        );
        let max_upper = intervals.last().map_or(0, |iv| iv.upper.max(0));
        // one bucket past the last query, so the clamp below lands on "after all queries"
        let n_buckets = (max_upper / bucket) as usize + 2;
        let mut first = Vec::with_capacity(n_buckets);
        let mut i = 0;
        for b in 0..n_buckets as i64 {
            while i < intervals.len() && intervals[i].upper < b * bucket {
                i += 1;
            }
            first.push(i as u32);
        }
        Self {
            intervals,
            first: first.into_boxed_slice(),
            bucket,
        }
    }

    pub fn intervals(&self) -> &[Interval] {
        &self.intervals
    }

    /// Index of a query at or before the first query ending at or above `mass`.
    #[inline]
    pub fn start(&self, mass: i64) -> usize {
        if mass <= 0 {
            return 0;
        }
        let b = ((mass / self.bucket) as usize).min(self.first.len() - 1);
        self.first[b] as usize
    }
}
