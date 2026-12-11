use anyhow::{Result, bail};
use serde::Deserialize;

/// Masses are integers in units of 1e-9 Da, as protgraph writes them with its default
/// mass factor (`--mass_dict_factor 1000000000`). Integer masses give
/// exact sums; query bounds in Da are exact up to 9 decimals.
pub const WEIGHT_FACTOR: i64 = 1_000_000_000;

#[derive(Clone, Copy, Debug, PartialEq, Eq, Deserialize)]
pub struct Interval {
    pub lower: i64,
    pub upper: i64,
}

impl Interval {
    pub fn overlaps(&self, other: &Interval) -> bool {
        self.lower <= other.upper && other.lower <= self.upper
    }

    pub fn merge_with(&mut self, other: &Interval) -> &mut Self {
        self.lower = self.lower.min(other.lower);
        self.upper = self.upper.max(other.upper);
        self
    }

    pub fn clamp(&mut self, min: i64, max: i64) -> &mut Self {
        self.lower = self.lower.clamp(min, max);
        self.upper = self.upper.clamp(min, max);
        self
    }

    pub fn validate(&self) -> Result<&Self> {
        if self.lower > self.upper {
            bail!(
                "Invalid interval: lower ({}) > upper ({})",
                self.lower,
                self.upper
            );
        }
        Ok(self)
    }
}

impl std::fmt::Display for Interval {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(
            f,
            "{}..{}",
            self.lower as f64 / WEIGHT_FACTOR as f64,
            self.upper as f64 / WEIGHT_FACTOR as f64
        )
    }
}

/// Partitions sorted, merged intervals into at most `n` contiguous groups of roughly equal
/// total width. Intervals are never cut: each goes to the group its width midpoint falls
/// into, so a group may stay empty (and is dropped) when single intervals are wide.
pub fn split_intervals(intervals: &[Interval], n: usize) -> Vec<Vec<Interval>> {
    let n = n.max(1) as i128;
    let width = |iv: &Interval| (iv.upper - iv.lower) as i128 + 1;
    let total: i128 = intervals.iter().map(width).sum();

    let mut groups: Vec<Vec<Interval>> = Vec::new();
    let mut last = None;
    let mut before = 0i128;
    for iv in intervals {
        // midpoint of the interval on the cumulative width axis, doubled to stay integral
        let mid2 = 2 * before + width(iv);
        let group = (mid2 * n / (2 * total)).min(n - 1);
        if last != Some(group) {
            groups.push(Vec::new());
            last = Some(group);
        }
        groups.last_mut().expect("pushed above").push(*iv);
        before += width(iv);
    }
    groups
}

pub trait IntervalVecExt {
    fn merge_and_sort(self) -> Result<Box<[Interval]>>;
}

impl IntervalVecExt for Vec<Interval> {
    /// Sorts intervals and merges all overlapping intervals.
    fn merge_and_sort(mut self) -> Result<Box<[Interval]>> {
        if self.is_empty() {
            return Ok(Box::new([]));
        }

        self.sort_by_key(|i| i.lower);

        let mut result = Vec::new();
        let mut current = self[0];

        for interval in self.into_iter().skip(1) {
            if current.overlaps(&interval) {
                current.merge_with(&interval);
            } else {
                result.push(current);
                current = interval;
            }
        }

        result.push(current);

        Ok(result.into_boxed_slice())
    }
}
