use anyhow::{Result, bail};
use serde::Deserialize;

/// Masses are integers in units of 1e-9 Da, as protgraph writes them with its default
/// mass factor (`--mass_dict_factor 1000000000`). Integer masses give
/// exact sums; query bounds in Da are exact up to 9 decimals.
pub const WEIGHT_FACTOR: i64 = 1_000_000_000;
/// The largest mass in Da that the units hold: 9,223,372,036 Da. Query ranges and the
/// global bounds are refused above it, so converting them to units can't overflow.
pub const MAX_DA: i64 = i64::MAX / WEIGHT_FACTOR;

#[derive(Clone, Copy, Debug, PartialEq, Eq, Deserialize)]
pub struct Interval {
    pub lower: i64,
    pub upper: i64,
}

impl Interval {
    pub fn overlaps(&self, other: &Interval) -> bool {
        self.lower <= other.upper && other.lower <= self.upper
    }

    /// Widens `self` to cover `other` as well.
    pub fn merge_with(&mut self, other: &Interval) {
        self.lower = self.lower.min(other.lower);
        self.upper = self.upper.max(other.upper);
    }

    /// The part of `self` within `min..=max` (inclusive), `None` if they don't overlap.
    pub fn clip(&self, min: i64, max: i64) -> Option<Interval> {
        let clipped = Interval {
            lower: self.lower.max(min),
            upper: self.upper.min(max),
        };
        (clipped.lower <= clipped.upper).then_some(clipped)
    }

    /// Fails if the interval is empty (lower bound above upper bound).
    pub fn validate(&self) -> Result<()> {
        if self.lower > self.upper {
            bail!("empty interval {self} Da: lower bound above upper bound");
        }
        Ok(())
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

/// Sorts `intervals` and merges overlapping ones: the result is sorted and disjoint.
pub fn merge_intervals(mut intervals: Vec<Interval>) -> Box<[Interval]> {
    intervals.sort_by_key(|iv| iv.lower);
    let mut merged: Vec<Interval> = Vec::with_capacity(intervals.len());
    for iv in intervals {
        match merged.last_mut() {
            Some(last) if last.overlaps(&iv) => last.merge_with(&iv),
            _ => merged.push(iv),
        }
    }
    merged.into_boxed_slice()
}
