use std::{fs::File, path::Path};

use anyhow::{Context, Result, ensure};
use csv::Reader;
use serde::Deserialize;

use crate::model::{Interval, WEIGHT_FACTOR};

#[derive(Deserialize)]
struct RawInterval {
    lower: f64,
    upper: f64,
}

/// The query intervals of a file.
#[derive(Debug)]
pub struct QueryFile {
    /// within the global bounds, cut to them
    pub intervals: Vec<Interval>,
    /// ranges wholly outside the global bounds, left out
    pub outside: usize,
}

/// Reads the query intervals (`lower,upper` in Da, with a header line) within the global
/// bounds `lower..=upper` (Da): a range reaching beyond them is cut to them, one wholly
/// outside them is left out (and counted). A range with its lower bound above its upper
/// bound is an error.
pub fn read_query_csv(path: &Path, lower: i64, upper: i64) -> Result<QueryFile> {
    ensure!(
        lower <= upper,
        "--lower_bound {lower} is above --upper_bound {upper}"
    );
    read(path, lower, upper).with_context(|| format!("reading queries from {}", path.display()))
}

fn read(path: &Path, lower: i64, upper: i64) -> Result<QueryFile> {
    let to_units = |da: f64| (da * WEIGHT_FACTOR as f64).round() as i64;
    let mut file = QueryFile {
        intervals: Vec::new(),
        outside: 0,
    };
    for row in Reader::from_reader(File::open(path)?).deserialize() {
        let raw: RawInterval = row?;
        let interval = Interval {
            lower: to_units(raw.lower),
            upper: to_units(raw.upper),
        };
        interval.validate()?;
        match interval.clip(lower * WEIGHT_FACTOR, upper * WEIGHT_FACTOR) {
            Some(clipped) => file.intervals.push(clipped),
            None => file.outside += 1,
        }
    }
    Ok(file)
}
