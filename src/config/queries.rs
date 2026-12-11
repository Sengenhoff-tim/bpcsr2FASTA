use std::{fs::File, path::PathBuf};

use anyhow::{Context, Result, ensure};
use csv::Reader;
use serde::Deserialize;

use crate::model::{Interval, WEIGHT_FACTOR};

#[derive(Deserialize)]
struct RawInterval {
    lower: f64,
    upper: f64,
}

/// Reads the query intervals (`lower,upper` in Da, with a header line), clamped to the
/// global bounds `lower..upper` (Da).
pub fn read_query_csv(path: &PathBuf, lower: i64, upper: i64) -> Result<Vec<Interval>> {
    ensure!(
        lower <= upper,
        "--lower_bound {lower} is above --upper_bound {upper}"
    );
    read(path, lower, upper).with_context(|| format!("reading queries from {}", path.display()))
}

fn read(path: &PathBuf, lower: i64, upper: i64) -> Result<Vec<Interval>> {
    let file = File::open(path)?;
    let mut reader = Reader::from_reader(file);

    let intervals: Vec<Interval> = reader
        .deserialize()
        .map(|result| {
            let raw: RawInterval = result?;

            let mut interval = Interval {
                lower: (raw.lower * WEIGHT_FACTOR as f64).round() as i64,
                upper: (raw.upper * WEIGHT_FACTOR as f64).round() as i64,
            };

            interval.clamp(lower * WEIGHT_FACTOR, upper * WEIGHT_FACTOR);

            interval.validate()?;

            Ok(interval)
        })
        .collect::<Result<Vec<_>>>()?;

    Ok(intervals)
}
