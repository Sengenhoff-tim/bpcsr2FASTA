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

/// Reads the query intervals (`lower,upper` in Da, with a header line), clamped to the
/// global bounds `lower..upper` (Da).
pub fn read_query_csv(path: &Path, lower: i64, upper: i64) -> Result<Vec<Interval>> {
    ensure!(
        lower <= upper,
        "--lower_bound {lower} is above --upper_bound {upper}"
    );
    read(path, lower, upper).with_context(|| format!("reading queries from {}", path.display()))
}

fn read(path: &Path, lower: i64, upper: i64) -> Result<Vec<Interval>> {
    let to_units = |da: f64| (da * WEIGHT_FACTOR as f64).round() as i64;
    Reader::from_reader(File::open(path)?)
        .deserialize()
        .map(|row| {
            let raw: RawInterval = row?;
            let mut interval = Interval {
                lower: to_units(raw.lower),
                upper: to_units(raw.upper),
            };
            interval.clamp(lower * WEIGHT_FACTOR, upper * WEIGHT_FACTOR);
            interval.validate()?;
            Ok(interval)
        })
        .collect()
}
