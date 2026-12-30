use std::{fs::File, path::Path};

use anyhow::{Context, Result, anyhow, bail, ensure};
use csv::{Reader, StringRecord};

use crate::model::{Interval, MAX_DA, WEIGHT_FACTOR};

/// The header line a query file must start with.
const HEADER: [&str; 2] = ["lower", "upper"];

/// The query intervals of a file.
#[derive(Debug)]
pub struct QueryFile {
    /// within the global bounds, cut to them
    pub intervals: Vec<Interval>,
    /// ranges wholly outside the global bounds, left out
    pub outside: usize,
}

/// Reads the query intervals of a CSV file within the global bounds `lower..=upper` (Da):
/// a range reaching beyond them is cut to them, one wholly outside them is left out (and
/// counted). The file is strict: the header `lower,upper`, then one range per line with
/// two finite masses in `0..=MAX_DA` Da, the lower not above the upper. Anything else is
/// an error naming the line, as is a file without ranges or with none within the bounds.
pub fn read_query_csv(path: &Path, lower: i64, upper: i64) -> Result<QueryFile> {
    ensure!(
        lower <= upper,
        "--lower_bound {lower} is above --upper_bound {upper}"
    );
    let file = read(path, lower, upper)
        .with_context(|| format!("reading queries from {}", path.display()))?;
    if file.intervals.is_empty() {
        bail!(
            "no query range of {} is within the global bounds {lower}..{upper} Da \
             (--lower_bound, --upper_bound): all {} are outside",
            path.display(),
            file.outside
        );
    }
    Ok(file)
}

fn read(path: &Path, lower: i64, upper: i64) -> Result<QueryFile> {
    // a header line of its own, every row as many fields as the header (not flexible)
    let mut reader = Reader::from_reader(File::open(path)?);
    let header = reader.headers()?;
    if header.is_empty() {
        bail!("the file is empty: expected the header `lower,upper` and one range per line");
    }
    if header.iter().ne(HEADER) {
        bail!(
            "expected the header `lower,upper`, found `{}`",
            header.iter().collect::<Vec<_>>().join(",")
        );
    }
    let mut file = QueryFile {
        intervals: Vec::new(),
        outside: 0,
    };
    let mut record = StringRecord::new();
    while reader.read_record(&mut record)? {
        let line = record.position().map_or(0, |p| p.line());
        let interval = parse_range(&record).with_context(|| format!("line {line}"))?;
        match interval.clip(lower * WEIGHT_FACTOR, upper * WEIGHT_FACTOR) {
            Some(clipped) => file.intervals.push(clipped),
            None => file.outside += 1,
        }
    }
    if file.intervals.is_empty() && file.outside == 0 {
        bail!("no query ranges: the file holds only its header");
    }
    Ok(file)
}

/// One `lower,upper` row in units, both masses checked.
fn parse_range(record: &StringRecord) -> Result<Interval> {
    let interval = Interval {
        lower: to_units(&record[0])?,
        upper: to_units(&record[1])?,
    };
    interval.validate()?;
    Ok(interval)
}

/// A mass in Da, as units: finite, not negative, at most `MAX_DA`.
fn to_units(field: &str) -> Result<i64> {
    let da: f64 = field
        .parse()
        .map_err(|_| anyhow!("{field:?} is not a mass in Da"))?;
    ensure!(da.is_finite(), "{field:?} is not a mass in Da");
    ensure!(da >= 0.0, "{field} Da is negative");
    ensure!(
        da <= MAX_DA as f64,
        "{field} Da is above the largest mass the units hold ({MAX_DA} Da)"
    );
    Ok((da * WEIGHT_FACTOR as f64).round() as i64)
}
