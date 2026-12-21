//! `run_params.txt`: the limits and merged query intervals of a run, so `recover_metadata`
//! can tell which paths the run emitted without being given them again.
//!
//! ```text
//! # comment
//! max_variants=3
//! max_ptms=3
//! max_missed_cleavages=30
//! interval=500000000000,500002000000     one line per merged interval, 1e-9 Da
//! ```
//! The intervals are stored in the run's integer unit: decimal Da would round-trip through
//! `f64` and could move a bound by one unit, flipping `EMITTED` right at a boundary.

use std::{
    fs,
    io::{BufWriter, Write},
    path::Path,
};

use anyhow::{Context, Result, bail, ensure};

use crate::{graph::PathLimits, model::Interval};

/// Name of the run record in the output directory.
pub const RUN_RECORD_FILE: &str = "run_params.txt";

/// What decides whether a path is emitted.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct RunRecord {
    pub limits: PathLimits,
    /// sorted and merged
    pub intervals: Vec<Interval>,
}

impl RunRecord {
    pub fn write(&self, outdir: &Path) -> Result<()> {
        let path = outdir.join(RUN_RECORD_FILE);
        self.write_to(&path)
            .with_context(|| format!("writing {}", path.display()))
    }

    fn write_to(&self, path: &Path) -> Result<()> {
        let file = fs::File::create(path)?;
        let mut w = BufWriter::new(file);
        writeln!(
            w,
            "# bpcsr_to_fasta run parameters for recover_metadata; masses in 1e-9 Da"
        )?;
        let limits = &self.limits;
        writeln!(w, "max_variants={}", limits.variants)?;
        writeln!(w, "max_ptms={}", limits.ptms)?;
        writeln!(w, "max_missed_cleavages={}", limits.missed_cleavages)?;
        for iv in &self.intervals {
            writeln!(w, "interval={},{}", iv.lower, iv.upper)?;
        }
        w.flush()?;
        Ok(())
    }

    /// The record of the run in `outdir`, `None` if it wrote none (older runs).
    pub fn read(outdir: &Path) -> Result<Option<Self>> {
        let path = outdir.join(RUN_RECORD_FILE);
        let text = match fs::read_to_string(&path) {
            Ok(text) => text,
            Err(e) if e.kind() == std::io::ErrorKind::NotFound => return Ok(None),
            Err(e) => return Err(e).with_context(|| format!("reading {}", path.display())),
        };
        Self::parse(&text)
            .with_context(|| format!("parsing {}", path.display()))
            .map(Some)
    }

    fn parse(text: &str) -> Result<Self> {
        let (mut variants, mut ptms, mut cleavages) = (None, None, None);
        let mut intervals = Vec::new();
        for line in text.lines().map(str::trim) {
            if line.is_empty() || line.starts_with('#') {
                continue;
            }
            let Some((key, value)) = line.split_once('=') else {
                bail!("line without '=': {line:?}");
            };
            let number = |v: &str| v.trim().parse::<u16>().with_context(|| format!("{line:?}"));
            match key.trim() {
                "max_variants" => variants = Some(number(value)?),
                "max_ptms" => ptms = Some(number(value)?),
                "max_missed_cleavages" => cleavages = Some(number(value)?),
                "interval" => {
                    let bound =
                        |v: &str| v.trim().parse::<i64>().with_context(|| format!("{line:?}"));
                    let Some((lower, upper)) = value.split_once(',') else {
                        bail!("interval without ',': {line:?}");
                    };
                    let iv = Interval {
                        lower: bound(lower)?,
                        upper: bound(upper)?,
                    };
                    ensure!(iv.lower <= iv.upper, "empty interval: {line:?}");
                    intervals.push(iv);
                }
                other => bail!("unknown key {other:?}"),
            }
        }
        ensure!(
            intervals.windows(2).all(|w| w[0].upper < w[1].lower),
            "intervals not sorted and merged"
        );
        Ok(Self {
            limits: PathLimits {
                variants: variants.context("max_variants missing")?,
                ptms: ptms.context("max_ptms missing")?,
                missed_cleavages: cleavages.context("max_missed_cleavages missing")?,
            },
            intervals,
        })
    }
}
