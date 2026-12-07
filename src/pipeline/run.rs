use std::{path::Path, sync::Arc};

use anyhow::Result;
use tracing::info;

use super::{RunParams, RunReport};
use crate::{
    deduplicate_output::{OutputSink, dedup_spilled, write_accessions},
    process_graphs::{
        PassReport, ProcessPipeline,
        io::GraphSource,
        utilities::{Interval, split_intervals},
    },
    shared::acc_width,
};

/// Traverses `graphs` against all `intervals` (sorted and merged) and writes the
/// deduplicated output. The intervals are split into up to `params.passes` groups of
/// roughly equal width, each traversed in its own pass over all graphs.
///
/// Groups are disjoint and a peptide's weight follows from its sequence, so a sequence
/// never occurs in two passes and per-pass dedup is global dedup.
pub fn run(
    params: &RunParams,
    intervals: &[Interval],
    graphs: Arc<dyn GraphSource>,
) -> Result<RunReport> {
    let w = acc_width(graphs.accessions().len());
    info!(
        "{} accessions, ids stored with {} bytes",
        graphs.accessions().len(),
        w
    );
    write_accessions(&params.outdir, graphs.accessions(), params.zip)?;

    let tmp = params.outdir.join("tmp");
    remove_dir_if_exists(&tmp)?;

    let sink = OutputSink::spawn(&params.outdir, params.zip, w)?;
    let mut pipeline = ProcessPipeline::new(&params.process, graphs, &tmp, sink.sender(), w)?;

    let groups = split_intervals(intervals, params.passes);
    let mut spilled = Vec::new();
    for (idx, group) in groups.iter().enumerate() {
        let report = pipeline.run_pass(idx, group)?;
        log_pass(idx, groups.len(), group, &report);
        if report.spilled {
            spilled.push(pipeline.pass_dir(idx));
        }
    }
    // frees the dedup tables before the shard dedup and releases the output sender
    drop(pipeline);

    if !spilled.is_empty() {
        info!("DEDUP of {} spilled passes", spilled.len());
        dedup_spilled(
            &spilled,
            params.process.threads,
            params.dedup_budget,
            w,
            sink.sender(),
        )?;
    }
    let output = sink.finish()?;
    remove_dir_if_exists(&tmp)?;

    info!(
        "OUTPUT {} peptides, {} accession entries",
        output.peptides, output.accessions
    );
    Ok(RunReport {
        intervals: intervals.len(),
        passes: groups.len(),
        spilled: !spilled.is_empty(),
        output,
    })
}

fn log_pass(idx: usize, n_passes: usize, group: &[Interval], report: &PassReport) {
    let span = Interval {
        lower: group[0].lower,
        upper: group[group.len() - 1].upper,
    };
    info!(
        "PASS {}/{n_passes} over {} intervals ({span} Da): {} paths, {} unique in memory, {} evicted ({} for the heap budget), {} written directly{}",
        idx + 1,
        group.len(),
        report.stats.inserted + report.stats.hits,
        report.stats.inserted,
        report.stats.evicted,
        report.stats.evicted_heap,
        report.direct,
        if report.spilled { ", spilled" } else { "" }
    );
}

/// Removes `dir` if it exists.
fn remove_dir_if_exists(dir: &Path) -> Result<()> {
    match std::fs::remove_dir_all(dir) {
        Ok(()) => Ok(()),
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => Ok(()),
        Err(e) => Err(e.into()),
    }
}
