use std::{path::Path, sync::Arc};

use anyhow::Result;
use tracing::{debug, info, warn};

use super::{RunParams, RunReport};
use crate::{
    deduplicate_output::{OutputSink, RunRecord, dedup_spilled, spill_need, write_accessions},
    process_graphs::{
        PassReport, ProcessPipeline,
        io::GraphSource,
        utilities::{Interval, split_intervals},
    },
    shared::GRAPH_INDEX_FILE,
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
    let tmp = params.outdir.join("tmp");
    remove_dir_if_exists(&tmp)?;

    let sink = OutputSink::spawn(&params.outdir, params.zip)?;
    let mut pipeline = ProcessPipeline::new(&params.process, graphs.clone(), &tmp, sink.sender())?;

    let groups = split_intervals(intervals, params.passes);
    let mut spilled = Vec::new();
    for (idx, group) in groups.iter().enumerate() {
        let report = pipeline.run_pass(group)?;
        log_pass(idx, groups.len(), group, &report);
        if report.spilled {
            spilled.push(pipeline.pass_dir(idx));
        }
    }
    let need = (!spilled.is_empty())
        .then(|| spill_need(&spilled))
        .transpose()?;
    let end = params.end_of_traversal(need);
    debug!(
        "END of traversal: shard dedup needs ~{} MiB, {} the dedup tables, {} MiB for the shard dedup",
        need.unwrap_or(0) >> 20,
        if end.free_tables {
            "freeing"
        } else {
            "leaking"
        },
        end.dedup_budget >> 20
    );
    pipeline.finish(end.free_tables);
    // after the traversal: a streamed .bpcsr learns the names while it is read
    let accessions = graphs.accessions().known();
    info!("{} accessions", accessions.len());
    write_accessions(&params.outdir, &accessions, params.zip)?;
    // lets `recover_metadata` tell which paths this run emitted
    RunRecord {
        max_vars: params.process.max_vars.into(),
        max_ptms: params.process.max_ptms.into(),
        max_missed_cleavages: params.process.max_cleavages.into(),
        intervals: intervals.to_vec(),
    }
    .write(&params.outdir)?;
    // lets `recover_metadata` read single graphs again later
    match graphs.graph_index()? {
        Some(index) => index.write(&params.outdir.join(GRAPH_INDEX_FILE))?,
        None => warn!("no graph index: the graphs were not read to the end"),
    }

    if !spilled.is_empty() {
        info!("DEDUP of {} spilled passes", spilled.len());
        dedup_spilled(
            &spilled,
            params.process.threads,
            end.dedup_budget,
            sink.sender(),
        )?;
    }
    let output = sink.finish()?;
    remove_dir_if_exists(&tmp)?;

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
        "PASS {}/{n_passes} over {} intervals ({span} Da): {} graphs, {} matching paths{}",
        idx + 1,
        group.len(),
        report.graphs,
        report.stats.inserted + report.stats.hits,
        if report.spilled {
            ", partly spilled to disk"
        } else {
            ""
        }
    );
    debug!(
        "PASS {}/{n_passes} dedup tables: {} unique in memory, {} evicted ({} for the heap budget), {} written directly",
        idx + 1,
        report.stats.inserted,
        report.stats.evicted,
        report.stats.evicted_heap,
        report.direct,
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
