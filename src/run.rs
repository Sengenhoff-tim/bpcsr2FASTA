use std::{
    path::{Path, PathBuf},
    sync::Arc,
};

use anyhow::Result;
use tracing::{debug, info, warn};

use crate::{
    config::{RunParams, RunReport},
    input::{BpcsrFile, GRAPH_INDEX_FILE},
    merge::{dedup_spilled, spill_need},
    model::Interval,
    output::{ACCESSIONS_FILE, OutputSink, RunRecord, write_accessions},
    support::count,
    traversal::{PassFilter, PassReport, Traversal},
};

/// Traverses `graphs` against all `intervals` (sorted and merged) and writes the
/// deduplicated output, in `params.passes` passes over all graphs. Each pass keeps the
/// sequences of its share of the sequence hashes, so a sequence belongs to one pass only
/// and per-pass dedup is global dedup.
pub fn run(
    params: &RunParams,
    intervals: &[Interval],
    graphs: Arc<BpcsrFile>,
) -> Result<RunReport> {
    let tmp = params.outdir.join("tmp");
    remove_dir_if_exists(&tmp)?;

    let sink = OutputSink::spawn(&params.outdir, params.zip)?;
    let mut traversal = Traversal::new(&params.traversal, graphs.clone(), &tmp, sink.sender())?;

    let passes = plan_passes(params.passes, intervals);
    let Passes { spilled, direct } = run_passes(&mut traversal, intervals, &passes, &graphs)?;
    let merge_budget = end_traversal(params, traversal, &spilled)?;
    write_run_files(params, intervals, &graphs)?;

    if !spilled.is_empty() {
        info!(
            "MERGE: deduplicating the spill files of {}",
            count(spilled.len(), "pass")
        );
        dedup_spilled(
            &spilled,
            params.traversal.threads,
            merge_budget,
            sink.sender(),
        )?;
    }
    let output = sink.finish()?;
    remove_dir_if_exists(&tmp)?;

    Ok(RunReport {
        intervals: intervals.len(),
        passes: passes.len(),
        spilled: !spilled.is_empty(),
        direct,
        output,
    })
}

/// The passes of a run: one per filter. With several passes, pass `k` of `n` keeps the
/// sequences whose hash falls into part `k`, so every sequence belongs to exactly one pass
/// and per-pass dedup is global dedup. A single pass keeps everything (no filter); without
/// intervals there is nothing to search and no pass.
fn plan_passes(passes: usize, intervals: &[Interval]) -> Vec<Option<PassFilter>> {
    match passes.max(1) {
        _ if intervals.is_empty() => Vec::new(),
        1 => vec![None],
        count => (0..count)
            .map(|index| Some(PassFilter { index, count }))
            .collect(),
    }
}

/// What the passes left for the end of the run.
struct Passes {
    /// spill directories of the passes that spilled
    spilled: Vec<PathBuf>,
    /// peptides written to the output directly
    direct: u64,
}

/// Runs the passes in order, each over all `intervals`.
fn run_passes(
    traversal: &mut Traversal,
    intervals: &[Interval],
    passes: &[Option<PassFilter>],
    graphs: &BpcsrFile,
) -> Result<Passes> {
    let (mut spilled, mut direct) = (Vec::new(), 0);
    for (idx, &filter) in passes.iter().enumerate() {
        let report = traversal.run_pass(intervals, filter)?;
        if idx == 0 && report.graphs == 0 {
            warn!("the input {} holds no graphs", graphs.path().display());
        }
        log_pass(idx, passes.len(), intervals, filter, &report);
        direct += report.direct;
        if report.spilled {
            spilled.push(traversal.pass_dir(idx));
        }
    }
    Ok(Passes { spilled, direct })
}

/// Ends the traversal: frees the dedup tables if the merge of the `spilled` passes needs
/// their memory, else leaves them to the process exit. Returns the merge's memory budget.
fn end_traversal(params: &RunParams, traversal: Traversal, spilled: &[PathBuf]) -> Result<u64> {
    let need = (!spilled.is_empty())
        .then(|| spill_need(spilled))
        .transpose()?;
    let end = params.end_of_traversal(need);
    match need {
        None => debug!("END: nothing spilled, dedup tables left to the process exit"),
        Some(need) => debug!(
            "END: the spill merge needs ~{} MiB; dedup tables {}, {} MiB left for the merge",
            need >> 20,
            if end.free_tables {
                "freed"
            } else {
                "left to the process exit"
            },
            end.dedup_budget >> 20
        ),
    }
    traversal.finish(end.free_tables);
    Ok(end.dedup_budget)
}

/// Writes `accessions.csv`, the run record and `graphs.idx`. Call after the traversal: a
/// streamed `.bpcsr` learns its accession names and graph offsets while it is read.
fn write_run_files(params: &RunParams, intervals: &[Interval], graphs: &BpcsrFile) -> Result<()> {
    let accessions = graphs.accessions().known();
    info!(
        "OUTPUT: {} to {ACCESSIONS_FILE}",
        count(accessions.len(), "accession")
    );
    write_accessions(&params.outdir, &accessions, params.zip)?;
    // lets `recover_metadata` tell which paths this run emitted
    RunRecord {
        limits: params.traversal.limits,
        intervals: intervals.to_vec(),
    }
    .write(&params.outdir)?;
    // lets `recover_metadata` read single graphs again later
    match graphs.graph_index()? {
        Some(index) => index.write(&params.outdir.join(GRAPH_INDEX_FILE))?,
        None => warn!(
            "no {GRAPH_INDEX_FILE} written: the input was not read to the end, so \
             recover_metadata can't be used on this output"
        ),
    }
    Ok(())
}

fn log_pass(
    idx: usize,
    n_passes: usize,
    intervals: &[Interval],
    filter: Option<PassFilter>,
    report: &PassReport,
) {
    let span = Interval {
        lower: intervals[0].lower,
        upper: intervals[intervals.len() - 1].upper,
    };
    let share = match filter {
        Some(f) => format!(", sequence share {}/{}", f.index + 1, f.count),
        None => String::new(),
    };
    info!(
        "PASS {}/{n_passes}: {} in {span} Da{share}, {}, {} found{}",
        idx + 1,
        count(intervals.len(), "interval"),
        count(report.graphs, "graph"),
        count(report.stats.inserted + report.stats.hits, "peptide"),
        if report.spilled {
            " (dedup tables full, part spilled to disk)"
        } else {
            ""
        }
    );
    debug!(
        "PASS {}/{n_passes}: {} new and {} duplicate peptides; {} evicted to disk ({} for the \
         heap budget), {} written to the output directly",
        idx + 1,
        report.stats.inserted,
        report.stats.hits,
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
