use std::{path::Path, sync::Arc};

use anyhow::{Context, Result};
use tracing::{debug, info, warn};

use crate::{
    config::defaults::{GZIP_RATIO_ESTIMATE, KEPT_GRAPHS_PERCENT},
    config::{RunParams, RunReport},
    dedup::ShardFile,
    input::{BpcsrFile, GRAPH_INDEX_FILE, is_gzip},
    merge::{dedup_spilled, is_corrupt_spill, spill_need},
    model::Interval,
    output::{ACCESSIONS_FILE, OutputDir, OutputSink, RunRecord, write_accessions},
    support::{count, on_pass_exit},
    traversal::{PassFilter, PassReport, Traversal, TraversalParams},
};

/// Traverses `graphs` against all `intervals` (sorted and merged) and writes the
/// deduplicated output, in `params.passes` passes over all graphs. Each pass keeps the
/// sequences of its share of the sequence hashes, so a sequence belongs to one pass only
/// and per-pass dedup is global dedup. The files are written into the staging directory of
/// the locked output directory and get their final names only once all are complete (see
/// [`OutputDir`]).
pub fn run(
    params: &RunParams,
    intervals: &[Interval],
    graphs: Arc<BpcsrFile>,
) -> Result<RunReport> {
    let outdir = OutputDir::open(&params.outdir)?;
    // a failing pass thread ends the process without returning here: the same rule, on its
    // way out
    let cleanup = outdir.cleanup();
    let _exit_hook = on_pass_exit(move |e| cleanup.after_failure(is_corrupt_spill(e)));
    match run_staged(params, intervals, graphs, outdir.staging()) {
        Ok(report) => {
            outdir.commit()?;
            Ok(report)
        }
        Err(e) => {
            // the corrupt file and its neighbours are the evidence; else free the space
            if is_corrupt_spill(&e) {
                outdir.keep();
            }
            Err(e)
        }
    }
}

/// The run itself, with every file written into `staging`.
fn run_staged(
    params: &RunParams,
    intervals: &[Interval],
    graphs: Arc<BpcsrFile>,
    staging: &Path,
) -> Result<RunReport> {
    let tmp = staging.join("tmp");

    let passes = PassPlan::new(params.passes, intervals);
    let sink = OutputSink::spawn(staging, params.zip)?;
    let traversal_params = keep_graphs_within_budget(params, passes.len(), &graphs)?;
    let mut traversal = Traversal::new(&traversal_params, graphs.clone(), &tmp, sink.sender())?;

    let Passes {
        spilled,
        spilled_passes,
        direct,
    } = run_passes(&mut traversal, intervals, passes, &graphs)?;
    let merge_budget = end_traversal(params, traversal, &spilled)?;
    write_run_files(staging, params, intervals, &graphs)?;

    let any_spilled = !spilled.is_empty();
    if any_spilled {
        info!(
            "MERGE: deduplicating the spill files of {}",
            count(spilled_passes, "pass")
        );
        dedup_spilled(
            spilled,
            params.traversal.threads,
            merge_budget,
            sink.sender(),
        )
        .context("merging the spill files")?;
    }
    let output = sink.finish()?;
    remove_dir_if_exists(&tmp)?;

    Ok(RunReport {
        intervals: intervals.len(),
        passes: passes.len(),
        spilled: any_spilled,
        direct,
        output,
    })
}

/// The passes of a run. With several passes, pass `k` of `n` keeps the sequences whose
/// hash falls into part `k`, so every sequence belongs to exactly one pass and per-pass
/// dedup is global dedup. A single pass keeps everything (no filter); without intervals
/// there is nothing to search and no pass. Each filter is made when its pass starts, so a
/// large `--passes` costs nothing up front.
#[derive(Debug, Clone, Copy)]
struct PassPlan {
    count: usize,
}

impl PassPlan {
    fn new(passes: usize, intervals: &[Interval]) -> Self {
        let count = if intervals.is_empty() {
            0
        } else {
            passes.max(1)
        };
        Self { count }
    }

    fn len(self) -> usize {
        self.count
    }

    /// The filter of pass `index`: none if there is only one pass.
    fn filter(self, index: usize) -> Option<PassFilter> {
        (self.count > 1).then_some(PassFilter {
            index,
            count: self.count,
        })
    }
}

/// The traversal parameters with memory reserved for keeping the graphs between passes:
/// only with several passes, and taken from the tables' share so the run stays within
/// `--memory`. The estimate comes from the input's size (see [`KEPT_GRAPHS_PERCENT`]); if
/// it exceeds the tables' whole share, every pass reads the input instead.
fn keep_graphs_within_budget(
    params: &RunParams,
    n_passes: usize,
    graphs: &BpcsrFile,
) -> Result<TraversalParams> {
    let mut traversal = TraversalParams {
        keep_graphs_up_to: None,
        ..params.traversal.clone()
    };
    if !params.keep_graphs || n_passes < 2 {
        return Ok(traversal);
    }
    let path = graphs.path();
    let size = std::fs::metadata(path)
        .with_context(|| format!("reading the size of {}", path.display()))?
        .len();
    let decompressed = if is_gzip(path)? {
        size * GZIP_RATIO_ESTIMATE
    } else {
        size
    };
    let reserve = (decompressed / 100 * KEPT_GRAPHS_PERCENT) as usize;
    let percent = reserve as f64 * 100.0 / params.memory as f64;
    if reserve >= traversal.table_budget {
        warn!(
            "KEEP: keeping the graphs would take ~{} MiB ({percent:.0}% of --memory), more \
             than the dedup tables' share; every pass reads the input instead",
            reserve >> 20
        );
        return Ok(traversal);
    }
    traversal.table_budget -= reserve;
    traversal.keep_graphs_up_to = Some(reserve);
    info!(
        "KEEP: ~{} MiB ({percent:.0}% of --memory) reserved to keep the graphs for passes 2 \
         to {n_passes}, taken from the dedup tables (now {} MiB); --no_keep_graphs leaves it \
         to the tables and reads the input in every pass",
        reserve >> 20,
        traversal.table_budget >> 20
    );
    Ok(traversal)
}

/// What the passes left for the end of the run.
struct Passes {
    /// spill files of all passes
    spilled: Vec<ShardFile>,
    /// passes that spilled
    spilled_passes: usize,
    /// peptides written to the output directly
    direct: u64,
}

/// Runs the passes in order, each over all `intervals`.
fn run_passes(
    traversal: &mut Traversal,
    intervals: &[Interval],
    passes: PassPlan,
    graphs: &BpcsrFile,
) -> Result<Passes> {
    let (mut spilled, mut spilled_passes, mut direct) = (Vec::new(), 0, 0);
    for idx in 0..passes.len() {
        let filter = passes.filter(idx);
        let report = traversal.run_pass(intervals, filter)?;
        if idx == 0 && report.graphs == 0 {
            warn!("the input {} holds no graphs", graphs.path().display());
        }
        log_pass(idx, passes.len(), intervals, filter, &report);
        direct += report.direct;
        if !report.spilled.is_empty() {
            spilled_passes += 1;
            spilled.extend(report.spilled);
        }
    }
    Ok(Passes {
        spilled,
        spilled_passes,
        direct,
    })
}

/// Ends the traversal: frees the dedup tables if the merge of the `spilled` passes needs
/// their memory, else leaves them to the process exit. Returns the merge's memory budget.
fn end_traversal(params: &RunParams, traversal: Traversal, spilled: &[ShardFile]) -> Result<u64> {
    let need = (!spilled.is_empty()).then(|| spill_need(spilled, params.traversal.threads));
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

/// Writes `accessions.csv`, the run record and `graphs.idx` into `dir`. Call after the
/// traversal: a streamed `.bpcsr` learns its accession names and graph offsets while it is
/// read.
fn write_run_files(
    dir: &Path,
    params: &RunParams,
    intervals: &[Interval],
    graphs: &BpcsrFile,
) -> Result<()> {
    let accessions = graphs.accessions().known();
    info!(
        "OUTPUT: {} to {ACCESSIONS_FILE}",
        count(accessions.len(), "accession")
    );
    write_accessions(dir, &accessions, params.zip)?;
    // lets `recover_metadata` tell which paths this run emitted
    RunRecord {
        limits: params.traversal.limits,
        intervals: intervals.to_vec(),
    }
    .write(dir)?;
    // lets `recover_metadata` read single graphs again later
    match graphs.graph_index()? {
        Some(index) => index.write(&dir.join(GRAPH_INDEX_FILE))?,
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
        if !report.spilled.is_empty() {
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
