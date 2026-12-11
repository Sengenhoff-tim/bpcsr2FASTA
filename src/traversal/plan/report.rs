use crate::dedup::{PartitionReport, TableStats};

/// Outcome of one pass, summed over all writers.
#[derive(Debug, Default, Clone, Copy)]
pub struct PassReport {
    /// graphs read
    pub graphs: usize,
    /// whether shard files were written for this pass
    pub spilled: bool,
    /// peptides written directly to the output
    pub direct: u64,
    pub stats: TableStats,
}

impl PassReport {
    pub(crate) fn add(&mut self, writer: PartitionReport) {
        self.spilled |= writer.spilled;
        self.direct += writer.direct;
        self.stats.add(writer.stats);
    }
}
