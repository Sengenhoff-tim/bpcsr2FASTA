//! Packed edge, one word:
//! `target offset (bits 32..64) | ptms (bits 9..17) | variants (bits 1..9) | cleaved (bit 0)`.
//!
//! Counts are capped at [`COUNT_CAP`]: a stored cap means "more than any allowed
//! `--max_variants` / `--max_ptms`", so such edges are always pruned, exactly like with their real
//! count.

use anyhow::{Result, bail};

/// Bits per count. 8 bits fit both counts beside a 32-bit target and the cleaved flag in one
/// word; real graphs need far less (production: VC ≤ 3).
const COUNT_BITS: u32 = 8;
const COUNT_MASK: u64 = (1 << COUNT_BITS) - 1;
/// Bit 0 is the cleaved flag, the counts follow.
const VARIANTS_SHIFT: u32 = 1;
const PTMS_SHIFT: u32 = VARIANTS_SHIFT + COUNT_BITS;
/// The target takes the upper half of the word.
const TARGET_SHIFT: u32 = 32;
/// Edge targets are stored with 32 bits (32 GiB of arena per graph).
pub const MAX_OFFSET: usize = u32::MAX as usize;
/// Counts of this value or more are stored as this value.
pub const COUNT_CAP: u8 = COUNT_MASK as u8;
/// Largest `--max_variants` the edge format supports exactly: one below the cap.
pub const MAX_VARIANTS: u16 = COUNT_CAP as u16 - 1;
/// Largest `--max_ptms` the edge format supports exactly: one below the cap.
pub const MAX_PTMS: u16 = COUNT_CAP as u16 - 1;

/// Edge as stored in a node block. The target is the word offset of the target block.
#[derive(Clone, Copy, Debug)]
pub struct Edge(pub(super) u64);

impl Edge {
    #[inline]
    pub fn target(self) -> u32 {
        (self.0 >> TARGET_SHIFT) as u32
    }

    /// Variant count (`VC`), capped at [`COUNT_CAP`].
    #[inline]
    pub fn variants(self) -> u16 {
        ((self.0 >> VARIANTS_SHIFT) & COUNT_MASK) as u16
    }

    /// Variable modifications (`VARMOD` in `QU`), capped at [`COUNT_CAP`].
    #[inline]
    pub fn ptms(self) -> u16 {
        ((self.0 >> PTMS_SHIFT) & COUNT_MASK) as u16
    }

    /// Whether the edge is a missed cleavage (`CL`).
    #[inline]
    pub fn cleaved(self) -> bool {
        self.0 & 1 != 0
    }
}

/// Edge as handed to [`ProteinGraph::build`](crate::graph::ProteinGraph::build). The target is a node index.
#[derive(Clone, Copy, Debug)]
pub struct RawEdge {
    pub target: u32,
    pub variants: u8,
    pub ptms: u8,
    pub cleaved: bool,
}

impl RawEdge {
    /// Packs the edge, resolving the target node index through the block `offsets`.
    pub(super) fn encode(&self, offsets: &[u32]) -> Result<Edge> {
        let Some(&target) = offsets.get(self.target as usize) else {
            bail!("edge target {} out of range", self.target);
        };
        // a u8 fills its field exactly: counts are capped by the caller (saturating)
        const _: () = assert!(COUNT_CAP == u8::MAX);
        let (variants, ptms) = (self.variants as u64, self.ptms as u64);
        Ok(Edge(
            (target as u64) << TARGET_SHIFT
                | ptms << PTMS_SHIFT
                | variants << VARIANTS_SHIFT
                | self.cleaved as u64,
        ))
    }
}
