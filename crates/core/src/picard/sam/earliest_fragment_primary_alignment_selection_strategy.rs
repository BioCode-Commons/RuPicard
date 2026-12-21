//! Port of `picard/sam/EarliestFragmentPrimaryAlignmentSelectionStrategy.java` (owner: T20).
// See licenses/picard-LICENSE.txt.
#![allow(non_snake_case)]

use super::hits_for_insert::{HitsForInsert, RecordRef, bounds, null, record_failure};
use super::primary_alignment_selection_strategy::{
    PrimaryAlignmentSelectionStrategy, require_hits,
};
use ruhtsjdk::htsjdk::samtools::util::CoordMath;
use rupicard_jdk::java::lang::throwable::JResult;
use rupicard_jdk::java::util::random::Random;

pub struct EarliestFragmentPrimaryAlignmentSelectionStrategy {
    random: Random,
}
impl Default for EarliestFragmentPrimaryAlignmentSelectionStrategy {
    fn default() -> Self {
        Self {
            random: Random::new(1),
        }
    }
}

impl PrimaryAlignmentSelectionStrategy for EarliestFragmentPrimaryAlignmentSelectionStrategy {
    fn pickPrimaryAlignment(&mut self, hitsForInsert: Option<&mut HitsForInsert>) -> JResult<()> {
        let hits = require_hits(hitsForInsert, "hitsForInsert")?;
        let mut indices = Vec::new();
        let mut earliest = i32::MAX;
        let mut best = -1;
        for i in 0..hits.numHits() {
            let rec = hits.getFragment(i)?;
            if rec.borrow().getReadUnmappedFlag() {
                continue;
            }
            let base = self.getIndexOfFirstAlignedBase(Some(&rec))?;
            let mapq = rec.borrow().getMappingQuality();
            if base < earliest || base == earliest && mapq > best {
                earliest = base;
                best = mapq;
                indices.clear();
            }
            if base == earliest && mapq == best {
                indices.push(i);
            }
        }
        let i = if indices.len() == 1 {
            0
        } else {
            self.random.nextIntBounded(indices.len() as i32)? as usize
        };
        hits.setPrimaryAlignment(indices[i])
    }
}
impl EarliestFragmentPrimaryAlignmentSelectionStrategy {
    pub fn getIndexOfFirstAlignedBase(&self, rec: Option<&RecordRef>) -> JResult<i32> {
        let rec=rec.ok_or_else(||null(r#"Cannot invoke "htsjdk.samtools.SAMRecord.getAlignmentBlocks()" because "rec" is null"#))?.borrow();
        let blocks = rec.getAlignmentBlocks().map_err(record_failure)?;
        if rec.getReadNegativeStrandFlag() {
            let last = blocks.last().ok_or_else(|| bounds(-1, 0))?;
            Ok(rec
                .getReadLength()
                .wrapping_sub(CoordMath::getEnd(last.getReadStart(), last.getLength()))
                .wrapping_add(1))
        } else {
            Ok(blocks.first().ok_or_else(|| bounds(0, 0))?.getReadStart())
        }
    }
}
