//! Port of `picard/sam/BestEndMapqPrimaryAlignmentStrategy.java` (owner: T20).
// See licenses/picard-LICENSE.txt.
#![allow(non_snake_case)]

use super::hits_for_insert::{HitsForInsert, RecordRef, Records, null, sort_records};
use super::primary_alignment_selection_strategy::{
    PrimaryAlignmentSelectionStrategy, require_hits, stagger,
};
use ruhtsjdk::htsjdk::samtools::SAMUtils;
use rupicard_jdk::java::lang::throwable::JResult;
use rupicard_jdk::java::util::random::Random;

pub struct BestEndMapqPrimaryAlignmentStrategy {
    random: Random,
}
impl Default for BestEndMapqPrimaryAlignmentStrategy {
    fn default() -> Self {
        Self {
            random: Random::new(1),
        }
    }
}

impl PrimaryAlignmentSelectionStrategy for BestEndMapqPrimaryAlignmentStrategy {
    fn pickPrimaryAlignment(&mut self, hits: Option<&mut HitsForInsert>) -> JResult<()> {
        let hits = require_hits(hits, "hits")?;
        sort_records(&mut hits.firstOfPairOrFragment, MapqComparator::compare)?;
        sort_records(&mut hits.secondOfPair, MapqComparator::compare)?;
        self.randomlySelectPrimaryFromBest(Some(&mut hits.firstOfPairOrFragment))?;
        self.randomlySelectPrimaryFromBest(Some(&mut hits.secondOfPair))?;
        hits.setPrimaryAlignment(0)?;
        if hits.isPaired()? {
            stagger(hits);
        }
        Ok(())
    }
}

impl BestEndMapqPrimaryAlignmentStrategy {
    pub fn randomlySelectPrimaryFromBest(&mut self, recs: Option<&mut Records>) -> JResult<()> {
        let recs = recs.ok_or_else(|| {
            null(r#"Cannot invoke "java.util.List.isEmpty()" because "recs" is null"#)
        })?;
        if recs.is_empty() {
            return Ok(());
        }
        let quality = |r: &Option<RecordRef>| -> JResult<i32> {
            Ok(r.as_ref().ok_or_else(||null(r#"Cannot invoke "htsjdk.samtools.SAMRecord.getMappingQuality()" because the return value of "java.util.List.get(int)" is null"#))?.borrow().getMappingQuality())
        };
        let best = quality(&recs[0])?;
        let mut i = 1;
        while i < recs.len() && quality(&recs[i])? == best {
            i += 1;
        }
        // Even a unique best record consumes a draw here.
        let pick = self.random.nextIntBounded(i as i32)? as usize;
        recs.swap(0, pick);
        Ok(())
    }
}

pub struct MapqComparator;
impl MapqComparator {
    pub fn compare(rec1: Option<&RecordRef>, rec2: Option<&RecordRef>) -> JResult<i32> {
        let first=rec1.ok_or_else(||null(r#"Cannot invoke "htsjdk.samtools.SAMRecord.getReadUnmappedFlag()" because "rec1" is null"#))?.borrow();
        let second=rec2.ok_or_else(||null(r#"Cannot invoke "htsjdk.samtools.SAMRecord.getReadUnmappedFlag()" because "rec2" is null"#))?.borrow();
        Ok(
            match (first.getReadUnmappedFlag(), second.getReadUnmappedFlag()) {
                (true, true) => 0,
                (true, false) => 1,
                (false, true) => -1,
                (false, false) => {
                    SAMUtils::compareMapqs(first.getMappingQuality(), second.getMappingQuality())
                        .wrapping_neg()
                }
            },
        )
    }
}
