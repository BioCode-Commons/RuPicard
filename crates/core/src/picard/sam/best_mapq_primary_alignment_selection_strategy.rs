//! Port of `picard/sam/BestMapqPrimaryAlignmentSelectionStrategy.java` (owner: T20).
// See licenses/picard-LICENSE.txt.
#![allow(non_snake_case)]

use super::hits_for_insert::{
    HitsForInsert,
    NumPrimaryAlignmentState::{MORE_THAN_ONE, NONE},
    state,
};
use super::primary_alignment_selection_strategy::{
    PrimaryAlignmentSelectionStrategy, require_hits,
};
use ruhtsjdk::htsjdk::samtools::SAMUtils;
use rupicard_jdk::java::lang::throwable::JResult;
use rupicard_jdk::java::util::random::Random;

pub struct BestMapqPrimaryAlignmentSelectionStrategy {
    random: Random,
}
impl Default for BestMapqPrimaryAlignmentSelectionStrategy {
    fn default() -> Self {
        Self {
            random: Random::new(1),
        }
    }
}

impl PrimaryAlignmentSelectionStrategy for BestMapqPrimaryAlignmentSelectionStrategy {
    fn pickPrimaryAlignment(&mut self, hits: Option<&mut HitsForInsert>) -> JResult<()> {
        let hits = require_hits(hits, "hits")?;
        hits.coordinateByHitIndex()?;
        let first = hits.tallyPrimaryAlignments(true);
        let second = hits.tallyPrimaryAlignments(false);
        if first == NONE && second == NONE || first == MORE_THAN_ONE || second == MORE_THAN_ONE {
            let mut indices = Vec::new();
            let mut best = -1;
            for i in 0..hits.numHits() {
                let a = hits
                    .getFirstOfPair(i)?
                    .map_or(0, |r| r.borrow().getMappingQuality());
                let b = hits
                    .getSecondOfPair(i)?
                    .map_or(0, |r| r.borrow().getMappingQuality());
                let mapq = SAMUtils::combineMapqs(a, b);
                if mapq > best {
                    best = mapq;
                    indices.clear();
                }
                if mapq == best {
                    indices.push(i);
                }
            }
            let i = match indices.len() {
                0 => {
                    return Err(state(Some(
                        "Never found a best MAPQ -- should never happen",
                    )));
                }
                1 => 0,
                n => self.random.nextIntBounded(n as i32)? as usize,
            };
            hits.setPrimaryAlignment(indices[i])?;
        }
        Ok(())
    }
}
