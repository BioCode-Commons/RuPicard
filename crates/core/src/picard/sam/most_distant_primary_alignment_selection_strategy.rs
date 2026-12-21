//! Port of `picard/sam/MostDistantPrimaryAlignmentSelectionStrategy.java` (owner: T20).
// See licenses/picard-LICENSE.txt.
#![allow(non_snake_case)]

use super::hits_for_insert::{
    HitsForInsert, RecordRef, Records, bounds, null, record_failure, state,
};
use super::primary_alignment_selection_strategy::{PrimaryAlignmentSelectionStrategy, stagger};
use ruhtsjdk::htsjdk::samtools::{SAMUtils, util::CoordMath};
use rupicard_jdk::java::lang::throwable::JResult;
use rupicard_jdk::java::util::random::Random;
use std::{collections::HashMap, rc::Rc};

pub struct MostDistantPrimaryAlignmentSelectionStrategy {
    random: Random,
}
impl Default for MostDistantPrimaryAlignmentSelectionStrategy {
    fn default() -> Self {
        Self {
            random: Random::new(1),
        }
    }
}

impl PrimaryAlignmentSelectionStrategy for MostDistantPrimaryAlignmentSelectionStrategy {
    fn pickPrimaryAlignment(&mut self, hitsForInsert: Option<&mut HitsForInsert>) -> JResult<()> {
        let hits = hitsForInsert.ok_or_else(|| {
            null(r#"Cannot read field "firstOfPairOrFragment" because "hitsForInsert" is null"#)
        })?;
        let mut first = BestEndAlignmentsAccumulator::default();
        let mut second = BestEndAlignmentsAccumulator::default();
        let mut pair = BestPairAlignmentsAccumulator::default();
        // Lookup only. Ties retain second-end order, then first-end insertion order.
        let mut by_sequence: HashMap<i32, Vec<&RecordRef>> = HashMap::new();
        for rec in &hits.firstOfPairOrFragment {
            let rec=rec.as_ref().ok_or_else(||null(r#"Cannot invoke "htsjdk.samtools.SAMRecord.getReadUnmappedFlag()" because "rec" is null"#))?;
            if rec.borrow().getReadUnmappedFlag() {
                return Err(state(None));
            }
            first.considerBest(Some(rec))?;
            let reference = rec.borrow().getReferenceIndex().map_err(record_failure)?;
            by_sequence.entry(reference).or_default().push(rec);
        }
        for end in &hits.secondOfPair {
            let end=end.as_ref().ok_or_else(||null(r#"Cannot invoke "htsjdk.samtools.SAMRecord.getReadUnmappedFlag()" because "secondEnd" is null"#))?;
            if end.borrow().getReadUnmappedFlag() {
                return Err(state(None));
            }
            second.considerBest(Some(end))?;
            let reference = end.borrow().getReferenceIndex().map_err(record_failure)?;
            if let Some(first_ends) = by_sequence.get(&reference) {
                for rec in first_ends {
                    pair.considerBest(Some(rec), Some(end))?;
                }
            }
        }
        let (best_first, best_second) = if pair.hasBest() {
            let (a, b) = self.pickRandomlyFromList(Some(&pair.bestAlignmentPairs))?;
            (Some(a), Some(b))
        } else {
            let a = if first.hasBest() {
                Some(self.pickRandomlyFromList(Some(&first.bestAlignments))?)
            } else {
                None
            };
            let b = if second.hasBest() {
                Some(self.pickRandomlyFromList(Some(&second.bestAlignments))?)
            } else {
                None
            };
            (a, b)
        };
        if hits.firstOfPairOrFragment.is_empty() != best_first.is_none()
            || hits.secondOfPair.is_empty() != best_second.is_none()
        {
            return Err(state(Some("Should not happen")));
        }
        if let Some(a) = best_first {
            self.moveToHead(Some(&mut hits.firstOfPairOrFragment), Some(&a))?;
        }
        if let Some(b) = best_second {
            self.moveToHead(Some(&mut hits.secondOfPair), Some(&b))?;
        }
        hits.setPrimaryAlignment(0)?;
        stagger(hits);
        Ok(())
    }
}

impl MostDistantPrimaryAlignmentSelectionStrategy {
    pub fn pickRandomlyFromList<T: Clone>(&mut self, list: Option<&[T]>) -> JResult<T> {
        let list = list.ok_or_else(|| {
            null(r#"Cannot invoke "java.util.List.size()" because "list" is null"#)
        })?;
        Ok(list[self.random.nextIntBounded(list.len() as i32)? as usize].clone())
    }
    pub fn moveToHead(&self, list: Option<&mut Records>, rec: Option<&RecordRef>) -> JResult<()> {
        let list = list.ok_or_else(|| {
            null(r#"Cannot invoke "java.util.List.get(int)" because "list" is null"#)
        })?;
        if list.is_empty() {
            return Err(bounds(0, 0));
        }
        let pos = list
            .iter()
            .position(|entry| match (entry, rec) {
                (None, None) => true,
                (Some(a), Some(b)) => Rc::ptr_eq(a, b),
                _ => false,
            })
            .ok_or_else(|| state(Some("Should not be reached")))?;
        list[..=pos].rotate_right(1);
        Ok(())
    }
}

pub struct BestEndAlignmentsAccumulator {
    pub bestMapq: i32,
    pub bestAlignments: Vec<RecordRef>,
}
impl Default for BestEndAlignmentsAccumulator {
    fn default() -> Self {
        Self {
            bestMapq: -1,
            bestAlignments: Vec::new(),
        }
    }
}
impl BestEndAlignmentsAccumulator {
    pub fn considerBest(&mut self, rec: Option<&RecordRef>) -> JResult<()> {
        let rec=rec.ok_or_else(||null(r#"Cannot invoke "htsjdk.samtools.SAMRecord.getMappingQuality()" because "rec" is null"#))?;
        let mapq = rec.borrow().getMappingQuality();
        if self.bestMapq == -1 {
            self.bestMapq = mapq;
            self.bestAlignments.push(rec.clone());
        } else {
            let cmp = SAMUtils::compareMapqs(self.bestMapq, mapq);
            if cmp < 0 {
                self.bestMapq = mapq;
                self.bestAlignments.clear();
            }
            if cmp <= 0 {
                self.bestAlignments.push(rec.clone());
            }
        }
        Ok(())
    }
    pub fn hasBest(&self) -> bool {
        self.bestMapq != -1
    }
}

pub struct BestPairAlignmentsAccumulator {
    pub bestDistance: i32,
    pub bestPairMapq: i32,
    pub bestAlignmentPairs: Vec<(RecordRef, RecordRef)>,
}
impl Default for BestPairAlignmentsAccumulator {
    fn default() -> Self {
        Self {
            bestDistance: -1,
            bestPairMapq: -1,
            bestAlignmentPairs: Vec::new(),
        }
    }
}
impl BestPairAlignmentsAccumulator {
    pub fn considerBest(
        &mut self,
        firstEnd: Option<&RecordRef>,
        secondEnd: Option<&RecordRef>,
    ) -> JResult<()> {
        let a=firstEnd.ok_or_else(||null(r#"Cannot invoke "htsjdk.samtools.SAMRecord.getMappingQuality()" because "firstEnd" is null"#))?;
        let b=secondEnd.ok_or_else(||null(r#"Cannot invoke "htsjdk.samtools.SAMRecord.getMappingQuality()" because "secondEnd" is null"#))?;
        let first = a.borrow();
        let second = b.borrow();
        let mapq = SAMUtils::combineMapqs(first.getMappingQuality(), second.getMappingQuality());
        let start = first.getAlignmentStart().min(second.getAlignmentStart());
        let end = first
            .getAlignmentEnd()
            .map_err(record_failure)?
            .max(second.getAlignmentEnd().map_err(record_failure)?);
        let distance = CoordMath::getLength(start, end);
        if distance > self.bestDistance || distance == self.bestDistance && mapq > self.bestPairMapq
        {
            self.bestDistance = distance;
            self.bestPairMapq = mapq;
            self.bestAlignmentPairs.clear();
        }
        if distance == self.bestDistance && mapq == self.bestPairMapq {
            self.bestAlignmentPairs.push((a.clone(), b.clone()));
        }
        Ok(())
    }
    pub fn hasBest(&self) -> bool {
        self.bestDistance != -1
    }
}
