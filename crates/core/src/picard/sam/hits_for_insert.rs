//! Port of `picard/sam/HitsForInsert.java` (owner: T20).
// Copyright (c) 2013 The Broad Institute. See licenses/picard-LICENSE.txt.
#![allow(non_snake_case)]

use ruhtsjdk::htsjdk::samtools::SAMRecord;
use rupicard_jdk::java::lang::throwable::{JResult, JavaException};
use std::{cell::RefCell, rc::Rc};

pub type RecordRef = Rc<RefCell<SAMRecord>>;
pub type Records = Vec<Option<RecordRef>>;

pub(super) fn failure(class: &'static str, message: Option<&str>) -> JavaException {
    JavaException {
        class,
        message: message.map(Into::into),
    }
}
pub(super) fn null(message: &str) -> JavaException {
    failure("java.lang.NullPointerException", Some(message))
}
pub(super) fn state(message: Option<&str>) -> JavaException {
    failure("java.lang.IllegalStateException", message)
}
pub(super) fn argument(message: &str) -> JavaException {
    failure("java.lang.IllegalArgumentException", Some(message))
}
pub(super) fn bounds(index: i32, size: usize) -> JavaException {
    failure(
        "java.lang.IndexOutOfBoundsException",
        Some(&format!("Index {index} out of bounds for length {size}")),
    )
}
pub(super) fn record_failure(e: SAMRecordError) -> JavaException {
    failure(e.className(), e.getMessageOrNull())
}
fn index_of(r: &RecordRef) -> JResult<Option<i32>> {
    r.borrow()
        .getIntegerAttribute("HI")
        .map_err(|e| failure(e.className(), e.getMessageOrNull()))
}
fn assign_index(r: &RecordRef, i: Option<i32>) -> JResult<()> {
    r.borrow_mut()
        .setAttribute("HI", i.map(SAMTagValue::Integer))
        .map_err(|e| failure(e.className(), e.getMessageOrNull()))
}

#[allow(non_camel_case_types)]
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum NumPrimaryAlignmentState {
    NONE,
    ONE,
    MORE_THAN_ONE,
}

#[derive(Default)]
pub struct HitsForInsert {
    pub firstOfPairOrFragment: Records,
    pub secondOfPair: Records,
    supplemental_first: Records,
    supplemental_second: Records,
}
impl HitsForInsert {
    pub fn getReadName(&self) -> JResult<Option<String>> {
        Ok(self
            .getRepresentativeRead()?
            .borrow()
            .getReadName()
            .map(str::to_owned))
    }
    pub fn isPaired(&self) -> JResult<bool> {
        Ok(self.getRepresentativeRead()?.borrow().getReadPairedFlag())
    }
    pub fn getRepresentativeRead(&self) -> JResult<RecordRef> {
        self.firstOfPairOrFragment
            .iter()
            .chain(&self.secondOfPair)
            .flatten()
            .next()
            .cloned()
            .ok_or_else(|| state(Some("Should not be called if numHits == 0")))
    }
    pub fn numHits(&self) -> i32 {
        self.firstOfPairOrFragment
            .len()
            .max(self.secondOfPair.len()) as i32
    }
    pub fn hasSupplementalHits(&self) -> bool {
        !self.supplemental_first.is_empty() || !self.supplemental_second.is_empty()
    }
    pub fn getFirstOfPair(&self, i: i32) -> JResult<Option<RecordRef>> {
        if i < 0 {
            return Err(bounds(i, self.firstOfPairOrFragment.len()));
        }
        Ok(self
            .firstOfPairOrFragment
            .get(i as usize)
            .cloned()
            .flatten())
    }
    pub fn addFirstOfPairOrFragment(&mut self, rec: Option<RecordRef>) {
        self.firstOfPairOrFragment.push(rec);
    }
    pub fn addSecondOfPair(&mut self, rec: Option<RecordRef>) {
        self.secondOfPair.push(rec);
    }
    pub fn addSupplementalFirstOfPairOrFragment(&mut self, rec: Option<RecordRef>) {
        self.supplemental_first.push(rec);
    }
    pub fn addSupplementalSecondOfPair(&mut self, rec: Option<RecordRef>) {
        self.supplemental_second.push(rec);
    }
    pub fn getFragment(&self, i: i32) -> JResult<RecordRef> {
        let rec=self.firstOfPairOrFragment.get(i as usize).ok_or_else(||bounds(i,self.firstOfPairOrFragment.len()))?
            .as_ref().ok_or_else(||null(r#"Cannot invoke "htsjdk.samtools.SAMRecord.getReadPairedFlag()" because "samRecord" is null"#))?;
        if rec.borrow().getReadPairedFlag() {
            let text = rec.borrow().toString().map_err(record_failure)?;
            return Err(failure(
                "java.lang.UnsupportedOperationException",
                Some(&format!("getFragment called for paired read: {text}")),
            ));
        }
        Ok(rec.clone())
    }
    pub fn getSecondOfPair(&self, i: i32) -> JResult<Option<RecordRef>> {
        if i < 0 {
            return Err(bounds(i, self.secondOfPair.len()));
        }
        Ok(self.secondOfPair.get(i as usize).cloned().flatten())
    }
    pub fn getIndexOfEarliestPrimary(&self) -> i32 {
        for i in 0..self.numHits() as usize {
            for end in [&self.firstOfPairOrFragment, &self.secondOfPair] {
                if end
                    .get(i)
                    .and_then(Option::as_ref)
                    .is_some_and(|r| !r.borrow().isSecondaryOrSupplementary())
                {
                    return i as i32;
                }
            }
        }
        -1
    }
    pub fn setPrimaryAlignment(&mut self, primary: i32) -> JResult<()> {
        let n = self.numHits();
        if primary < 0 || primary >= n {
            return Err(argument(&format!(
                "primaryAlignmentIndex({primary}) out of range for numHits({n})"
            )));
        }
        // A record may appear more than once, so keep index-major mutation order.
        for i in 0..n {
            for end in [&self.firstOfPairOrFragment, &self.secondOfPair] {
                if let Some(Some(rec)) = end.get(i as usize) {
                    rec.borrow_mut().setSecondaryAlignment(i != primary);
                }
            }
        }
        Ok(())
    }
    pub fn coordinateByHitIndex(&mut self) -> JResult<()> {
        let first = &mut self.firstOfPairOrFragment;
        let second = &mut self.secondOfPair;
        sort_records(first, HitIndexComparator::compare)?;
        sort_records(second, HitIndexComparator::compare)?;
        let index = |r: &Option<RecordRef>| {
            index_of(r.as_ref().ok_or_else(||null(
            r#"Cannot invoke "htsjdk.samtools.SAMRecord.getIntegerAttribute(String)" because the return value of "java.util.List.get(int)" is null"#))?)
        };
        let mut i = 0;
        while i < first.len().min(second.len()) {
            let left = index(&first[i])?;
            let right = index(&second[i])?;
            match (left, right) {
                (Some(a), Some(b)) if a < b => second.insert(i, None),
                (Some(a), Some(b)) if b < a => first.insert(i, None),
                (None, Some(_)) => first.insert(i, None),
                (None, None) => second.insert(i, None),
                // A present left tag and absent right tag stay paired.
                _ => {}
            }
            i += 1;
        }
        for i in 0..self.numHits() {
            let a = self.getFirstOfPair(i)?;
            let b = self.getSecondOfPair(i)?;
            match (a, b) {
                (Some(a), Some(b)) => {
                    assign_index(&a, Some(i))?;
                    assign_index(&b, Some(i))?;
                }
                (Some(r), None) | (None, Some(r)) => assign_index(&r, None)?,
                (None, None) => {
                    return Err(null(
                        r#"Cannot invoke "htsjdk.samtools.SAMRecord.setAttribute(String, Object)" because "second" is null"#,
                    ));
                }
            }
        }
        Ok(())
    }
    pub fn tallyPrimaryAlignmentsForRecords(
        records: Option<&[Option<RecordRef>]>,
    ) -> JResult<NumPrimaryAlignmentState> {
        let records = records.ok_or_else(|| {
            null(r#"Cannot invoke "java.util.List.size()" because "records" is null"#)
        })?;
        let mut seen = false;
        for rec in records.iter().flatten() {
            if !rec.borrow().isSecondaryOrSupplementary() {
                if seen {
                    return Ok(NumPrimaryAlignmentState::MORE_THAN_ONE);
                }
                seen = true;
            }
        }
        Ok(if seen {
            NumPrimaryAlignmentState::ONE
        } else {
            NumPrimaryAlignmentState::NONE
        })
    }
    pub fn tallyPrimaryAlignments(&self, first_end: bool) -> NumPrimaryAlignmentState {
        let records = if first_end {
            &self.firstOfPairOrFragment
        } else {
            &self.secondOfPair
        };
        Self::tallyPrimaryAlignmentsForRecords(Some(records)).expect("non-null end list")
    }
    pub fn getSupplementalFirstOfPairOrFragment(&mut self) -> &mut Records {
        &mut self.supplemental_first
    }
    pub fn getSupplementalSecondOfPair(&mut self) -> &mut Records {
        &mut self.supplemental_second
    }
}

pub struct HitIndexComparator;
impl HitIndexComparator {
    pub fn compare(a: Option<&RecordRef>, b: Option<&RecordRef>) -> JResult<i32> {
        let left=index_of(a.ok_or_else(||null(r#"Cannot invoke "htsjdk.samtools.SAMRecord.getIntegerAttribute(String)" because "rec1" is null"#))?)?;
        let right=index_of(b.ok_or_else(||null(r#"Cannot invoke "htsjdk.samtools.SAMRecord.getIntegerAttribute(String)" because "rec2" is null"#))?)?;
        Ok(match (left, right) {
            (None, None) => 0,
            (None, Some(_)) => 1,
            (Some(_), None) => -1,
            (Some(x), Some(y)) => x.cmp(&y) as i32,
        })
    }
}

type Compare = fn(Option<&RecordRef>, Option<&RecordRef>) -> JResult<i32>;

/// Preserve completed sorted runs when a comparator rejects a later record.
/// Like ArrayList.sort, discover a natural run before binary insertion.
pub(super) fn sort_records(rows: &mut [Option<RecordRef>], cmp: Compare) -> JResult<()> {
    let mut length = rows.len();
    if length < 2 {
        return Ok(());
    }
    let mut extra = 0;
    while length >= 32 {
        extra |= length & 1;
        length >>= 1;
    }
    let minimum = length + extra;
    let mut runs = Vec::new();
    let mut low = 0;
    while low < rows.len() {
        let mut end = low + 1;
        if end < rows.len() {
            let descending = cmp(rows[end].as_ref(), rows[low].as_ref())? < 0;
            end += 1;
            while end < rows.len()
                && (cmp(rows[end].as_ref(), rows[end - 1].as_ref())? < 0) == descending
            {
                end += 1;
            }
            if descending {
                rows[low..end].reverse();
            }
        }
        let target = (low + minimum).min(rows.len());
        while end < target {
            let (mut l, mut r) = (low, end);
            while l < r {
                let mid = (l + r) / 2;
                if cmp(rows[end].as_ref(), rows[mid].as_ref())? < 0 {
                    r = mid;
                } else {
                    l = mid + 1;
                }
            }
            rows[l..=end].rotate_right(1);
            end += 1;
        }
        runs.push((low, end - low));
        low = end;
        while runs.len() > 1 {
            let mut i = runs.len() - 2;
            if i > 0 && runs[i - 1].1 <= runs[i].1 + runs[i + 1].1
                || i > 1 && runs[i - 2].1 <= runs[i - 1].1 + runs[i].1
            {
                if runs[i - 1].1 < runs[i + 1].1 {
                    i -= 1;
                }
            } else if runs[i].1 > runs[i + 1].1 {
                break;
            }
            merge_runs(rows, &mut runs, i, cmp)?;
        }
    }
    while runs.len() > 1 {
        let mut i = runs.len() - 2;
        if i > 0 && runs[i - 1].1 < runs[i + 1].1 {
            i -= 1;
        }
        merge_runs(rows, &mut runs, i, cmp)?;
    }
    Ok(())
}
fn merge_runs(
    rows: &mut [Option<RecordRef>],
    runs: &mut Vec<(usize, usize)>,
    i: usize,
    cmp: Compare,
) -> JResult<()> {
    let (from, len) = runs[i];
    let (middle, next) = runs.remove(i + 1);
    let end = middle + next;
    runs[i].1 += next;
    if cmp(rows[middle].as_ref(), rows[middle - 1].as_ref())? >= 0 {
        return Ok(());
    }
    let first = rows[from..from + len].to_vec();
    let (mut left, mut right) = (0, middle);
    for k in from..end {
        if left == len {
            break;
        }
        if right < end && cmp(rows[right].as_ref(), first[left].as_ref())? < 0 {
            rows[k] = rows[right].clone();
            right += 1;
        } else {
            rows[k] = first[left].clone();
            left += 1;
        }
    }
    Ok(())
}

// Existing command adapter retained until the command is ported.
use crate::helpers::{hts_records as hts, hts_records2::record_error};
use ruhtsjdk::htsjdk::samtools::{SAMRecord as Read, SAMRecordError, SAMTagValue, SAMUtils};
use rupicard_boundary::channel::{Channel, Fault, Transport};
use rupicard_spi::functions::JavaRandom;

pub(super) type Pair = [Option<Read>; 2];
#[derive(Default)]
pub(super) struct Hits {
    pub name: String,
    pub pairs: Vec<Pair>,
    pub extra: [Vec<Read>; 2],
}

fn mapq(r: &Read) -> i32 {
    r.getMappingQuality()
}

fn best<I: Copy, K: Ord>(items: impl Iterator<Item = (I, K)>) -> Vec<I> {
    let mut answer = Vec::new();
    let mut score = None;
    for (i, k) in items {
        if score.as_ref().is_none_or(|s| *s < k) {
            answer.clear();
            score = Some(k);
        } else if score.as_ref() != Some(&k) {
            continue;
        }
        answer.push(i);
    }
    answer
}

fn promote(pair: &mut [Pair], index: usize) {
    for (i, row) in pair.iter_mut().enumerate() {
        for r in row.iter_mut().flatten() {
            r.setSecondaryAlignment(i != index);
        }
    }
}

fn pair_by_index(mut ends: [Vec<Read>; 2]) -> Result<Vec<Pair>, SAMRecordError> {
    let mut sorted = [Vec::new(), Vec::new()];
    for (rows, output) in ends.iter_mut().zip(&mut sorted) {
        for r in rows.drain(..) {
            output.push((r.getIntegerAttribute("HI")?, r));
        }
        output.sort_by_key(|(hi, _)| (hi.is_none(), *hi));
        output.reverse();
    }
    let [mut a, mut b] = sorted;
    let mut pairs = Vec::new();
    while !a.is_empty() || !b.is_empty() {
        let left = a.last().and_then(|x| x.0);
        let right = b.last().and_then(|x| x.0);
        let take_left = b.is_empty()
            || (!a.is_empty() && (right.is_none() || left.is_some_and(|n| Some(n) <= right)));
        let take_right = !take_left || (left.is_some() && left == right);
        let mut row = [
            if take_left {
                a.pop().map(|x| x.1)
            } else {
                None
            },
            if take_right {
                b.pop().map(|x| x.1)
            } else {
                None
            },
        ];
        let hi = row
            .iter()
            .all(Option::is_some)
            .then_some(SAMTagValue::Integer(pairs.len() as i32));
        for r in row.iter_mut().flatten() {
            r.setAttribute("HI", hi.clone())?;
        }
        pairs.push(row);
    }
    Ok(pairs)
}

fn earliest(r: &Read) -> Result<i32, SAMRecordError> {
    let blocks = r.getAlignmentBlocks()?;
    Ok(if r.getReadNegativeStrandFlag() {
        blocks.last().map_or(i32::MAX, |b| {
            r.getReadLength() - b.getReadStart() - b.getLength() + 2
        })
    } else {
        blocks.first().map_or(i32::MAX, |b| b.getReadStart())
    })
}

fn distant(ends: &[Vec<Read>; 2]) -> Result<Vec<(usize, usize)>, SAMRecordError> {
    let mut candidates = Vec::new();
    for (j, b) in ends[1].iter().enumerate() {
        for (i, a) in ends[0].iter().enumerate() {
            if a.getReferenceName() != b.getReferenceName() {
                continue;
            }
            let start = a.getAlignmentStart().min(b.getAlignmentStart());
            let end = a.getAlignmentEnd()?.max(b.getAlignmentEnd()?);
            candidates.push((
                (i, j),
                (
                    end.wrapping_sub(start).wrapping_add(1),
                    SAMUtils::combineMapqs(mapq(a), mapq(b)),
                ),
            ));
        }
    }
    Ok(best(candidates.into_iter()))
}

fn zip([a, b]: [Vec<Read>; 2]) -> Vec<Pair> {
    let len = a.len().max(b.len());
    let (mut a, mut b) = (a.into_iter(), b.into_iter());
    (0..len).map(|_| [a.next(), b.next()]).collect()
}

/// Stock draws even for a singleton on the independent ends and MostDistant paths.
pub(super) fn select<T: Transport>(
    ch: &mut Channel<T>,
    rng: &mut JavaRandom,
    mode: &str,
    mut ends: [Vec<Read>; 2],
) -> Result<Vec<Pair>, Fault> {
    if ends.iter().all(|e| e.len() <= 1) {
        for r in ends.iter_mut().flatten() {
            r.setAttribute("HI", None)
                .map_err(|e| record_error(ch, e.into()))?;
            r.setSecondaryAlignment(false);
        }
        return Ok(zip(ends));
    }
    match mode {
        "BestMapq" => {
            let mut pairs = pair_by_index(ends).map_err(|e| record_error(ch, e))?;
            let counts = [0, 1].map(|i| {
                pairs
                    .iter()
                    .filter(|p| {
                        p[i].as_ref()
                            .is_some_and(|r| !r.isSecondaryOrSupplementary())
                    })
                    .count()
            });
            if counts == [0, 0] || counts.iter().any(|&n| n > 1) {
                let choices = best(pairs.iter().enumerate().map(|(i, [a, b])| {
                    (
                        i,
                        SAMUtils::combineMapqs(
                            a.as_ref().map_or(0, mapq),
                            b.as_ref().map_or(0, mapq),
                        ),
                    )
                }));
                let pick = if choices.len() == 1 {
                    0
                } else {
                    rng.bounded(ch, &[choices.len() as i32])?[0] as usize
                };
                promote(&mut pairs, choices[pick]);
            }
            Ok(pairs)
        }
        "EarliestFragment" => {
            if let Some(read) = ends[0].first().filter(|r| r.getReadPairedFlag()) {
                let text = read.toString().map_err(|e| record_error(ch, e))?;
                return Err(hts::exception(
                    ch,
                    "java.lang.UnsupportedOperationException",
                    Some(format!("getFragment called for paired read: {text}")),
                ));
            }
            if ends[0].is_empty() {
                return Err(hts::exception(
                    ch,
                    "java.lang.IndexOutOfBoundsException",
                    Some("Index 0 out of bounds for length 0".into()),
                ));
            }
            let mut scores = Vec::new();
            for (i, r) in ends[0].iter().enumerate() {
                scores.push((
                    i,
                    (
                        std::cmp::Reverse(earliest(r).map_err(|e| record_error(ch, e))?),
                        mapq(r),
                    ),
                ));
            }
            let choices = best(scores.into_iter());
            let pick = if choices.len() == 1 {
                0
            } else {
                rng.bounded(ch, &[choices.len() as i32])?[0] as usize
            };
            let mut pairs = zip(ends);
            promote(&mut pairs, choices[pick]);
            Ok(pairs)
        }
        "BestEndMapq" | "MostDistant" => {
            let by_end = mode == "BestEndMapq";
            let choices = if by_end {
                Vec::new()
            } else {
                distant(&ends).map_err(|e| record_error(ch, e))?
            };
            if !choices.is_empty() {
                let (i, j) = choices[rng.bounded(ch, &[choices.len() as i32])?[0] as usize];
                ends[0][..=i].rotate_right(1);
                ends[1][..=j].rotate_right(1);
            } else {
                let mut ties = Vec::new();
                for rows in &mut ends {
                    if rows.is_empty() {
                        continue;
                    }
                    if by_end {
                        rows.sort_by(|a, b| SAMUtils::compareMapqs(mapq(b), mapq(a)).cmp(&0));
                    }
                    let max = rows
                        .iter()
                        .map(mapq)
                        .max_by(|a, b| SAMUtils::compareMapqs(*a, *b).cmp(&0));
                    ties.push(
                        rows.iter()
                            .enumerate()
                            .filter_map(|(i, r)| (Some(mapq(r)) == max).then_some(i))
                            .collect::<Vec<_>>(),
                    );
                }
                let bounds = ties.iter().map(|v| v.len() as i32).collect::<Vec<_>>();
                for ((v, t), p) in ends
                    .iter_mut()
                    .filter(|v| !v.is_empty())
                    .zip(ties)
                    .zip(rng.bounded(ch, &bounds)?)
                {
                    let k = t[p as usize];
                    if by_end {
                        v.swap(0, k);
                    } else {
                        v[..=k].rotate_right(1);
                    }
                }
            }
            let [a, b] = ends;
            let mut pairs = Vec::new();
            let (mut a, mut b) = (a.into_iter(), b.into_iter());
            pairs.push([a.next(), b.next()]);
            pairs.extend(a.map(|r| [Some(r), None]));
            pairs.extend(b.map(|r| [None, Some(r)]));
            promote(&mut pairs, 0);
            Ok(pairs)
        }
        _ => Err(Fault::Internal("unknown primary strategy".into())),
    }
}

#[cfg(test)]
mod tests {
    use super::super::{
        best_end_mapq_primary_alignment_strategy::BestEndMapqPrimaryAlignmentStrategy,
        best_mapq_primary_alignment_selection_strategy::BestMapqPrimaryAlignmentSelectionStrategy,
        earliest_fragment_primary_alignment_selection_strategy::EarliestFragmentPrimaryAlignmentSelectionStrategy,
        most_distant_primary_alignment_selection_strategy::MostDistantPrimaryAlignmentSelectionStrategy,
        primary_alignment_selection_strategy::PrimaryAlignmentSelectionStrategy,
    };
    use super::*;

    fn read(flags: i32, mapq: i32, start: i32, hi: Option<i32>) -> RecordRef {
        let mut record = SAMRecord::new(None);
        record.setReadName("read");
        record.setFlags(flags);
        record.setMappingQuality(mapq);
        record.setReadString("ACGT");
        record.setCigarString("4M");
        record.setAlignmentStart(start);
        let read = Rc::new(RefCell::new(record));
        assign_index(&read, hi).unwrap();
        read
    }

    #[test]
    fn shared_primary_flags_follow_index_then_end_order() {
        let mut hits = HitsForInsert::default();
        let shared = read(0, 50, 1, None);
        let supplementary = read(0x800, 40, 2, None);
        hits.addFirstOfPairOrFragment(Some(supplementary.clone()));
        hits.addFirstOfPairOrFragment(Some(shared.clone()));
        hits.addSecondOfPair(Some(shared.clone()));
        hits.addSupplementalSecondOfPair(Some(shared.clone()));
        hits.setPrimaryAlignment(0).unwrap();
        assert!(shared.borrow().isSecondaryAlignment());
        assert_eq!(hits.getIndexOfEarliestPrimary(), -1);
        assert_eq!(
            hits.tallyPrimaryAlignments(true),
            NumPrimaryAlignmentState::NONE
        );
        assert!(hits.hasSupplementalHits());
        assert!(Rc::ptr_eq(
            hits.getSupplementalSecondOfPair()[0].as_ref().unwrap(),
            &shared
        ));
        hits.setPrimaryAlignment(1).unwrap();
        assert!(!shared.borrow().isSecondaryAlignment());
        assert!(supplementary.borrow().getSupplementaryAlignmentFlag());
        assert_eq!(hits.getIndexOfEarliestPrimary(), 0);
    }

    #[test]
    fn asymmetric_missing_hit_index_keeps_original_pairing() {
        let mut hits = HitsForInsert::default();
        for hi in [None, Some(7), Some(1)] {
            hits.addFirstOfPairOrFragment(Some(read(65, 40, 1, hi)));
        }
        for hi in [None, Some(7)] {
            hits.addSecondOfPair(Some(read(129, 40, 1, hi)));
        }
        hits.coordinateByHitIndex().unwrap();
        assert!(hits.secondOfPair[0].is_none());
        assert_eq!(
            index_of(hits.secondOfPair[1].as_ref().unwrap()).unwrap(),
            Some(1)
        );
        assert!(hits.secondOfPair[2].is_none());
        assert_eq!(hits.numHits(), 4);
        let mut single = HitsForInsert::default();
        single.addFirstOfPairOrFragment(Some(read(65, 40, 1, Some(7))));
        single.addSecondOfPair(Some(read(129, 40, 1, None)));
        single.coordinateByHitIndex().unwrap();
        assert_eq!(single.numHits(), 1);
        assert_eq!(
            index_of(single.secondOfPair[0].as_ref().unwrap()).unwrap(),
            Some(0)
        );
    }

    #[test]
    fn hit_index_sort_preserves_equal_keys_across_runs() {
        let mut hits = HitsForInsert::default();
        for index in 0..143 {
            hits.addFirstOfPairOrFragment(Some(read(0, 10, index, Some(index % 5))));
        }
        hits.coordinateByHitIndex().unwrap();
        let starts: Vec<_> = hits
            .firstOfPairOrFragment
            .iter()
            .flatten()
            .map(|r| r.borrow().getAlignmentStart())
            .collect();
        let mut expected: Vec<_> = (0..143).collect();
        expected.sort_by_key(|i| i % 5);
        assert_eq!(starts, expected);
        for r in hits.firstOfPairOrFragment.iter().flatten() {
            assert!(index_of(r).unwrap().is_none());
        }
    }

    #[test]
    fn best_end_staggers_unrelated_mates_and_advances_rng_on_singleton() {
        let mut hits = HitsForInsert::default();
        let mut strategy = BestEndMapqPrimaryAlignmentStrategy::default();
        for q in [255, 20, 20] {
            hits.addFirstOfPairOrFragment(Some(read(65, q, 1, None)));
        }
        for q in [0, 255] {
            hits.addSecondOfPair(Some(read(129, q, 1, None)));
        }
        let first_best = hits.getFirstOfPair(2).unwrap().unwrap();
        strategy.pickPrimaryAlignment(Some(&mut hits)).unwrap();
        assert!(Rc::ptr_eq(
            &hits.getRepresentativeRead().unwrap(),
            &first_best
        ));
        assert_eq!(hits.numHits(), 4);
        assert!(hits.secondOfPair[1..3].iter().all(Option::is_none));
        assert_eq!(
            hits.getSecondOfPair(0)
                .unwrap()
                .unwrap()
                .borrow()
                .getMappingQuality(),
            255
        );
        let mut choices = vec![
            Some(read(0, 30, 1, None)),
            Some(read(0, 30, 2, None)),
            Some(read(0, 30, 3, None)),
        ];
        strategy
            .randomlySelectPrimaryFromBest(Some(&mut choices))
            .unwrap();
        assert_eq!(choices[0].as_ref().unwrap().borrow().getAlignmentStart(), 2);
    }

    #[test]
    fn best_combined_mapq_leaves_unique_primary_even_if_lower_quality() {
        let mut hits = HitsForInsert::default();
        hits.addFirstOfPairOrFragment(Some(read(0, 1, 11, None)));
        hits.addFirstOfPairOrFragment(Some(read(0x100, 50, 12, None)));
        let mut strategy = BestMapqPrimaryAlignmentSelectionStrategy::default();
        strategy.pickPrimaryAlignment(Some(&mut hits)).unwrap();
        assert_eq!(hits.getIndexOfEarliestPrimary(), 0);
        hits.firstOfPairOrFragment[1]
            .as_ref()
            .unwrap()
            .borrow_mut()
            .setSecondaryAlignment(false);
        strategy.pickPrimaryAlignment(Some(&mut hits)).unwrap();
        assert_eq!(hits.getIndexOfEarliestPrimary(), 1);
    }

    #[test]
    fn earliest_uses_offset_from_reverse_end_and_rejects_all_unmapped() {
        let mut hits = HitsForInsert::default();
        let mut strategy = EarliestFragmentPrimaryAlignmentSelectionStrategy::default();
        let first = read(0, 55, 100, None);
        first.borrow_mut().setCigarString("1S3M");
        let reverse = read(16, 1, 100, None);
        reverse.borrow_mut().setCigarString("1S3M");
        hits.addFirstOfPairOrFragment(Some(first));
        hits.addFirstOfPairOrFragment(Some(reverse));
        strategy.pickPrimaryAlignment(Some(&mut hits)).unwrap();
        assert_eq!(hits.getIndexOfEarliestPrimary(), 1);
        hits.firstOfPairOrFragment = vec![Some(read(4, 0, 0, None))];
        let ex = strategy.pickPrimaryAlignment(Some(&mut hits)).unwrap_err();
        assert_eq!(ex.message.unwrap().to_string(), "bound must be positive");
    }

    #[test]
    fn distant_pair_prefers_widest_span_before_highest_mapq() {
        let mut hits = HitsForInsert::default();
        for (q, start) in [(40, 100), (5, 90)] {
            hits.addFirstOfPairOrFragment(Some(read(65, q, start, None)));
        }
        for (q, start) in [(40, 150), (5, 175)] {
            hits.addSecondOfPair(Some(read(129, q, start, None)));
        }
        let mut strategy = MostDistantPrimaryAlignmentSelectionStrategy::default();
        strategy.pickPrimaryAlignment(Some(&mut hits)).unwrap();
        assert_eq!(
            hits.getRepresentativeRead()
                .unwrap()
                .borrow()
                .getAlignmentStart(),
            90
        );
        assert_eq!(
            hits.getSecondOfPair(0)
                .unwrap()
                .unwrap()
                .borrow()
                .getAlignmentStart(),
            175
        );
        assert!(hits.secondOfPair[1].is_none());
        assert_eq!(hits.numHits(), 3);
    }
}
