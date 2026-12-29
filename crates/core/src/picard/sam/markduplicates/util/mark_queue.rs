//! Port of `picard/sam/markduplicates/util/MarkQueue.java` (owner: T17).
use crate::helpers::exceptions::{self, error, null, picard_error, record_error};
use ruhtsjdk::htsjdk::samtools::{SAMRecord, ScoringStrategy, util::SamRecordTrackingBuffer};
pub type Buffer = SamRecordTrackingBuffer<fn(Option<&mut SAMRecord>, i64, bool)>;
use super::{
    library_id_generator::LibraryIdGenerator,
    optical_duplicate_finder::OpticalDuplicateFinder,
    physical_location_for_mate_cigar_set::PhysicalLocationForMateCigarSet,
    read_ends::ReadEnds,
    read_ends_for_mate_cigar::{MateReadSet, ReadEndsForMateCigar},
};
use crate::picard::sam::duplication_metrics::DuplicationMetrics;
use ruhtsjdk::htsjdk::samtools::{
    DuplicateScoringStrategy, SAMFileHeader, SAMTag, SAMUtils, SAMUtilsError, util::JavaComparable,
};
use rupicard_jdk::java::{
    lang::throwable::{JResult, JavaException},
    util::comparator_tree::ComparatorTree,
};
use std::{cell::RefCell, rc::Rc};

pub type QueueEnd = Rc<RefCell<ReadEndsForMateCigar>>;

fn utils_exception(e: SAMUtilsError) -> JavaException {
    match e {
        SAMUtilsError::Record(e) => record_error(e),
        _ => error(e.className(), e.getMessage()),
    }
}
fn record(end: &ReadEndsForMateCigar) -> JResult<Rc<RefCell<SAMRecord>>> {
    end.getRecord()?
        .ok_or_else(|| null("ReadEndsForMateCigar.getRecord() returned null"))
}
fn set_result(output: &mut Buffer, end: &QueueEnd, duplicate: bool) -> JResult<()> {
    let key = end
        .borrow()
        .getSamRecordIndex()
        .ok_or_else(|| null("Missing record ordinal"))?;
    output
        .setResultStateByOrdinal(key.borrow().getRecordOrdinal(), duplicate)
        .map_err(|msg| error("htsjdk.samtools.SAMException", &msg))
}
fn first_key(lhs: &ReadEndsForMateCigar, rhs: &ReadEndsForMateCigar) -> i32 {
    let mut result = i32::from(lhs.library_id) - i32::from(rhs.library_id);
    if result == 0 {
        result = lhs
            .read1_reference_index
            .wrapping_sub(rhs.read1_reference_index);
    }
    if result == 0 {
        result = lhs.read1_coordinate.wrapping_sub(rhs.read1_coordinate);
    }
    if result == 0 {
        result = i32::from(rhs.orientation) - i32::from(lhs.orientation);
    }
    result
}
fn second_key(lhs: &ReadEndsForMateCigar, rhs: &ReadEndsForMateCigar) -> i32 {
    let result = lhs
        .read2_reference_index
        .wrapping_sub(rhs.read2_reference_index);
    if result == 0 {
        lhs.read2_coordinate.wrapping_sub(rhs.read2_coordinate)
    } else {
        result
    }
}
pub struct MarkQueueComparator;
impl MarkQueueComparator {
    pub fn compare(lhs: &ReadEndsForMateCigar, rhs: &ReadEndsForMateCigar) -> i32 {
        let result = first_key(lhs, rhs);
        if result == 0 {
            second_key(lhs, rhs)
        } else {
            result
        }
    }
}
fn order(a: &QueueEnd, b: &QueueEnd) -> i32 {
    MarkQueueComparator::compare(&a.borrow(), &b.borrow())
}
pub struct ReadEndsMCComparator {
    strategy: Option<ScoringStrategy>,
}
impl ReadEndsMCComparator {
    pub fn new(strategy: impl Into<Option<ScoringStrategy>>) -> Self {
        Self {
            strategy: strategy.into(),
        }
    }
    pub fn compare(&self, lhs: &ReadEndsForMateCigar, rhs: &ReadEndsForMateCigar) -> JResult<i32> {
        self.compare_with_names(lhs, rhs, None)
    }
    fn compare_with_names(
        &self,
        lhs: &ReadEndsForMateCigar,
        rhs: &ReadEndsForMateCigar,
        same_group_names: Option<(&str, &str)>,
    ) -> JResult<i32> {
        let mut result = first_key(lhs, rhs);
        if result != 0 {
            return Ok(result);
        }
        if lhs.isPaired()? != rhs.isPaired()? {
            return Ok(if lhs.isPaired()? { -1 } else { 1 });
        }
        result = i32::from(lhs.has_unmapped) - i32::from(rhs.has_unmapped);
        if result == 0 {
            result = second_key(lhs, rhs);
        }
        if result == 0 {
            let left = record(lhs)?;
            let right = record(rhs)?;
            let strategy = self.strategy.ok_or_else(||null(r#"Cannot invoke "htsjdk.samtools.DuplicateScoringStrategy$ScoringStrategy.ordinal()" because "scoringStrategy" is null"#))?;
            result = if let Some((a, b)) = same_group_names {
                // compareWithMate scores right first. With equal RG prefixes,
                // Java's UTF-16 comparison of canonical names reduces to the
                // unprefixed names, including the exact nonzero difference.
                let r = DuplicateScoringStrategy::computeDuplicateScoreWithMate(
                    &right.borrow(),
                    strategy,
                    true,
                )
                .map_err(record_error)?;
                let l = DuplicateScoringStrategy::computeDuplicateScoreWithMate(
                    &left.borrow(),
                    strategy,
                    true,
                )
                .map_err(record_error)?;
                let delta = i32::from(r) - i32::from(l);
                if delta == 0 {
                    a.javaCompareTo(b)
                } else {
                    delta
                }
            } else {
                DuplicateScoringStrategy::compareWithMate(
                    &left.borrow(),
                    &right.borrow(),
                    strategy,
                    true,
                )
                .map_err(record_error)?
            };
        }
        if result == 0 && same_group_names.is_none() {
            let a = lhs.getRecordReadName()?;
            let b = rhs.getRecordReadName()?;
            result = a
                .as_deref()
                .ok_or_else(|| null("Read name is null"))?
                .javaCompareTo(b.as_deref().ok_or_else(|| null("Read name is null"))?);
        }
        // The original returns a nonzero value even for the same paired end.
        if result == 0 && lhs.isPaired()? && rhs.isPaired()? && lhs.getSamRecordIndex().is_some() {
            result = if record(lhs)?
                .borrow()
                .getFirstOfPairFlag()
                .map_err(record_error)?
            {
                -1
            } else {
                1
            };
        }
        Ok(result)
    }
}

pub struct MarkQueue {
    minimum_distance: i32,
    duplicates: i32,
    primary: ComparatorTree<QueueEnd>,
    mates: ComparatorTree<QueueEnd>,
    comparator: ReadEndsMCComparator,
    scratch: Option<QueueEnd>,
    // Only the private iterator can guarantee that no other caller sees
    // or edits the location of a queued end before the next comparison.
    pub(crate) defer_singletons: bool,
}
#[allow(non_snake_case)]
impl MarkQueue {
    pub fn new(strategy: impl Into<Option<ScoringStrategy>>) -> Self {
        Self {
            minimum_distance: -1,
            duplicates: 0,
            primary: ComparatorTree::new(),
            mates: ComparatorTree::new(),
            comparator: ReadEndsMCComparator::new(strategy),
            scratch: None,
            defer_singletons: false,
        }
    }
    pub fn getNumDuplicates(&self) -> i32 {
        self.duplicates
    }
    pub fn size(&self) -> i32 {
        (self.primary.len() as i32).wrapping_add(self.mates.len() as i32)
    }
    pub fn isEmpty(&self) -> bool {
        self.primary.is_empty()
    }
    pub fn setToMarkQueueMinimumDistance(&mut self, distance: i32) {
        self.minimum_distance = distance;
    }
    pub fn getToMarkQueueMinimumDistance(&self) -> i32 {
        self.minimum_distance
    }
    pub fn shouldBeInLocations(&self, current: &QueueEnd) -> JResult<bool> {
        let end = current.borrow();
        Ok(end.isPaired()? && end.has_unmapped == 0)
    }
    pub fn getLocations(&self, current: &QueueEnd) -> JResult<MateReadSet> {
        if !self.shouldBeInLocations(current)? {
            return Err(picard_error("Not implemented"));
        }
        current.borrow_mut().getReadEndSetForOpticalDuplicates()
    }
    pub fn peek(&self) -> JResult<QueueEnd> {
        self.primary
            .first()
            .cloned()
            .ok_or_else(|| exceptions::without_message("java.util.NoSuchElementException"))
    }
    fn updateDuplicationMetrics(
        &mut self,
        duplicate: &QueueEnd,
        metrics: Option<&mut DuplicationMetrics>,
    ) -> JResult<()> {
        let r = record(&duplicate.borrow())?;
        let r = r.borrow();
        let single = !r.getReadPairedFlag() || r.getMateUnmappedFlag().map_err(record_error)?;
        let m = metrics.ok_or_else(|| null("Duplication metrics are null"))?;
        let count = if single {
            &mut m.unpaired_read_duplicates
        } else {
            &mut m.read_pair_duplicates
        };
        *count = count.wrapping_add(1);
        self.duplicates = self.duplicates.wrapping_add(1);
        Ok(())
    }
    pub fn poll(
        &mut self,
        output: &mut Buffer,
        header: &SAMFileHeader,
        finder: &mut OpticalDuplicateFinder,
        libraries: &mut LibraryIdGenerator,
    ) -> JResult<QueueEnd> {
        let current=self.primary.poll_first().ok_or_else(||null(r#"Cannot invoke "picard.sam.markduplicates.util.ReadEndsForMateCigar.isPaired()" because "current" is null"#))?;
        if current.borrow().isPaired()? {
            if let Some(pair) = self.mates.get(&current, order).cloned() {
                set_result(output, &pair, false)?;
                self.mates.remove(&current, order);
            }
            {
                let c = current.borrow();
                if let Some(scratch) = &self.scratch {
                    // Keep the library of the first pair, just as the Java scratch object does.
                    let mut s = scratch.borrow_mut();
                    s.read1_reference_index = c.read1_reference_index;
                    s.read1_coordinate = c.read1_coordinate;
                } else {
                    let mut s = ReadEndsForMateCigar::new(
                        header,
                        c.getSamRecordIndex(),
                        finder,
                        c.library_id,
                    )?;
                    s.read2_reference_index = -1;
                    s.read2_coordinate = -1;
                    s.sam_record_with_ordinal = None;
                    self.scratch = Some(Rc::new(RefCell::new(s)));
                }
                self.scratch.as_ref().unwrap().borrow_mut().orientation = match c.orientation {
                    ReadEnds::FF | ReadEnds::FR | ReadEnds::F => ReadEnds::F,
                    _ => ReadEnds::R,
                };
            }
            let key = self.scratch.as_ref().unwrap();
            if let Some(fragment) = self.primary.get(key, order).cloned() {
                set_result(output, &fragment, true)?;
                self.primary.remove(key, order);
                let rec = record(&fragment.borrow())?;
                let name = LibraryIdGenerator::getLibraryName(header, &rec.borrow())
                    .map_err(record_error)?;
                let mut m = libraries.getMetricsByLibrary(name);
                self.updateDuplicationMetrics(&fragment, m.as_mut().map(|v| v.base_mut()))?;
            }
        }
        set_result(output, &current, false)?;
        Ok(current)
    }
    // Equivalence: EQP-MATE-SINGLETON
    pub fn add(
        &mut self,
        other: QueueEnd,
        output: &mut Buffer,
        mut metrics: Option<&mut DuplicationMetrics>,
    ) -> JResult<()> {
        let mut locations = None;
        let mut track = true;
        let mut duplicate = None;
        if let Some(current) = self.primary.get(&other, order).cloned() {
            // First collision. Restore the original singleton before any
            // replacement, even for two ends that share a read name.
            if self.defer_singletons
                && current.borrow().getLocationSet().is_none()
                && self.shouldBeInLocations(&current)?
            {
                let mut set = PhysicalLocationForMateCigarSet::new();
                set.add(&current)?;
                current
                    .borrow_mut()
                    .setLocationSet(Rc::new(RefCell::new(set)));
            }
            let (comparison, same_name) = {
                let new_handle = record(&other.borrow())?;
                let new_record = new_handle.borrow();
                let new_group = new_record
                    .castString(SAMTag::RG)
                    .map_err(|e| utils_exception(e.into()))?;
                let new_name = new_record.tryGetReadName().map_err(record_error)?;
                let old_handle = record(&current.borrow())?;
                let old_record = old_handle.borrow();
                let old_group = old_record
                    .castString(SAMTag::RG)
                    .map_err(|e| utils_exception(e.into()))?;
                let old_name = old_record.tryGetReadName().map_err(record_error)?;
                if let (true, Some(a), Some(b)) = (old_group == new_group, old_name, new_name) {
                    (
                        self.comparator.compare_with_names(
                            &current.borrow(),
                            &other.borrow(),
                            Some((a, b)),
                        )?,
                        a == b,
                    )
                } else {
                    // Different groups can still yield identical names when
                    // a colon appears inside an ID. Keep null handling too.
                    let other_name =
                        SAMUtils::getCanonicalRecordName(&new_record).map_err(utils_exception)?;
                    let current_name =
                        SAMUtils::getCanonicalRecordName(&old_record).map_err(utils_exception)?;
                    let comparison = self
                        .comparator
                        .compare(&current.borrow(), &other.borrow())?;
                    let name = current_name.as_deref().ok_or_else(|| {
                        null(r#"Cannot invoke "String.equals(Object)" because "currentName" is null"#)
                    })?;
                    (comparison, Some(name) == other_name.as_deref())
                }
            };
            if same_name {
                if comparison > 0 {
                    self.primary.remove(&current, order);
                    self.primary.insert(other.clone(), order);
                    self.mates.insert(current.clone(), order);
                    if self.shouldBeInLocations(&other)? {
                        let set = current
                            .borrow_mut()
                            .removeLocationSet()
                            .ok_or_else(|| null("Location set is null"))?;
                        set.borrow_mut().replace(&current, &other)?;
                        other.borrow_mut().setLocationSet(set);
                        track = false;
                    }
                } else {
                    self.mates.insert(other.clone(), order);
                    if self.shouldBeInLocations(&current)? {
                        track = false;
                    }
                }
            } else if comparison > 0 {
                locations = if self.shouldBeInLocations(&current)? {
                    current.borrow_mut().removeLocationSet()
                } else {
                    Some(Rc::new(
                        RefCell::new(PhysicalLocationForMateCigarSet::new()),
                    ))
                };
                other.borrow_mut().setLocationSet(locations.clone());
                self.primary.remove(&current, order);
                self.primary.insert(other.clone(), order);
                if let Some(pair) = self.mates.remove(&current, order) {
                    set_result(output, &pair, true)?;
                    self.updateDuplicationMetrics(&pair, metrics.as_deref_mut())?;
                }
                duplicate = Some(current);
            } else {
                if self.shouldBeInLocations(&current)? {
                    locations = current.borrow().getLocationSet();
                }
                duplicate = Some(other.clone());
            }
        } else {
            if self.shouldBeInLocations(&other)? {
                if self.defer_singletons {
                    // This end itself represents the one-member location set.
                    self.primary.insert(other, order);
                    return Ok(());
                }
                locations = Some(Rc::new(
                    RefCell::new(PhysicalLocationForMateCigarSet::new()),
                ));
                other.borrow_mut().setLocationSet(locations.clone());
            }
            self.primary.insert(other.clone(), order);
        }
        let handle = record(&other.borrow())?;
        let rec = handle.borrow();
        if rec.getReadPairedFlag()
            && !rec.getReadUnmappedFlag()
            && !rec.getMateUnmappedFlag().map_err(record_error)?
            && track
        {
            let Some(set) = locations else {
                return Err(picard_error(format!(
                    "location nonDuplicateReadEndsSet was null: {}",
                    rec.getSAMString().map_err(record_error)?
                )));
            };
            set.borrow_mut().add(&other)?;
        }
        if let Some(loser) = duplicate {
            set_result(output, &loser, true)?;
            self.updateDuplicationMetrics(&loser, metrics)?;
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::super::sam_record_with_ordinal_and_set_duplicate_read_flag::SamRecordWithOrdinalAndSetDuplicateReadFlag as Ordinal;
    use super::*;
    use ruhtsjdk::htsjdk::samtools::{SAMReadGroupRecord, SAMSequenceRecord, SAMTagValue};
    use std::sync::Arc;

    fn set_flag(record: Option<&mut SAMRecord>, _: i64, duplicate: bool) {
        if let Some(record) = record {
            record.setDuplicateReadFlag(duplicate);
        }
    }

    /// A queue with the output buffer and the metrics that belong to it
    struct Side {
        queue: MarkQueue,
        output: Buffer,
        finder: OpticalDuplicateFinder,
        libraries: LibraryIdGenerator,
        metrics: DuplicationMetrics,
    }

    impl Side {
        fn new(header: &Arc<SAMFileHeader>, defer: bool) -> Self {
            let mut queue = MarkQueue::new(ScoringStrategy::TOTAL_MAPPED_REFERENCE_LENGTH);
            queue.defer_singletons = defer;
            let dirs = [std::env::temp_dir()];
            Self {
                queue,
                output: Buffer::new(100_000, 100, &dirs, header.clone(), set_flag),
                finder: OpticalDuplicateFinder::default(),
                libraries: LibraryIdGenerator::new(header),
                metrics: DuplicationMetrics::default(),
            }
        }
        fn add(&mut self, header: &SAMFileHeader, record: &SAMRecord, ordinal: i64) {
            self.output.addRecord(record.clone(), ordinal).unwrap();
            let handle = Rc::new(RefCell::new(record.clone()));
            let ordinal = Rc::new(RefCell::new(Ordinal::with_record(Some(handle), ordinal)));
            let end = ReadEndsForMateCigar::new(header, ordinal, &mut self.finder, 1).unwrap();
            let end = Rc::new(RefCell::new(end));
            self.queue
                .add(end, &mut self.output, Some(&mut self.metrics))
                .unwrap();
        }
        /// The next end, with the ends at its location. One without a set stands for itself.
        fn poll(&mut self, header: &SAMFileHeader) -> (i64, Vec<i64>) {
            let (output, finder) = (&mut self.output, &mut self.finder);
            let end = self
                .queue
                .poll(output, header, finder, &mut self.libraries)
                .unwrap();
            let ordinal = |end: &QueueEnd| {
                let index = end.borrow().getSamRecordIndex().unwrap();
                index.borrow().getRecordOrdinal()
            };
            let mut members = Vec::new();
            if self.queue.shouldBeInLocations(&end).unwrap() {
                let deferred = end.borrow().getLocationSet().is_none();
                members = if deferred {
                    vec![ordinal(&end)]
                } else {
                    let set = self.queue.getLocations(&end).unwrap();
                    let set = set.borrow();
                    set.iter().map(ordinal).collect()
                };
            }
            (ordinal(&end), members)
        }
    }

    #[test]
    fn an_end_without_a_set_stands_for_a_set_of_itself() {
        let mut header = SAMFileHeader::new();
        header
            .addSequence(SAMSequenceRecord::new("chr", 10_000).unwrap())
            .unwrap();
        for id in ["a", "b"] {
            header.addReadGroup(SAMReadGroupRecord::new(id)).unwrap();
        }
        let header = Arc::new(header);
        let mut state = 5_u64;
        let mut below = |n: u64| {
            state = state
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1);
            (state >> 33) % n
        };
        let (mut alone, mut shared) = (0, 0);
        for _ in 0..400 {
            let mut sides = [false, true].map(|defer| Side::new(&header, defer));
            let count = 1 + below(40) as i64;
            for ordinal in 0..count {
                let mut record = SAMRecord::new(header.clone());
                record.setReadName(format!("m:1:1:{}:{}", below(6) * 60, below(3)).as_str());
                record.setReferenceName("chr").unwrap();
                record.setAlignmentStart(100 + below(3) as i32);
                let length = 10 + below(3) as usize;
                record.setReadBases(vec![b'A'; length]);
                record.setBaseQualities(vec![30; length]);
                record.setCigarString(format!("{length}M").as_str());
                // A pair, a read whose mate is not mapped, or a fragment
                let flags = [1 | 2, 1 | 2, 1 | 2, 1 | 8, 0][below(5) as usize];
                let end = if flags == 0 {
                    0
                } else {
                    [64, 128][below(2) as usize]
                };
                record.setFlags(flags | end | [0, 16][below(2) as usize]);
                if flags & 2 != 0 {
                    record.setMateReferenceName("chr").unwrap();
                    record.setMateAlignmentStart(100 + below(3) as i32);
                    record.setAttribute("MC", SAMTagValue::from("10M")).unwrap();
                }
                let group = ["a", "b"][below(2) as usize];
                record.setAttribute("RG", SAMTagValue::from(group)).unwrap();
                for side in &mut sides {
                    side.add(&header, &record, ordinal);
                }
                while below(12) == 0 && !sides[0].queue.isEmpty() {
                    let [one, other] = sides.each_mut().map(|side| side.poll(&header));
                    assert_eq!(one, other);
                }
            }
            while !sides[0].queue.isEmpty() {
                let [one, other] = sides.each_mut().map(|side| side.poll(&header));
                assert_eq!(one, other);
                alone += usize::from(one.1.len() == 1);
                shared += usize::from(one.1.len() > 1);
            }
            let [one, other] = sides.map(|mut side| {
                assert!(side.queue.isEmpty());
                let mut flags = Vec::new();
                while !side.output.isEmpty() && side.output.canEmit().unwrap() {
                    let record = side.output.next().unwrap().takeRecord().unwrap();
                    flags.push(record.getDuplicateReadFlag());
                }
                let metrics = side.metrics;
                (
                    flags,
                    side.queue.getNumDuplicates(),
                    side.queue.size(),
                    metrics.unpaired_read_duplicates,
                    metrics.read_pair_duplicates,
                )
            });
            assert_eq!(one, other);
        }
        assert!(alone > 500 && shared > 500, "{alone} {shared}");
    }
}
