//! Port of `picard/sam/markduplicates/util/MarkQueue.java` (owner: T17).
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
    DuplicateScoringStrategy, SAMFileHeader, SAMRecordError, SAMTag, SAMUtils, SAMUtilsError,
    util::JavaComparable,
};
use rupicard_jdk::java::{
    lang::throwable::{JResult, JavaException},
    util::comparator_tree::ComparatorTree,
};
use std::{cell::RefCell, rc::Rc};

pub type QueueEnd = Rc<RefCell<ReadEndsForMateCigar>>;

fn fault(class: &'static str, text: &str) -> JavaException {
    JavaException {
        class,
        message: Some(text.into()),
    }
}
fn picard(text: &str) -> JavaException {
    fault("picard.PicardException", text)
}
fn npe(text: &str) -> JavaException {
    fault("java.lang.NullPointerException", text)
}
fn record_exception(e: SAMRecordError) -> JavaException {
    JavaException {
        class: e.className(),
        message: e.getMessageOrNull().map(Into::into),
    }
}
fn utils_exception(e: SAMUtilsError) -> JavaException {
    match e {
        SAMUtilsError::Record(e) => record_exception(e),
        _ => fault(e.className(), &e.getMessage()),
    }
}
fn record(end: &ReadEndsForMateCigar) -> JResult<Rc<RefCell<SAMRecord>>> {
    end.getRecord()?
        .ok_or_else(|| npe("ReadEndsForMateCigar.getRecord() returned null"))
}
fn set_result(output: &mut Buffer, end: &QueueEnd, duplicate: bool) -> JResult<()> {
    let key = end
        .borrow()
        .getSamRecordIndex()
        .ok_or_else(|| npe("Missing record ordinal"))?;
    output
        .setResultStateByOrdinal(key.borrow().getRecordOrdinal(), duplicate)
        .map_err(|msg| fault("htsjdk.samtools.SAMException", &msg))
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
            let strategy = self.strategy.ok_or_else(||npe(r#"Cannot invoke "htsjdk.samtools.DuplicateScoringStrategy$ScoringStrategy.ordinal()" because "scoringStrategy" is null"#))?;
            result = if let Some((a, b)) = same_group_names {
                // compareWithMate scores right first. With equal RG prefixes,
                // Java's UTF-16 comparison of canonical names reduces to the
                // unprefixed names, including the exact nonzero difference.
                let r = DuplicateScoringStrategy::computeDuplicateScoreWithMate(
                    &right.borrow(),
                    strategy,
                    true,
                )
                .map_err(record_exception)?;
                let l = DuplicateScoringStrategy::computeDuplicateScoreWithMate(
                    &left.borrow(),
                    strategy,
                    true,
                )
                .map_err(record_exception)?;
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
                .map_err(record_exception)?
            };
        }
        if result == 0 && same_group_names.is_none() {
            let a = lhs.getRecordReadName()?;
            let b = rhs.getRecordReadName()?;
            result = a
                .as_deref()
                .ok_or_else(|| npe("Read name is null"))?
                .javaCompareTo(b.as_deref().ok_or_else(|| npe("Read name is null"))?);
        }
        // The original returns a nonzero value even for the same paired end.
        if result == 0 && lhs.isPaired()? && rhs.isPaired()? && lhs.getSamRecordIndex().is_some() {
            result = if record(lhs)?
                .borrow()
                .getFirstOfPairFlag()
                .map_err(record_exception)?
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
            return Err(picard("Not implemented"));
        }
        current.borrow_mut().getReadEndSetForOpticalDuplicates()
    }
    pub fn peek(&self) -> JResult<QueueEnd> {
        self.primary.first().cloned().ok_or(JavaException {
            class: "java.util.NoSuchElementException",
            message: None,
        })
    }
    fn updateDuplicationMetrics(
        &mut self,
        duplicate: &QueueEnd,
        metrics: Option<&mut DuplicationMetrics>,
    ) -> JResult<()> {
        let r = record(&duplicate.borrow())?;
        let r = r.borrow();
        let single = !r.getReadPairedFlag() || r.getMateUnmappedFlag().map_err(record_exception)?;
        let m = metrics.ok_or_else(|| npe("Duplication metrics are null"))?;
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
        let current=self.primary.poll_first().ok_or_else(||npe(r#"Cannot invoke "picard.sam.markduplicates.util.ReadEndsForMateCigar.isPaired()" because "current" is null"#))?;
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
                    .map_err(record_exception)?;
                let mut m = libraries.getMetricsByLibrary(name);
                self.updateDuplicationMetrics(&fragment, m.as_mut().map(|v| v.base_mut()))?;
            }
        }
        set_result(output, &current, false)?;
        Ok(current)
    }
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
            let (comparison, same_name) = {
                let new_handle = record(&other.borrow())?;
                let new_record = new_handle.borrow();
                let new_group = new_record
                    .getStringAttribute(SAMTag::RG)
                    .map_err(|e| utils_exception(e.into()))?;
                let new_name = new_record.getReadName();
                let old_handle = record(&current.borrow())?;
                let old_record = old_handle.borrow();
                let old_group = old_record
                    .getStringAttribute(SAMTag::RG)
                    .map_err(|e| utils_exception(e.into()))?;
                let old_name = old_record.getReadName();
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
                        npe(r#"Cannot invoke "String.equals(Object)" because "currentName" is null"#)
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
                            .ok_or_else(|| npe("Location set is null"))?;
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
            && !rec.getMateUnmappedFlag().map_err(record_exception)?
            && track
        {
            let Some(set) = locations else {
                return Err(picard(&format!(
                    "location nonDuplicateReadEndsSet was null: {}",
                    rec.getSAMString().map_err(record_exception)?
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
