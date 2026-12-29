//! Port of `picard/sam/markduplicates/MarkDuplicatesWithMateCigarIterator.java` (owner: T17).
use super::util::mark_queue::Buffer;
use super::util::{
    abstract_mark_duplicates_command_line_program::AbstractMarkDuplicatesCommandLineProgram as AbstractMark,
    library_id_generator::LibraryIdGenerator,
    mark_queue::{MarkQueue, QueueEnd},
    optical_duplicate_finder::OpticalDuplicateFinder,
    read_ends_for_mate_cigar::ReadEndsForMateCigar,
    sam_record_with_ordinal_and_set_duplicate_read_flag::SamRecordWithOrdinalAndSetDuplicateReadFlag as Ordinal,
};
use crate::helpers::{
    exceptions::{self, error, library_error, picard_error},
    lifecycle::{err_print, log},
};
use crate::picard::{
    cmdline::command_line_program::NativeResult, sam::duplication_metrics::DuplicationMetrics,
};
use ruhtsjdk::htsjdk::samtools::{Cigar, CigarOperator, SortOrder, util::Histogram};
use ruhtsjdk::htsjdk::samtools::{
    SAMFileHeader, SAMRecord, SAMRecordComparator, SAMRecordCoordinateComparator, SAMTag, SAMUtils,
    SamReadIterator, ScoringStrategy,
};
use rupicard_jdk::java::lang::throwable::JavaException;
use std::sync::Arc;
use std::{
    cell::{RefCell, RefMut},
    path::PathBuf,
    rc::Rc,
};
fn sam_buffer(msg: String) -> JavaException {
    let class = if msg == "maxRecordsInRamQueue must be >= 0" {
        "java.lang.IllegalArgumentException"
    } else {
        "htsjdk.samtools.SAMException"
    };
    error(class, &msg)
}
fn set_flag(rec: Option<&mut SAMRecord>, _: i64, duplicate: bool) {
    if let Some(rec) = rec {
        rec.setDuplicateReadFlag(duplicate)
    }
}
pub struct MarkDuplicatesWithMateCigarIterator<'a> {
    header: Arc<SAMFileHeader>,
    backing: SamReadIterator<'a>,
    ordinal: i64,
    remove_duplicates: bool,
    skip_missing: bool,
    missing: i64,
    unmapped_tail: bool,
    reference: i32,
    output: Buffer,
    queue: MarkQueue,
    ready: Option<SAMRecord>,
    pending: Option<SAMRecord>,
    libraries: LibraryIdGenerator,
    finder: OpticalDuplicateFinder,
    closed: bool,
}
#[allow(non_snake_case)]
impl<'a> MarkDuplicatesWithMateCigarIterator<'a> {
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        header: Arc<SAMFileHeader>,
        mut backing: SamReadIterator<'a>,
        finder: OpticalDuplicateFinder,
        strategy: impl Into<Option<ScoringStrategy>>,
        distance: i32,
        remove_duplicates: bool,
        skip_missing: bool,
        max_ram: i32,
        block_size: i32,
        tmp_dirs: &[PathBuf],
    ) -> NativeResult<Self> {
        if header.getSortOrder() != SortOrder::coordinate {
            return Err(picard_error("picard.sam.markduplicates.MarkDuplicatesWithMateCigarIterator expects the input to be in coordinate sort order.").into());
        }
        let pending = backing.next().transpose()?;
        let output = Buffer::new(max_ram, block_size, tmp_dirs, header.clone(), set_flag);
        let strategy = strategy.into();
        let mut queue = MarkQueue::new(strategy);
        queue.defer_singletons = true;
        let libraries = LibraryIdGenerator::new(&header);
        if strategy == Some(ScoringStrategy::SUM_OF_BASE_QUALITIES) {
            return Err(picard_error("SUM_OF_BASE_QUALITIES not supported as this may cause inconsistencies across ends in a pair.  Please use a different scoring strategy.").into());
        }
        queue.setToMarkQueueMinimumDistance(distance);
        let mut result = Self {
            header,
            backing,
            ordinal: 0,
            remove_duplicates,
            skip_missing,
            missing: 0,
            unmapped_tail: false,
            reference: 0,
            output,
            queue,
            ready: None,
            pending,
            libraries,
            finder,
            closed: false,
        };
        result.ready = result.markDuplicatesAndGetTheNextAvailable()?;
        Ok(result)
    }
    pub fn logMemoryStats(&self) {
        log("MarkDuplicatesWithMateCigar").info([format!(
            "{}; output buffer size: {}; duplicate queue size: {}",
            super::mark_duplicates::memory_stats(),
            self.output.size(),
            self.queue.size()
        )]);
    }
    pub fn assertSorted(&mut self, sort: Option<SortOrder>) -> NativeResult<&mut Self> {
        if sort != Some(SortOrder::coordinate) {
            let name = sort.map_or("null", |s| s.name());
            return Err(error(
                "java.lang.IllegalStateException",
                format!("Cannot assort {name} when expecting coordinate sorted input"),
            )
            .into());
        }
        Ok(self)
    }
    pub fn hasNext(&self) -> bool {
        self.ready.is_some() || self.pending.is_some() || !self.output.isEmpty()
    }
    #[allow(clippy::should_implement_trait)]
    pub fn next(&mut self) -> NativeResult<SAMRecord> {
        if self.ready.is_none() {
            return Err(exceptions::without_message("java.util.NoSuchElementException").into());
        }
        // The Java iterator fetches and validates the next record before returning this one.
        let next = self.markDuplicatesAndGetTheNextAvailable()?;
        let current = std::mem::replace(&mut self.ready, next).unwrap();
        if let Some(other) = &self.ready
            && SAMRecordCoordinateComparator.fileOrderCompare(&current, other)? > 0
        {
            err_print!("Previous record: {}", current.getSAMString()?);
            err_print!("Current record:{}", other.getSAMString()?);
            return Err(picard_error("Records were not found coordinate sort order").into());
        }
        Ok(current)
    }
    fn ignoreDueToMissingMateCigar(
        &mut self,
        rec: SAMRecord,
    ) -> NativeResult<Option<(SAMRecord, Option<Cigar>)>> {
        if !rec.getReadPairedFlag() || rec.getMateUnmappedFlag()? {
            return Ok(Some((rec, None)));
        }
        // Keep the checked MC for this record only. Bad tags must still fail
        // before queue updates, even on reads that would be skipped later.
        if let Some(cigar) = SAMUtils::getMateCigar(&rec).map_err(library_error)? {
            return Ok(Some((rec, Some(cigar))));
        }
        {
            let mut m = Self::getMetrics(&self.header, &mut self.libraries, &rec)?;
            let count = if rec.isSecondaryOrSupplementary() {
                &mut m.secondary_or_supplementary_rds
            } else if rec.getReadUnmappedFlag() {
                &mut m.unmapped_reads
            } else if !rec.getReadPairedFlag() || rec.getMateUnmappedFlag()? {
                &mut m.unpaired_reads_examined
            } else {
                &mut m.read_pairs_examined
            };
            *count = count.wrapping_add(1);
        }
        if !self.skip_missing {
            let name = rec.tryGetReadName()?.unwrap_or("null");
            return Err(picard_error(format!(
                "Read {name} was mapped and had a mapped mate, but no mate cigar (\"MC\") tag."
            ))
            .into());
        }
        let index = self.ordinal;
        self.addRecordToTheOutputBuffer(rec)?;
        self.ordinal = self.ordinal.wrapping_add(1);
        self.output
            .setResultStateByOrdinal(index, false)
            .map_err(sam_buffer)?;
        self.missing = self.missing.wrapping_add(1);
        self.pending = self.backing.next().transpose()?;
        Ok(None)
    }
    fn nextIfRecordIsUnmappedAtEOF(&mut self, rec: SAMRecord) -> NativeResult<Option<SAMRecord>> {
        if self.unmapped_tail {
            self.pending = self.backing.next().transpose()?;
            if !rec.isSecondaryOrSupplementary() {
                let mut m = Self::getMetrics(&self.header, &mut self.libraries, &rec)?;
                m.unmapped_reads = m.unmapped_reads.wrapping_add(1);
            }
            if !self.output.isEmpty() {
                return Err(picard_error("Encountered unmapped reads at the end of the file, but the alignment start buffer was not empty.").into());
            }
            return Ok(Some(rec));
        }
        self.unmapped_tail = true;
        self.reference = self.header.getSequenceDictionary().size();
        self.pending = Some(rec);
        self.tryPollingTheToMarkQueue(true, None)?;
        self.markDuplicatesAndGetTheNextAvailable()
    }
    fn checkForMinimumDistanceFailure(&self, current: &QueueEnd) -> NativeResult<()> {
        if self.queue.isEmpty() {
            return Ok(());
        }
        let other = self.queue.peek()?;
        let o = other.borrow();
        let c = current.borrow();
        let minimum = self.queue.getToMarkQueueMinimumDistance();
        let diff = o.read1_coordinate.wrapping_sub(c.read1_coordinate);
        if o.read1_reference_index == c.read1_reference_index && minimum <= diff {
            let needed = diff.wrapping_sub(1);
            let owner = o
                .getRecord()?
                .ok_or_else(|| picard_error("Missing queue record"))?;
            let rec = owner.borrow();
            let message = if self.checkCigarForSkips(rec.getCigar()?) {
                let sam = rec.getSAMString()?;
                format!(
                    "Found a samRecordWithOrdinal with sufficiently large code length that we may have\n missed including it in an early duplicate marking iteration.  Alignment contains skipped reference bases (N's). If this is an\n RNAseq aligned bam, please use MarkDuplicates instead, as this tool does not work well with spliced reads.\n Minimum distance set to {minimum} but {needed} would be required.\nRecord was: {sam}"
                )
            } else {
                let sam = rec.getSAMString()?;
                err_print!("record #1: {sam}");
                let other = c
                    .getRecord()?
                    .ok_or_else(|| picard_error("Missing queue record"))?;
                err_print!("record #2: {}", other.borrow().getSAMString()?);
                format!(
                    "Found a samRecordWithOrdinal with sufficiently large clipping that we may have\n missed including it in an early duplicate marking iteration.  Please increase the minimum distance to at least {needed}bp\nto ensure it is considered (was {minimum}).\nRecord was: {sam}"
                )
            };
            return Err(picard_error(&message).into());
        }
        Ok(())
    }
    // Equivalence: EQP-MATE-LIBRARY
    fn markDuplicatesAndGetTheNextAvailable(&mut self) -> NativeResult<Option<SAMRecord>> {
        let header = self.header.clone();
        loop {
            if let Some(rec) = self.flush()? {
                return Ok(Some(rec));
            }
            if self.pending.is_none() {
                if self.queue.isEmpty() {
                    if self.output.isEmpty() {
                        return Ok(None);
                    }
                    // Java recursively re-enters this method with no possible progress.
                    return Err(exceptions::without_message("java.lang.StackOverflowError").into());
                }
                self.tryPollingTheToMarkQueue(true, None)?;
                self.reference = self.header.getSequenceDictionary().size();
                continue;
            }
            while let Some(mut rec) = self.pending.take() {
                let index = self.ordinal;
                rec.setDuplicateReadFlag(false);
                let Some((rec, mate_cigar)) = self.ignoreDueToMissingMateCigar(rec)? else {
                    continue;
                };
                let mut changed = false;
                let mut end = None;
                let mut queued_record = None;
                let mut mapped_library = None;
                if rec.getReadUnmappedFlag() {
                    if rec.getReferenceIndex()? == -1 {
                        return self.nextIfRecordIsUnmappedAtEOF(rec);
                    }
                    if !rec.isSecondaryOrSupplementary() {
                        let mut m = Self::getMetrics(&self.header, &mut self.libraries, &rec)?;
                        m.unmapped_reads = m.unmapped_reads.wrapping_add(1);
                    }
                } else {
                    if self.queue.getToMarkQueueMinimumDistance() == -1 {
                        self.queue.setToMarkQueueMinimumDistance(
                            rec.getReadLength().wrapping_mul(2).max(100),
                        );
                    }
                    // Both lookups read the same RG. Carry the library name
                    // across polling, but fetch the metrics row only after
                    // the output buffer has accepted the record.
                    let group = rec.castString(SAMTag::RG)?;
                    let id = self.libraries.id_for_group(group);
                    mapped_library = Some(LibraryIdGenerator::library_for_group(&header, group));
                    queued_record = Some(Rc::new(RefCell::new(rec.clone())));
                    let so = Rc::new(RefCell::new(Ordinal::with_record(
                        queued_record.clone(),
                        index,
                    )));
                    let item = Rc::new(RefCell::new(ReadEndsForMateCigar::with_mate_cigar(
                        self.header.as_ref(),
                        so,
                        &mut self.finder,
                        id,
                        mate_cigar.as_ref(),
                    )?));
                    self.checkForMinimumDistanceFailure(&item)?;
                    changed = self.tryPollingTheToMarkQueue(false, Some(&item))?;
                    end = Some(item);
                }
                self.pending = self.backing.next().transpose()?;
                // A mapped record is already retained by the queue. Use that copy for
                // metrics after handing the original to the output buffer.
                let queued_view;
                let rec = if let Some(handle) = &queued_record {
                    self.addRecordToTheOutputBuffer(rec)?;
                    queued_view = handle.borrow();
                    &*queued_view
                } else {
                    self.addRecordToTheOutputBuffer(rec.clone())?;
                    &rec
                };
                self.ordinal = self.ordinal.wrapping_add(1);
                {
                    let mut m = match mapped_library {
                        Some(name) => {
                            RefMut::map(self.libraries.row(name, false), |m| m.base_mut())
                        }
                        None => Self::getMetrics(&self.header, &mut self.libraries, rec)?,
                    };
                    if rec.isSecondaryOrSupplementary() || rec.getReadUnmappedFlag() {
                        self.output
                            .setResultStateByOrdinal(index, false)
                            .map_err(sam_buffer)?;
                        if rec.isSecondaryOrSupplementary() {
                            m.secondary_or_supplementary_rds =
                                m.secondary_or_supplementary_rds.wrapping_add(1);
                        }
                    } else {
                        let count = if !rec.getReadPairedFlag() || rec.getMateUnmappedFlag()? {
                            &mut m.unpaired_reads_examined
                        } else {
                            &mut m.read_pairs_examined
                        };
                        *count = count.wrapping_add(1);
                        self.queue.add(
                            end.expect("mapped read"),
                            &mut self.output,
                            Some(&mut m),
                        )?;
                    }
                }
                if changed && let Some(r) = self.flush()? {
                    return Ok(Some(r));
                }
            }
        }
    }
    pub fn remove(&self) -> NativeResult<()> {
        Err(exceptions::without_message("java.lang.UnsupportedOperationException").into())
    }
    pub fn close(&mut self) {
        self.backing.close();
        self.output.close();
        self.closed = true;
    }
    fn checkCigarForSkips(&self, cigar: &Cigar) -> bool {
        cigar
            .getCigarElements()
            .iter()
            .any(|e| e.getOperator() == CigarOperator::N)
    }
    fn enforceClosed(&self) -> NativeResult<()> {
        if !self.closed {
            return Err(
                picard_error("Calling a method that assumes the iterator is closed").into(),
            );
        }
        Ok(())
    }
    pub fn getNumRecordsWithNoMateCigar(&self) -> NativeResult<i64> {
        self.enforceClosed()?;
        Ok(self.missing)
    }
    pub fn getNumDuplicates(&self) -> NativeResult<i32> {
        self.enforceClosed()?;
        Ok(self.queue.getNumDuplicates())
    }
    pub fn getLibraryIdGenerator(&mut self) -> NativeResult<&mut LibraryIdGenerator> {
        self.enforceClosed()?;
        Ok(&mut self.libraries)
    }
    pub fn getOpticalDupesByLibraryId(&mut self) -> NativeResult<&mut Histogram<i16>> {
        self.enforceClosed()?;
        Ok(self.libraries.getOpticalDuplicatesByLibraryIdMap())
    }
    fn flush(&mut self) -> NativeResult<Option<SAMRecord>> {
        while !self.output.isEmpty() && self.output.canEmit().map_err(sam_buffer)? {
            let rec = self
                .output
                .next()
                .map_err(sam_buffer)?
                .takeRecord()
                .ok_or_else(|| picard_error("Missing buffered record"))?;
            if !self.remove_duplicates || !rec.getDuplicateReadFlag() {
                return Ok(Some(rec));
            }
        }
        Ok(None)
    }
    fn addRecordToTheOutputBuffer(&mut self, rec: SAMRecord) -> NativeResult<()> {
        let reference = rec.getReferenceIndex()?;
        if reference < self.reference {
            return Err(picard_error(format!(
                "Records out of order: {reference} < {}",
                self.reference
            ))
            .into());
        }
        if self.reference < reference {
            self.tryPollingTheToMarkQueue(true, None)?;
            self.reference = reference;
        }
        self.output
            .addRecord(rec, self.ordinal)
            .map_err(sam_buffer)?;
        Ok(())
    }
    // Equivalence: EQP-MATE-SINGLETON
    fn tryPollingTheToMarkQueue(
        &mut self,
        flush: bool,
        current: Option<&QueueEnd>,
    ) -> NativeResult<bool> {
        if !flush && current.is_none() {
            return Err(picard_error("Flush cannot be false and current be null").into());
        }
        if self.queue.isEmpty() {
            return Ok(false);
        }
        if self.output.isEmpty() {
            return Err(picard_error("0 < toMarkQueue && outputBuffer.isEmpty()").into());
        }
        let mut changed = false;
        while !self.queue.isEmpty() {
            if !flush {
                let end = current.unwrap().borrow();
                if self.reference == end.read1_reference_index
                    && end
                        .read1_coordinate
                        .wrapping_sub(self.queue.peek()?.borrow().read1_coordinate)
                        <= self.queue.getToMarkQueueMinimumDistance()
                {
                    break;
                }
            }
            let e = self.queue.poll(
                &mut self.output,
                &self.header,
                &mut self.finder,
                &mut self.libraries,
            )?;
            changed = true;
            if self.queue.shouldBeInLocations(&e)?
                && e.borrow()
                    .getRecord()?
                    .ok_or_else(|| picard_error("Missing queue record"))?
                    .borrow()
                    .getFirstOfPairFlag()?
            {
                if e.borrow().getLocationSet().is_none() {
                    // The finder cannot flag a singleton. Only the two
                    // size-one histograms change.
                    AbstractMark::addSingletonToCount(&mut self.libraries);
                    continue;
                }
                let locations = self.queue.getLocations(&e)?;
                let set = locations.borrow();
                if !set.is_empty() {
                    let mut list: Vec<_> = set.iter().map(|v| v.borrow().ends).collect();
                    AbstractMark::trackOpticalDuplicates(
                        &mut list,
                        None,
                        &self.finder,
                        &mut self.libraries,
                        &String::new,
                    )?;
                    for (member, item) in set.iter().zip(list) {
                        member.borrow_mut().is_optical_duplicate = item.is_optical_duplicate;
                    }
                }
            } else {
                // No further consumer. Release the back-reference held by the location set.
                e.borrow_mut().removeLocationSet();
            }
        }
        Ok(changed)
    }
    fn getMetrics<'m>(
        header: &SAMFileHeader,
        libraries: &'m mut LibraryIdGenerator,
        rec: &SAMRecord,
    ) -> NativeResult<RefMut<'m, DuplicationMetrics>> {
        let name = LibraryIdGenerator::getLibraryName(header, rec)?;
        Ok(RefMut::map(libraries.row(name, false), |m| m.base_mut()))
    }
}
