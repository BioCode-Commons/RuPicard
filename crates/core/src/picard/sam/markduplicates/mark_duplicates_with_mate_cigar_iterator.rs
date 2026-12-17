//! Port of `picard/sam/markduplicates/MarkDuplicatesWithMateCigarIterator.java` (owner: T17).

use super::util::{
    library_id_generator::Libraries,
    mark_queue::{self, Buffer, Queue},
    optical_duplicate_finder::Finder,
    read_ends_for_mate_cigar::{Pending, record_error, utils_error},
};
use crate::helpers::hts_records as hts;
use crate::picard::picard_exception::picard_exception;
use ruhtsjdk::htsjdk::samtools::{
    SAMFileHeader, SAMRecord, SAMRecordComparator, SAMRecordCoordinateComparator, SAMUtils,
    SamReadIterator, ScoringStrategy,
};
use rupicard_boundary::batch::Caps;
use rupicard_boundary::channel::{Channel, Fault, Transport};
use rupicard_boundary::value::Value;
use rupicard_boundary::wire::JavaString;
use rupicard_spi::runtime::{self, Stream};
use std::sync::Arc;

pub(crate) struct Settings {
    pub distance: i32,
    pub skip: bool,
    pub remove: bool,
    pub finder: Finder,
    pub scoring: ScoringStrategy,
    pub caps: Caps,
}

pub(crate) struct Marker<'a> {
    header: Arc<SAMFileHeader>,
    it: SamReadIterator<'a>,
    peek: Option<SAMRecord>,
    pub buffer: Buffer,
    pub queue: Queue,
    pub libraries: Libraries,
    pub missing: i64,
    pub settings: Settings,
    reference: i32,
    ordinal: i64,
    unmapped_tail: bool,
    warned: bool,
}

fn print<T: Transport>(
    ch: &mut Channel<T>,
    prefix: &str,
    rec: &SAMRecord,
) -> Result<String, Fault> {
    let sam = rec.getSAMString().map_err(|e| record_error(ch, e))?;
    runtime::print(
        ch,
        Stream::Err,
        &Value::Str(JavaString::of(&format!("{prefix}{sam}"))),
    )?;
    Ok(sam)
}

pub(crate) fn ordered<T: Transport>(
    ch: &mut Channel<T>,
    a: &SAMRecord,
    b: &SAMRecord,
) -> Result<(), Fault> {
    if SAMRecordCoordinateComparator
        .fileOrderCompare(a, b)
        .map_err(|e| record_error(ch, e))?
        > 0
    {
        print(ch, "Previous record: ", a)?;
        print(ch, "Current record:", b)?;
        return Err(picard_exception(
            ch,
            &JavaString::of("Records were not found coordinate sort order"),
        ));
    }
    Ok(())
}

impl<'a> Marker<'a> {
    pub fn new<T: Transport>(
        ch: &mut Channel<T>,
        header: Arc<SAMFileHeader>,
        mut it: SamReadIterator<'a>,
        buffer: Buffer,
        settings: Settings,
    ) -> Result<Self, Fault> {
        let peek = it.next().transpose().map_err(|e| hts::read_error(ch, e))?;
        if settings.scoring == ScoringStrategy::SUM_OF_BASE_QUALITIES {
            return Err(picard_exception(
                ch,
                &JavaString::of(
                    "SUM_OF_BASE_QUALITIES not supported as this may cause inconsistencies across ends in a pair.  Please use a different scoring strategy.",
                ),
            ));
        }
        Ok(Self {
            libraries: Libraries::new(&header),
            header,
            it,
            peek,
            buffer,
            settings,
            queue: Queue::default(),
            missing: 0,
            reference: 0,
            ordinal: 0,
            unmapped_tail: false,
            warned: false,
        })
    }

    fn distance<T: Transport>(&self, ch: &mut Channel<T>, current: &Pending) -> Result<(), Fault> {
        let Some(other) = self.queue.peek() else {
            return Ok(());
        };
        let minimum = self.settings.distance;
        let diff = other.end.first.1.wrapping_sub(current.end.first.1);
        if other.end.first.0 == current.end.first.0 && minimum <= diff {
            let needed = diff.wrapping_sub(1);
            let rec = &other.record;
            let message = if rec.getCigarString().is_some_and(|s| s.contains('N')) {
                let sam = rec.getSAMString().map_err(|e| record_error(ch, e))?;
                format!(
                    "Found a samRecordWithOrdinal with sufficiently large code length that we may have\n missed including it in an early duplicate marking iteration.  Alignment contains skipped reference bases (N's). If this is an\n RNAseq aligned bam, please use MarkDuplicates instead, as this tool does not work well with spliced reads.\n Minimum distance set to {minimum} but {needed} would be required.\nRecord was: {sam}"
                )
            } else {
                let sam = print(ch, "record #1: ", rec)?;
                print(ch, "record #2: ", &current.record)?;
                format!(
                    "Found a samRecordWithOrdinal with sufficiently large clipping that we may have\n missed including it in an early duplicate marking iteration.  Please increase the minimum distance to at least {needed}bp\nto ensure it is considered (was {minimum}).\nRecord was: {sam}"
                )
            };
            return Err(picard_exception(ch, &JavaString::of(&message)));
        }
        Ok(())
    }

    fn poll<T: Transport>(
        &mut self,
        ch: &mut Channel<T>,
        current: Option<&Pending>,
    ) -> Result<bool, Fault> {
        let mut changed = false;
        while let Some(head) = self.queue.peek() {
            if let Some(rec) = current
                && self.reference == rec.end.first.0
                && rec.end.first.1.wrapping_sub(head.end.first.1) <= self.settings.distance
            {
                break;
            }
            self.queue.poll(
                ch,
                &mut self.buffer,
                &mut self.libraries,
                &self.settings.finder,
                &self.settings.caps,
            )?;
            changed = true;
        }
        Ok(changed)
    }

    fn add<T: Transport>(
        &mut self,
        ch: &mut Channel<T>,
        rec: SAMRecord,
        reference: i32,
    ) -> Result<(), Fault> {
        if reference < self.reference {
            return Err(picard_exception(
                ch,
                &JavaString::of(&format!(
                    "Records out of order: {reference} < {}",
                    self.reference
                )),
            ));
        }
        if reference > self.reference {
            self.poll(ch, None)?;
            self.reference = reference;
        }
        self.buffer
            .addRecord(rec, self.ordinal)
            .map_err(Fault::Internal)?;
        self.ordinal = self.ordinal.wrapping_add(1);
        Ok(())
    }

    fn flush<T: Transport>(&mut self, ch: &mut Channel<T>) -> Result<Option<SAMRecord>, Fault> {
        while !self.buffer.isEmpty() && self.buffer.canEmit().map_err(Fault::Internal)? {
            let rec = self
                .buffer
                .next()
                .map_err(Fault::Internal)?
                .takeRecord()
                .ok_or_else(|| Fault::Internal("empty tracking buffer slot".into()))?;
            let duplicate = rec.getDuplicateReadFlag();
            // Score each read once, including reads suppressed by removal.
            self.libraries
                .record(&rec, duplicate)
                .map_err(|e| record_error(ch, e))?;
            if !self.settings.remove || !duplicate {
                return Ok(Some(rec));
            }
        }
        Ok(None)
    }

    /// The queue can decide flags out of ordinal order. Poll only at the
    /// distance, reference and EOF boundaries used by the Picard iterator.
    pub fn next<T: Transport>(&mut self, ch: &mut Channel<T>) -> Result<Option<SAMRecord>, Fault> {
        if let Some(rec) = self.flush(ch)? {
            return Ok(Some(rec));
        }
        while let Some(mut rec) = self.peek.take() {
            rec.setDuplicateReadFlag(false);
            let reference = rec.getReferenceIndex().map_err(|e| record_error(ch, e))?;
            let index = self.ordinal;
            if rec.getReadPairedFlag()
                && !rec.getMateUnmappedFlag().map_err(|e| record_error(ch, e))?
                && SAMUtils::getMateCigar(&rec)
                    .map_err(|e| utils_error(ch, e))?
                    .is_none()
            {
                if !self.settings.skip {
                    let name = rec.getReadName().unwrap_or("null");
                    return Err(picard_exception(
                        ch,
                        &JavaString::of(&format!(
                            "Read {name} was mapped and had a mapped mate, but no mate cigar (\"MC\") tag."
                        )),
                    ));
                }
                self.add(ch, rec, reference)?;
                mark_queue::mark(&mut self.buffer, index, false)?;
                self.missing = self.missing.wrapping_add(1);
                self.peek = self
                    .it
                    .next()
                    .transpose()
                    .map_err(|e| hts::read_error(ch, e))?;
                continue;
            }
            if rec.getReadUnmappedFlag() && reference == -1 {
                if !self.unmapped_tail {
                    self.unmapped_tail = true;
                    self.reference = self.header.getSequenceDictionary().size();
                    self.poll(ch, None)?;
                    if let Some(ready) = self.flush(ch)? {
                        self.peek = Some(rec);
                        return Ok(Some(ready));
                    }
                }
                self.peek = self
                    .it
                    .next()
                    .transpose()
                    .map_err(|e| hts::read_error(ch, e))?;
                if !rec.isSecondaryOrSupplementary() {
                    self.libraries
                        .record(&rec, false)
                        .map_err(|e| record_error(ch, e))?;
                }
                if !self.buffer.isEmpty() {
                    return Err(picard_exception(
                        ch,
                        &JavaString::of(
                            "Encountered unmapped reads at the end of the file, but the alignment start buffer was not empty.",
                        ),
                    ));
                }
                return Ok(Some(rec));
            }
            let mut changed = false;
            let pending = if rec.getReadUnmappedFlag() {
                None
            } else {
                if self.settings.distance == -1 {
                    self.settings.distance = rec.getReadLength().wrapping_mul(2).max(100);
                }
                let library = self.libraries.id(&rec).map_err(|e| record_error(ch, e))?;
                let item = Pending::new(
                    ch,
                    &self.header,
                    rec.clone(),
                    index,
                    library,
                    &mut self.warned,
                )?;
                self.distance(ch, &item)?;
                changed = self.poll(ch, Some(&item))?;
                (!rec.isSecondaryOrSupplementary()).then_some(item)
            };
            self.peek = self
                .it
                .next()
                .transpose()
                .map_err(|e| hts::read_error(ch, e))?;
            self.add(ch, rec, reference)?;
            if let Some(item) = pending {
                self.queue
                    .add(ch, &mut self.buffer, item, self.settings.scoring)?;
            } else {
                mark_queue::mark(&mut self.buffer, index, false)?;
            }
            if changed && let Some(ready) = self.flush(ch)? {
                return Ok(Some(ready));
            }
        }
        self.poll(ch, None)?;
        let ready = self.flush(ch)?;
        if ready.is_none() && !self.buffer.isEmpty() {
            return Err(Fault::Internal("unresolved tracking buffer at EOF".into()));
        }
        Ok(ready)
    }

    pub fn close(&mut self) {
        self.it.close();
        self.buffer.close();
    }
}
