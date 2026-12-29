//! Port of `picard/sam/MultiHitAlignedReadIterator.java` (owner: T20).
// Copyright (c) 2011 The Broad Institute. See licenses/picard-LICENSE.txt.
#![allow(non_snake_case)]

use super::{
    hits_for_insert::{HitsForInsert, RecordRef, failure, null, record_failure, state},
    primary_alignment_selection_strategy::PrimaryAlignmentSelectionStrategy,
};
use crate::helpers::{exceptions, jvm_heap};
use ruhtsjdk::htsjdk::samtools::{
    Cigar, CigarElement, CigarOperator as Op, SAMRecord as Read, SAMRecordQueryNameComparator,
    SAMUtils,
};
use rupicard_jdk::java::lang::throwable::ThrowableRef;

/// The input supplies a shared record or a null lookahead. A fallible input may
/// fail while fetching the next item, before the previous one is returned.
/// An error of the input keeps its class and its causes.
pub type JResult<T> = Result<T, ThrowableRef>;

pub trait MultiHitSource {
    fn pull(&mut self) -> JResult<Option<RecordRef>>;
    fn close(&mut self) -> JResult<()> {
        Ok(())
    }
}

impl MultiHitSource for std::vec::IntoIter<RecordRef> {
    fn pull(&mut self) -> JResult<Option<RecordRef>> {
        Ok(self.next())
    }
}

pub struct AlignmentFilter;

fn required_record<'a>(r: Option<&'a Read>, name: &str) -> JResult<&'a Read> {
    r.ok_or_else(|| null(&format!(r#"Cannot invoke "htsjdk.samtools.SAMRecord.getReadUnmappedFlag()" because "{name}" is null"#)).into())
}

fn unmapped(r: &Read) -> JResult<bool> {
    if r.getReadUnmappedFlag() {
        return Ok(true);
    }
    let cigar = r.getCigarOrNull().map_err(record_failure)?.ok_or_else(|| {
        null(r#"Cannot invoke "htsjdk.samtools.Cigar.getCigarElements()" because "cigar" is null"#)
    })?;
    Ok(SAMUtils::cigarMapsNoBasesToRef(cigar))
}

impl AlignmentFilter {
    pub fn filterOut(record: Option<&Read>) -> JResult<bool> {
        unmapped(required_record(record, "record")?)
    }

    pub fn filterOutPair(first: Option<&Read>, second: Option<&Read>) -> JResult<bool> {
        Ok(unmapped(required_record(first, "first")?)?
            && unmapped(required_record(second, "second")?)?)
    }
}

pub struct MultiHitAlignedReadIterator<'a> {
    source: &'a mut dyn MultiHitSource,
    primaryAlignmentSelectionStrategy: Option<&'a mut dyn PrimaryAlignmentSelectionStrategy>,
    // The two PeekableIterator instances surround FilteringSamIterator. The
    // slots share caller records, including changes made during a later pull.
    raw: Option<RecordRef>,
    filtered: Option<RecordRef>,
    peek: Option<RecordRef>,
    theNext: Option<HitsForInsert>,
}

impl<'a> MultiHitAlignedReadIterator<'a> {
    pub fn new(
        querynameOrderIterator: Option<&'a mut dyn MultiHitSource>,
        primaryAlignmentSelectionStrategy: Option<&'a mut dyn PrimaryAlignmentSelectionStrategy>,
    ) -> JResult<Self> {
        let source = querynameOrderIterator.ok_or_else(|| {
            null(r#"Cannot invoke "java.util.Iterator.hasNext()" because "this.iterator" is null"#)
        })?;
        let raw = source.pull()?;
        let mut it = Self {
            source,
            primaryAlignmentSelectionStrategy,
            raw,
            filtered: None,
            peek: None,
            theNext: None,
        };
        it.filtered = it.find_passing()?;
        it.peek = it.take_filtered()?;
        it.advance()?;
        Ok(it)
    }

    fn find_passing(&mut self) -> JResult<Option<RecordRef>> {
        while self.raw.is_some() {
            // Assign only after a successful read, so an exception leaves the
            // current lookahead visible to a retry.
            let replacement = self.source.pull()?;
            let rec =
                std::mem::replace(&mut self.raw, replacement).expect("raw slot was populated");
            if !AlignmentFilter::filterOut(Some(&rec.borrow()))? {
                return Ok(Some(rec));
            }
        }
        Ok(None)
    }

    fn take_filtered(&mut self) -> JResult<Option<RecordRef>> {
        if self.filtered.is_none() {
            return Ok(None);
        }
        let replacement = self.find_passing()?;
        Ok(std::mem::replace(&mut self.filtered, replacement))
    }

    pub fn close(&mut self) -> JResult<()> {
        match self.source.close() {
            Err(e) if exceptions::is_subclass(e.class(), "java.io.IOException") => Ok(()),
            other => other,
        }
    }

    pub fn hasNext(&self) -> bool {
        self.theNext.is_some()
    }

    #[allow(clippy::should_implement_trait)]
    pub fn next(&mut self) -> JResult<HitsForInsert> {
        let previous = self
            .theNext
            .take()
            .ok_or_else(|| failure("java.util.NoSuchElementException", None))?;
        if let Err(e) = self.advance() {
            // If advance assigned an empty group before failing, that group
            // replaces the prior one even though next() did not return.
            if self.theNext.is_none() {
                self.theNext = Some(previous)
            }
            return Err(e);
        }
        Ok(previous)
    }

    pub fn advance(&mut self) -> JResult<()> {
        while self.peek.is_some() {
            let hits = self.nextMaybeEmpty()?;
            let nonempty = hits.numHits() > 0;
            self.theNext = Some(hits);
            if nonempty {
                return Ok(());
            }
        }
        self.theNext = None;
        Ok(())
    }

    pub fn nextMaybeEmpty(&mut self) -> JResult<HitsForInsert> {
        let read_name = self
            .peek
            .as_ref()
            .ok_or_else(|| state(None))?
            .borrow()
            .tryGetReadName()
            .map_err(record_failure)?
            .map(str::to_owned);
        let mut hits = HitsForInsert::default();
        let mut paired = None;
        loop {
            let replacement = self.take_filtered()?;
            let record = std::mem::replace(&mut self.peek, replacement).expect("nonempty peek");
            Self::replaceHardWithSoftClips(Some(&mut record.borrow_mut()))?;
            let rec = record.borrow();
            if let Some(other) = &self.peek {
                let next = other.borrow();
                let a = rec.tryGetReadName().map_err(record_failure)?.ok_or_else(|| {
                    null(r#"Cannot invoke "String.compareTo(String)" because "readName1" is null"#)
                })?;
                let b = next
                    .tryGetReadName()
                    .map_err(record_failure)?
                    .ok_or_else(|| {
                        null(r#"Cannot read field "value" because "<parameter1>" is null"#)
                    })?;
                if SAMRecordQueryNameComparator::compareReadNames(a, b) > 0 {
                    let left = rec.toString().map_err(record_failure)?;
                    let right = next.toString().map_err(record_failure)?;
                    return Err(state(Some(&format!(
                        "Underlying iterator is not queryname sorted: {left} > {right}"
                    )))
                    .into());
                }
            }
            let name = read_name.as_deref().unwrap_or("null");
            if *paired.get_or_insert(rec.getReadPairedFlag()) != rec.getReadPairedFlag() {
                return Err(failure(
                    "picard.PicardException",
                    Some(&format!(
                        "Got a mix of paired and unpaired alignments for read {name}"
                    )),
                )
                .into());
            }
            let supplemental = rec.getSupplementaryAlignmentFlag();
            if !rec.getReadPairedFlag() || rec.getFirstOfPairFlag().map_err(record_failure)? {
                if supplemental {
                    hits.addSupplementalFirstOfPairOrFragment(Some(record.clone()))
                } else {
                    hits.addFirstOfPairOrFragment(Some(record.clone()))
                }
            } else if rec.getSecondOfPairFlag().map_err(record_failure)? {
                if supplemental {
                    hits.addSupplementalSecondOfPair(Some(record.clone()))
                } else {
                    hits.addSecondOfPair(Some(record.clone()))
                }
            } else {
                return Err(failure(
                    "picard.PicardException",
                    Some(&format!(
                        "Read is marked as pair but neither first or second: {name}"
                    )),
                )
                .into());
            }
            let Some(next) = &self.peek else { break };
            let next = next.borrow();
            if next.tryGetReadName().map_err(exceptions::record_error)? != read_name.as_deref() {
                break;
            }
        }
        if hits.numHits() <= 1 {
            for rec in [hits.getFirstOfPair(0)?, hits.getSecondOfPair(0)?]
                .into_iter()
                .flatten()
            {
                let mut r = rec.borrow_mut();
                r.setAttribute("HI", None)
                    .map_err(|e| failure(e.className(), e.getMessageOrNull()))?;
                r.setSecondaryAlignment(false);
            }
        } else {
            self.primaryAlignmentSelectionStrategy.as_deref_mut().ok_or_else(||null(
                r#"Cannot invoke "picard.sam.PrimaryAlignmentSelectionStrategy.pickPrimaryAlignment(picard.sam.HitsForInsert)" because "this.primaryAlignmentSelectionStrategy" is null"#))?
                .pickPrimaryAlignment(Some(&mut hits))?;
        }
        Ok(hits)
    }

    pub fn replaceHardWithSoftClips(rec: Option<&mut Read>) -> JResult<()> {
        let rec=rec.ok_or_else(||null(r#"Cannot invoke "htsjdk.samtools.SAMRecord.getReadUnmappedFlag()" because "rec" is null"#))?;
        if rec.getReadUnmappedFlag() {
            return Ok(());
        }
        let cigar=rec.getCigarOrNull().map_err(record_failure)?.ok_or_else(||null(
            r#"Cannot invoke "htsjdk.samtools.Cigar.isEmpty()" because the return value of "htsjdk.samtools.SAMRecord.getCigar()" is null"#))?;
        let elements = cigar.getCigarElements();
        if elements.is_empty() {
            return Ok(());
        }
        let last = elements.len() - 1;
        let hard = |at: usize| {
            if elements[at].getOperator() == Op::H {
                elements[at].getLength()
            } else {
                0
            }
        };
        let left = hard(0);
        let right = if last == 0 { 0 } else { hard(last) };
        let added = left.wrapping_add(right);
        if added <= 0 {
            return Ok(());
        }
        let raw=rec.tryGetReadBases().map_err(exceptions::record_error)?.ok_or_else(||null(
            r#"Cannot read the array length because the return value of "htsjdk.samtools.SAMRecord.getReadBases()" is null"#))?;
        let len = (raw.len() as i32).wrapping_add(added);
        let size = usize::try_from(len).map_err(|_| {
            failure(
                "java.lang.NegativeArraySizeException",
                Some(&len.to_string()),
            )
        })?;
        // One array for the bases and one for the qualities.
        jvm_heap::reserve(len, 2)?;
        let offset = left as usize;
        let mut bases = vec![b'N'; size];
        bases[offset..offset + raw.len()].copy_from_slice(raw);
        let mut quals = vec![2; size];
        let scores=rec.tryGetBaseQualities().map_err(exceptions::record_error)?.ok_or_else(||null(
            r#"Cannot read the array length because the return value of "htsjdk.samtools.SAMRecord.getBaseQualities()" is null"#))?;
        let end = offset + scores.len();
        if end > size {
            return Err(failure(
                "java.lang.ArrayIndexOutOfBoundsException",
                Some(&format!(
                    "arraycopy: last destination index {end} out of bounds for byte[{size}]"
                )),
            )
            .into());
        }
        quals[offset..end].copy_from_slice(scores);
        let mut revised = elements.to_vec();
        for (at, n) in [(0, left), (last, right)] {
            if n > 0 {
                revised[at] = CigarElement::new(n, Op::S)
                    .map_err(|e| failure("java.lang.IllegalArgumentException", Some(&e)))?
            }
        }
        rec.setReadBases(bases);
        rec.setBaseQualities(quals);
        rec.setCigar(Cigar::fromCigarElements(revised));
        Ok(())
    }

    pub fn remove(&self) -> JResult<()> {
        Err(failure("java.lang.UnsupportedOperationException", None).into())
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    use std::{cell::RefCell, rc::Rc};
    fn rec(name: &str, flags: i32, cigar: &str) -> RecordRef {
        let mut r = Read::new(None);
        r.setReadName(name);
        r.setFlags(flags);
        r.setCigarString(cigar);
        r.setReadString("ACT");
        r.setBaseQualities(vec![7, 8, 9]);
        Rc::new(RefCell::new(r))
    }
    #[test]
    fn lookahead_and_late_failure() {
        let a = rec("a", 256, "1H3M2H");
        let c = rec("c", 0, "3M1H");
        let mut input = vec![a.clone(), c.clone(), rec("b", 0, "3M")].into_iter();
        let mut it = MultiHitAlignedReadIterator::new(Some(&mut input), None).unwrap();
        assert_eq!(a.borrow().tryGetReadBases().unwrap(), Some(&b"NACTNN"[..]));
        assert_eq!(
            a.borrow().tryGetBaseQualities().unwrap(),
            Some(&[2, 7, 8, 9, 2, 2][..])
        );
        assert!(!a.borrow().isSecondaryAlignment());
        assert_eq!(c.borrow().tryGetCigarString().unwrap(), Some("3M1H"));
        assert_eq!(
            it.next().err().unwrap().class(),
            "java.lang.IllegalStateException"
        );
        assert_eq!(c.borrow().tryGetCigarString().unwrap(), Some("3M1S"));
        assert!(Rc::ptr_eq(
            &a,
            &it.next().unwrap().getFirstOfPair(0).unwrap().unwrap()
        ));
        assert!(it.hasNext());
        assert_eq!(
            it.next().unwrap().getReadName().unwrap().as_deref(),
            Some("b")
        );
        assert!(!it.hasNext());
    }
    #[test]
    fn single_hit_keeps_supplementary_and_discards_empty_groups() {
        let a = rec("a", 2048, "3M");
        let b = rec("b", 2113, "3M");
        let c = rec("b", 385, "3M");
        let mut input = vec![a, b.clone(), c.clone(), rec("c", 0, "3S")].into_iter();
        let mut it = MultiHitAlignedReadIterator::new(Some(&mut input), None).unwrap();
        let mut hits = it.next().unwrap();
        assert!(Rc::ptr_eq(
            &b,
            hits.getSupplementalFirstOfPairOrFragment()[0]
                .as_ref()
                .unwrap()
        ));
        assert!(Rc::ptr_eq(&c, &hits.getSecondOfPair(0).unwrap().unwrap()));
        assert!(!c.borrow().isSecondaryAlignment());
        assert!(!it.hasNext());
    }
    #[test]
    fn overlong_qualities_fail_before_changes() {
        let r = rec("a", 0, "2H3M");
        r.borrow_mut().setBaseQualities(vec![1; 5]);
        let e = MultiHitAlignedReadIterator::replaceHardWithSoftClips(Some(&mut r.borrow_mut()))
            .unwrap_err();
        assert_eq!(e.class(), "java.lang.ArrayIndexOutOfBoundsException");
        assert_eq!(r.borrow().tryGetReadBases().unwrap(), Some(&b"ACT"[..]));
        assert_eq!(r.borrow().tryGetCigarString().unwrap(), Some("2H3M"));
    }
    #[test]
    fn skip_unmapped_before_reading_cigar() {
        let unmapped = rec("u", 4, "bad");
        let mapped = rec("r", 0, "3M");
        assert!(!AlignmentFilter::filterOutPair(Some(&mapped.borrow()), None).unwrap());
        assert!(AlignmentFilter::filterOut(Some(&unmapped.borrow())).unwrap());
        assert!(
            AlignmentFilter::filterOutPair(Some(&unmapped.borrow()), Some(&unmapped.borrow()))
                .unwrap()
        );
    }
}
