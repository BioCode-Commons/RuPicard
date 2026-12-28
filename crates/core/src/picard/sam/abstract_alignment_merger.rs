//! Transfer supplied alignments to the original sequencing records.
// Copyright (c) 2009 The Broad Institute. See licenses/picard-LICENSE.txt.
#![allow(non_snake_case)]
use super::{
    hits_for_insert::{HitsForInsert, RecordRef, failure, null, state},
    merge_bam_alignment::MergeBamAlignment,
    multi_hit_aligned_read_iterator::{MultiHitAlignedReadIterator, MultiHitSource},
    primary_alignment_selection_strategy::PrimaryAlignmentSelectionStrategy,
};
use crate::helpers::hts_records3::{QuerySorter, RecordStream};
use ruhtsjdk::htsjdk::samtools::SamReaderType;
use ruhtsjdk::htsjdk::samtools::{
    Cigar, CigarElement, CigarOperator as Op, SAMFileWriter, SAMProgramRecord, SAMRecord as Read,
    SAMRecordComparator, SAMRecordCoordinateComparator, SAMRecordError,
    SAMRecordQueryNameComparator, SAMSequenceDictionary as Dictionary, SAMUtils, SAMUtilsError,
    SamPairUtil, SamReader, SortOrder,
    util::{CigarUtil, IOUtil},
};
use rupicard_jdk::java::lang::throwable::{JResult, JavaException};
use std::{cell::RefCell, rc::Rc, sync::Arc};

pub(super) fn picard(s: &str) -> JavaException {
    failure("picard.PicardException", Some(s))
}
pub(super) fn argument(s: String) -> JavaException {
    failure("java.lang.IllegalArgumentException", Some(&s))
}

pub trait AlignmentProvider {
    fn getDictionaryForMergedBam(&self, aligned: &Dictionary) -> NativeResult<Dictionary>;
    fn getQuerynameSortedAlignedRecords<F>(
        &self,
        base: &mut AbstractAlignmentMerger,
        visit: F,
    ) -> NativeResult<()>
    where
        F: FnOnce(
            &mut AbstractAlignmentMerger,
            &mut RecordStream<'_>,
            &Dictionary,
        ) -> NativeResult<()>;
    fn ignoreAlignment(&self, _sam: &Read) -> NativeResult<bool> {
        Ok(false)
    }
    fn isContaminant(&self, _hits: &HitsForInsert) -> NativeResult<bool> {
        Ok(false)
    }
}
struct AlignmentFilter<'a, 'b, P> {
    source: &'a mut RecordStream<'b>,
    provider: &'a P,
}
impl<P: AlignmentProvider> AlignmentFilter<'_, '_, P> {
    fn filterOut(&self, record: &Read) -> NativeResult<bool> {
        self.provider.ignoreAlignment(record)
    }
    #[allow(dead_code)]
    fn filterOutPair(&self, _first: &Read, _second: &Read) -> NativeResult<bool> {
        Err(failure(
            "java.lang.UnsupportedOperationException",
            Some("Paired SamRecordFilter not implemented!"),
        )
        .into())
    }
}
fn input_error(e: Box<dyn std::error::Error>) -> JavaException {
    if let Some(j) = e.downcast_ref::<JavaException>() {
        return j.clone();
    }
    if let Some(j) = e.downcast_ref::<SAMRecordError>() {
        return failure(j.className(), j.getMessageOrNull());
    }
    failure("htsjdk.samtools.SAMException", Some(&e.to_string()))
}
impl<P: AlignmentProvider> MultiHitSource for AlignmentFilter<'_, '_, P> {
    fn pull(&mut self) -> JResult<Option<RecordRef>> {
        while let Some(row) = self.source.next() {
            let r = row.map_err(input_error)?;
            if !self.filterOut(&r).map_err(input_error)? {
                return Ok(Some(Rc::new(RefCell::new(r))));
            }
        }
        Ok(None)
    }
}
enum Sink {
    Writer(Box<dyn SAMFileWriter>),
    Sorter(Box<QuerySorter>),
}
impl Sink {
    fn newWriter(w: Box<dyn SAMFileWriter>) -> Self {
        Self::Writer(w)
    }
    fn newSorter(s: QuerySorter) -> Self {
        Self::Sorter(Box::new(s))
    }
    fn add(&mut self, r: Read) -> NativeResult<()> {
        match self {
            Self::Writer(w) => w.addAlignment(r)?,
            Self::Sorter(s) => s.add(r)?,
        }
        Ok(())
    }
    fn close(&mut self) -> NativeResult<()> {
        // QuerySorter::consume calls doneAdding through SortingCollection::iterator.
        if let Self::Writer(w) = self {
            w.close()?;
        }
        Ok(())
    }
}
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct UnmappingReadStrategy {
    reset: bool,
    populate: bool,
    valid: bool,
}
impl UnmappingReadStrategy {
    pub const COPY_TO_TAG: Self = Self::new(false, true, true);
    pub const DO_NOT_CHANGE: Self = Self::new(false, false, true);
    pub const DO_NOT_CHANGE_INVALID: Self = Self::new(false, false, false);
    pub const MOVE_TO_TAG: Self = Self::new(true, true, true);
    pub const fn new(reset: bool, populate: bool, valid: bool) -> Self {
        Self {
            reset,
            populate,
            valid,
        }
    }
    pub fn isKeepValid(self) -> bool {
        self.valid
    }
    pub fn isResetMappingInformation(self) -> bool {
        self.reset
    }
    pub fn isPopulateOaTag(self) -> bool {
        self.populate
    }
}

pub struct AbstractAlignmentMerger {
    pub options: MergeBamAlignment,
    header: SAMFileHeader,
    program: Option<SAMProgramRecord>,
    walker: ReferenceSequenceFileWalker<'static>,
    pub inputIsRegularFile: bool,
    pub crossSpeciesReads: i32,
}
impl AbstractAlignmentMerger {
    pub fn new(mut cfg: MergeBamAlignment, pg: Option<SAMProgramRecord>) -> NativeResult<Self> {
        cfg.unmapping = UnmappingReadStrategy::DO_NOT_CHANGE;
        Self::newWithStrategy(cfg, pg)
    }
    pub fn newWithStrategy(
        mut cfg: MergeBamAlignment,
        pg: Option<SAMProgramRecord>,
    ) -> NativeResult<Self> {
        IOUtil::assertFileIsReadable(&cfg.unmapped)
            .map_err(|e| failure(e.className(), Some(e.getMessage())))?;
        IOUtil::assertFileIsWritable(&cfg.output)
            .map_err(|e| failure(e.className(), Some(e.getMessage())))?;
        let reference = cfg
            .io
            .reference
            .as_ref()
            .ok_or("Missing REFERENCE_SEQUENCE")?;
        IOUtil::assertFileIsReadable(reference)
            .map_err(|e| failure(e.className(), Some(e.getMessage())))?;
        let inputIsRegularFile = std::path::Path::new(&cfg.unmapped).is_file();
        let walker = ReferenceSequenceFileWalker::fromFile(reference)?;
        let mut header = SAMFileHeader::new();
        header.setSortOrder(SortOrder::coordinate);
        cfg.retain.retain(|tag| !cfg.remove.contains(tag));
        let mut value = Self {
            options: cfg,
            header,
            program: None,
            walker,
            inputIsRegularFile,
            crossSpeciesReads: 0,
        };
        if let Some(pg) = pg {
            value.setProgramRecord(pg)?;
        }
        Ok(value)
    }
    pub fn getAttributesToReverse(&self) -> &[String] {
        &self.options.reverse
    }
    pub fn setAttributesToReverse(&mut self, v: Vec<String>) {
        self.options.reverse = v;
    }
    pub fn getAttributesToReverseComplement(&self) -> &[String] {
        &self.options.revcomp
    }
    pub fn setAttributesToReverseComplement(&mut self, v: Vec<String>) {
        self.options.revcomp = v;
    }
    pub fn setMaxRecordsInRam(&mut self, max: i32) {
        self.options.io.max_records = Some(max);
    }
    pub fn setAddPGTagToReads(&mut self, v: bool) {
        self.options.add_pg = v;
    }
    fn maybeSetPgTag(&self, rec: &mut Read) -> NativeResult<()> {
        if self.options.add_pg
            && let Some(pg) = self.program.as_ref()
        {
            rec.setAttribute(
                "PG",
                pg.getProgramGroupId()
                    .map(|id| SAMTagValue::String(id.into())),
            )?;
        }
        Ok(())
    }
    pub fn getProgramRecord(&self) -> Option<&SAMProgramRecord> {
        self.program.as_ref()
    }
    pub fn setProgramRecord(&mut self, mut pg: SAMProgramRecord) -> NativeResult<()> {
        if self.program.is_some() {
            return Err(state(Some(
                "Cannot set program record more than once on alignment merger.",
            ))
            .into());
        }
        self.header.addProgramRecord(pg.clone()).map_err(argument)?;
        SAMUtils::chainSAMProgramRecord(&self.header, &mut pg)?;
        self.header.setProgramRecords([pg.clone()]);
        self.program = Some(pg);
        Ok(())
    }
    pub fn isReservedTag(tag: &str) -> bool {
        tag.chars()
            .next()
            .is_some_and(|c| c.is_lowercase() || matches!(c, 'X' | 'Y' | 'Z'))
    }
    pub fn getHeader(&self) -> &SAMFileHeader {
        &self.header
    }
    pub fn resetRefSeqFileWalker(&mut self) -> NativeResult<()> {
        self.walker = ReferenceSequenceFileWalker::fromFile(
            self.options
                .io
                .reference
                .as_ref()
                .ok_or("Missing REFERENCE_SEQUENCE")?,
        )?;
        Ok(())
    }
    pub fn isClipOverlappingReads(&self) -> bool {
        self.options.clip_overlap
    }
    pub fn setClipOverlappingReads(&mut self, v: bool) {
        self.options.clip_overlap = v;
    }
    pub fn setHardClipOverlappingReads(&mut self, v: bool) {
        self.options.hard_clip = v;
    }
    pub fn isKeepAlignerProperPairFlags(&self) -> bool {
        self.options.keep_proper
    }
    pub fn setKeepAlignerProperPairFlags(&mut self, v: bool) {
        self.options.keep_proper = v;
    }
    pub fn setIncludeSecondaryAlignments(&mut self, v: bool) {
        self.options.include_secondary = v;
    }
    pub fn close(&mut self) {
        let _ = self.walker.close();
    }
    pub fn setValuesFromAlignment(&self, r: &mut Read, a: &Read, safe: bool) -> NativeResult<()> {
        if !r.getReadUnmappedFlag() {
            return Err(picard("UNMAPPED_BAM contains mapped reads.  If you would like to use this file as the UNMAPPED_BAM, first revert it using RevertSam.").into());
        }
        for attr in a.getAttributes()? {
            if (!Self::isReservedTag(&attr.tag) || self.options.retain.contains(&attr.tag))
                && !self.options.remove.contains(&attr.tag)
            {
                r.setAttribute(attr.tag.as_str(), attr.value)?;
            }
        }
        r.setReadUnmappedFlag(a.getReadUnmappedFlag());
        r.setReferenceName(a.getReferenceName())?;
        r.setAlignmentStart(a.getAlignmentStart());
        r.setReadNegativeStrandFlag(a.getReadNegativeStrandFlag());
        r.setSecondaryAlignment(a.isSecondaryAlignment());
        r.setSupplementaryAlignmentFlag(a.getSupplementaryAlignmentFlag());
        if !a.getReadUnmappedFlag() {
            r.setCigar(a.getCigar()?.clone());
            r.setMappingQuality(a.getMappingQuality());
        }
        if r.getReadPairedFlag() {
            r.setProperPairFlag(a.getProperPairFlag()?);
        }
        if r.getReadNegativeStrandFlag() {
            let rc: Vec<_> = self
                .getAttributesToReverseComplement()
                .iter()
                .map(String::as_str)
                .collect();
            let rv: Vec<_> = self
                .getAttributesToReverse()
                .iter()
                .map(String::as_str)
                .collect();
            r.reverseComplementWithTags(Some(&rc), Some(&rv), !safe)?;
        }
        Ok(())
    }
    pub fn updateCigarForTrimmedOrClippedBases(
        &self,
        rec: &mut Read,
        a: &Read,
    ) -> NativeResult<()> {
        let trim = if !rec.getReadPairedFlag() || rec.getFirstOfPairFlag()? {
            self.options.read1_trim
        } else {
            self.options.read2_trim
        };
        let missing = rec
            .getReadLength()
            .wrapping_sub(a.getReadLength().wrapping_add(trim));
        Self::createNewCigarsIfMapsOffEndOfReference(rec)?;
        rec.setCigar(
            CigarUtil::addSoftClippedBasesToEndsOfCigar(
                rec.getCigar()?,
                rec.getReadNegativeStrandFlag(),
                missing,
                trim,
            )
            .map_err(argument)?,
        );
        if self.options.clip_adapters
            && let Some(pos) = rec.getIntegerAttribute("XT")?
        {
            CigarUtil::softClip3PrimeEndOfRead(rec, pos).map_err(argument)?;
        }
        Ok(())
    }
    pub fn encodeMappingInformation(rec: &Read) -> NativeResult<String> {
        let nm = Self::getStringOfNullable(rec.getIntegerAttribute("NM")?);
        Ok(format!(
            "{},{},{},{},{};",
            rec.getContig().unwrap_or("null"),
            rec.getAlignmentStart(),
            rec.getCigarString().unwrap_or("null"),
            rec.getMappingQuality(),
            nm
        ))
    }
    fn getStringOfNullable(v: Option<i32>) -> String {
        v.map(|i| i.to_string()).unwrap_or_default()
    }
    fn transferAlignmentInfoToFragment(
        &mut self,
        rec: &mut Read,
        a: &Read,
        contam: bool,
        safe: bool,
    ) -> NativeResult<()> {
        self.setValuesFromAlignment(rec, a, safe)?;
        self.updateCigarForTrimmedOrClippedBases(rec, a)?;
        if SAMUtils::cigarMapsNoBasesToRef(rec.getCigar()?)
            || SAMUtils::recordMapsEntirelyBeyondEndOfReference(a)?
        {
            SAMUtils::makeReadUnmapped(rec)?;
        } else if contam {
            self.crossSpeciesReads = self.crossSpeciesReads.wrapping_add(1);
            let how = self.options.unmapping;
            if how.isPopulateOaTag() {
                rec.setAttribute(
                    "OA",
                    SAMTagValue::String(Self::encodeMappingInformation(a)?),
                )?;
            }
            if how.isResetMappingInformation() {
                rec.setReferenceIndex(-1)?;
                rec.setAlignmentStart(0);
                rec.setAttribute("NM", None::<SAMTagValue>)?;
            }
            rec.setReadUnmappedFlag(true);
            if how.isKeepValid() {
                rec.setMappingQuality(0);
                rec.setCigarString("*");
            }
            let mut comment = rec
                .getStringAttribute("CO")?
                .map(|s| format!("{s} | "))
                .unwrap_or_default();
            comment.push_str("Cross-species contamination");
            rec.setAttribute("CO", SAMTagValue::String(comment))?;
        }
        Ok(())
    }
    fn transferAlignmentInfoToPairedRead(
        &mut self,
        pair: &mut [Read; 2],
        alignments: [Option<RecordRef>; 2],
        contam: bool,
        safe: bool,
    ) -> NativeResult<()> {
        let [first, second] = pair;
        for (read, alignment) in [&mut *first, &mut *second].into_iter().zip(alignments) {
            if let Some(a) = alignment {
                self.transferAlignmentInfoToFragment(read, &a.borrow(), contam, safe)?;
            }
        }
        if self.isClipOverlappingReads() {
            Self::clipForOverlappingReads(first, second, self.options.hard_clip)?;
        }
        SamPairUtil::setMateInfoWithCigar(second, first, self.options.mate_cigar)?;
        if !self.isKeepAlignerProperPairFlags() {
            SamPairUtil::setProperPairFlags(second, first, &self.options.orientations)?;
        }
        Ok(())
    }
    pub fn clipForOverlappingReads(a: &mut Read, b: &mut Read, hard: bool) -> NativeResult<()> {
        if !a.getReadUnmappedFlag()
            && !b.getReadUnmappedFlag()
            && a.getReadNegativeStrandFlag() != b.getReadNegativeStrandFlag()
            && a.getContig() == b.getContig()
            && a.getAlignmentStart() <= b.getAlignmentEnd()?
            && b.getAlignmentStart() <= a.getAlignmentEnd()?
        {
            let (pos, neg) = if a.getReadNegativeStrandFlag() {
                (b, a)
            } else {
                (a, b)
            };
            Self::clip3primeEndsTo5primeEnds(pos, neg, false, false)?;
            if hard {
                Self::clip3primeEndsTo5primeEnds(pos, neg, true, true)?;
            }
        }
        Ok(())
    }
    fn clip3primeEndsTo5primeEnds(
        pos: &mut Read,
        neg: &mut Read,
        hard: bool,
        unclipped: bool,
    ) -> NativeResult<()> {
        let end = if unclipped {
            neg.getUnclippedEnd()?
        } else {
            neg.getAlignmentEnd()?
        };
        let start = if unclipped {
            pos.getUnclippedStart()?
        } else {
            pos.getAlignmentStart()
        };
        let p = Self::getReadPositionAtReferencePositionIgnoreSoftClips(pos, end)?;
        if p > 0 && p < pos.getReadLength() {
            Self::clip3PrimeEndOfRead(pos, p + 1, hard)?;
        }
        let n =
            Self::getReadPositionAtReferencePositionIgnoreSoftClips(neg, start.wrapping_sub(1))?;
        let from = if n > 0 {
            neg.getReadLength().wrapping_add(1).wrapping_sub(n)
        } else {
            0
        };
        if from > 0 {
            Self::clip3PrimeEndOfRead(neg, from, hard)?;
        }
        Ok(())
    }
    pub fn getReadPositionAtReferencePositionIgnoreSoftClips(
        r: &mut Read,
        pos: i32,
    ) -> Result<i32, SAMRecordError> {
        let original = r.getCigar()?.clone();
        let mut bases = Vec::new();
        let mut shift = 0_i32;
        let mut leading = true;
        for e in original.getCigarElements() {
            if e.getOperator() == Op::S {
                if leading {
                    shift = shift.wrapping_add(e.getLength());
                }
                bases.push(
                    CigarElement::new(e.getLength(), Op::M)
                        .map_err(SAMRecordError::IllegalArgument)?,
                );
            } else {
                leading &= e.getOperator() == Op::H;
                bases.push(*e);
            }
        }
        r.setCigar(Cigar::fromCigarElements(bases));
        let result =
            r.getReadPositionAtReferencePositionWithDeletion(pos.wrapping_add(shift), true)?;
        r.setCigar(original);
        Ok(result)
    }
    fn clip3PrimeEndOfRead(rec: &mut Read, from: i32, hard: bool) -> NativeResult<()> {
        if hard {
            Self::moveClippedBasesToTag(rec, from)?;
        }
        CigarUtil::clip3PrimeEndOfRead(rec, from, if hard { Op::H } else { Op::S })
            .map_err(argument)?;
        Ok(())
    }
    fn moveClippedBasesToTag(r: &mut Read, from: i32) -> NativeResult<()> {
        if r.getAttribute("XB")?.is_some() || r.getAttribute("XQ")?.is_some() {
            return Err(picard(&format!("Record {} already contains tags for restoring hard-clipped bases.  This operation will permanently erase information if it proceeds.",r.getReadName().unwrap_or("null"))).into());
        }
        let neg = r.getReadNegativeStrandFlag();
        let len = r.getReadLength();
        let (start, end) = if neg {
            (0, len - from + 1)
        } else {
            (from - 1, len)
        };
        let take = |v: &[u8]| -> NativeResult<Vec<u8>> {
            let Some(tail) = v.get(start as usize..) else {
                return Err(failure(
                    "java.lang.ArrayIndexOutOfBoundsException",
                    Some(&format!(
                        "arraycopy: length {} is negative",
                        v.len() as i32 - start
                    )),
                )
                .into());
            };
            let mut out = tail.to_vec();
            out.resize((end - start) as usize, 0);
            Ok(out)
        };
        let bases = take(r.getReadBases().unwrap_or_default())?;
        let quals = take(r.getBaseQualities().unwrap_or_default())?;
        let mut seq = String::from_utf8(bases)?;
        let mut q = SAMUtils::phredToFastq(quals.as_slice())?.unwrap_or_default();
        if neg {
            seq = SequenceUtil::reverseComplement(&seq);
            q = q.chars().rev().collect();
        }
        r.setAttribute("XB", SAMTagValue::String(seq))?;
        r.setAttribute("XQ", SAMTagValue::String(q))?;
        Ok(())
    }
}
use ruhtsjdk::htsjdk::samtools::{SAMFileHeader, SAMTag, SAMTagValue};
#[allow(non_snake_case)]
impl AbstractAlignmentMerger {
    // The two off-reference checks from Picard's AbstractAlignmentMerger.
    // The final soft clip is already counted in read length. The clipping
    // operation itself is HTSJDK's (including its handling of insertions).
    fn createNewCigarIfMapsOffEndOfReference(
        header: Option<&SAMFileHeader>,
        is_unmapped: bool,
        index: i32,
        end: i32,
        length: i32,
        old: &Cigar,
    ) -> Result<Option<Cigar>, SAMUtilsError> {
        if is_unmapped {
            return Ok(None);
        }
        let seq = header
        .and_then(|h| h.getSequenceByIndex(index))
        .ok_or_else(|| SAMRecordError::NullPointer(
            // Observed on stock CleanSam with an unknown RNAME under LENIENT.
            r#"Cannot invoke "htsjdk.samtools.SAMSequenceRecord.getSequenceLength()" because "refseq" is null"#.into()))?;
        let overhang = end.wrapping_sub(seq.getSequenceLength());
        if overhang <= 0 {
            return Ok(None);
        }
        let mut from = length.wrapping_sub(overhang).wrapping_add(1);
        let elements = old.getCigarElements();
        let last = old
            .getCigarElement(old.numCigarElements().wrapping_sub(1))
            .map_err(SAMRecordError::Index)?;
        if last.getOperator() == Op::S {
            from = from.wrapping_sub(last.getLength());
        }
        let clipped = CigarUtil::softClipEndOfRead(from, elements).map_err(|message| {
            if message.starts_with("Unexpected non-0 relativeClippedPosition ") {
                SAMUtilsError::Sam(ruhtsjdk::htsjdk::samtools::SAMException::withMessage(
                    message,
                ))
            } else {
                SAMRecordError::IllegalArgument(message).into()
            }
        })?;
        Ok(Some(Cigar::fromCigarElements(clipped)))
    }

    pub fn createNewCigarsIfMapsOffEndOfReference(rec: &mut Read) -> Result<(), SAMUtilsError> {
        if !rec.getReadUnmappedFlag()
            && let Some(cigar) = Self::createNewCigarIfMapsOffEndOfReference(
                rec.getHeader(),
                rec.getReadUnmappedFlag(),
                rec.getReferenceIndex()?,
                rec.getAlignmentEnd()?,
                rec.getReadLength(),
                rec.getCigar()?,
            )?
        {
            rec.setCigar(cigar);
        }
        // A single match wholly inside the reference needs no clipping.
        // Retain the original path for unknown contigs and malformed MC.
        if rec.getReadPairedFlag()
            && !rec.getMateUnmappedFlag()?
            && let Some(length) = rec.pending_mate_match_length()
            && let Some(seq) = rec
                .getHeader()
                .and_then(|h| h.getSequenceByIndex(rec.getMateReferenceIndex().ok()?))
            && rec
                .getMateAlignmentStart()
                .wrapping_add(length)
                .wrapping_sub(1)
                .wrapping_sub(seq.getSequenceLength())
                <= 0
        {
            return Ok(());
        }
        if SAMUtils::hasMateCigar(rec)?
            && let Some(old) = SAMUtils::getMateCigar(rec)?
            && let Some(cigar) = Self::createNewCigarIfMapsOffEndOfReference(
                rec.getHeader(),
                rec.getMateUnmappedFlag()?,
                rec.getMateReferenceIndex()?,
                rec.getMateAlignmentStart()
                    .wrapping_add(old.getReferenceLength())
                    .wrapping_sub(1),
                old.getReadLength(),
                &old,
            )?
        {
            rec.setAttribute(SAMTag::MC, SAMTagValue::String(cigar.toString()))?;
        }
        Ok(())
    }
}

use crate::picard::cmdline::command_line_program::NativeResult;
use ruhtsjdk::htsjdk::samtools::{reference::ReferenceSequenceFileWalker, util::SequenceUtil};
#[allow(non_snake_case)]
impl AbstractAlignmentMerger {
    pub fn fixNmMdAndUq(
        record: &mut Read,
        walker: &mut ReferenceSequenceFileWalker<'_>,
        bisulfite: bool,
    ) -> NativeResult<()> {
        let bases = walker.get(record.getReferenceIndex()?)?.getBases();
        // MD always describes the literal bases. Only NM and UQ use bisulfite rules.
        SequenceUtil::calculateMdAndNmTags(record, bases, true, !bisulfite)?;
        if bisulfite {
            let nm = SequenceUtil::calculateSamNmTagWithOptions(record, bases, 0, true)?;
            record.setAttribute(SAMTag::NM, SAMTagValue::Integer(nm))?;
        }
        Self::fixUq(record, walker, bisulfite)
    }
    pub fn fixUq(
        record: &mut Read,
        walker: &mut ReferenceSequenceFileWalker<'_>,
        bisulfite: bool,
    ) -> NativeResult<()> {
        if record.getBaseQualities().is_some_and(|q| !q.is_empty()) {
            let bases = walker.get(record.getReferenceIndex()?)?.getBases();
            let uq =
                SequenceUtil::sumQualitiesOfMismatchesWithOptions(record, bases, 0, bisulfite)?;
            record.setAttribute(SAMTag::UQ, SAMTagValue::Integer(uq))?;
        }
        Ok(())
    }
}

impl AbstractAlignmentMerger {
    fn addIfNotFiltered(&self, sink: &mut Sink, rec: Read) -> NativeResult<()> {
        if self.options.include_secondary || !rec.isSecondaryAlignment() {
            sink.add(rec)?;
        }
        Ok(())
    }
    fn clone(r: &Read) -> Read {
        r.clone()
    }
    fn nextAligned(
        it: &mut MultiHitAlignedReadIterator<'_>,
    ) -> NativeResult<Option<HitsForInsert>> {
        if it.hasNext() {
            Ok(Some(it.next()?))
        } else {
            Ok(None)
        }
    }
    pub fn mergeAlignment<P: AlignmentProvider>(
        &mut self,
        provider: &P,
        strategy: &mut dyn PrimaryAlignmentSelectionStrategy,
    ) -> NativeResult<()> {
        let mut reader = self.options.io.reader(&self.options.unmapped)?;
        let original = reader.getSharedFileHeader().ok_or("Missing SAM header")?;
        let reader_type = reader.r#type()?;
        let mut unmapped = reader.iterator()?.map(|r| Ok(r?));
        self.header
            .setReadGroups(original.getReadGroups().iter().cloned());
        provider.getQuerynameSortedAlignedRecords(self, |base, reads, dict| {
            let mut source = AlignmentFilter {
                source: reads,
                provider,
            };
            let mut aligned = MultiHitAlignedReadIterator::new(Some(&mut source), Some(strategy))?;
            base.header
                .setSequenceDictionary(provider.getDictionaryForMergedBam(dict)?);
            let mut hit = Self::nextAligned(&mut aligned)?;
            if let Some(pg) = base.getProgramRecord()
                && original
                    .getProgramRecords()
                    .iter()
                    .any(|r| r.getId() == pg.getId())
            {
                return Err(
                    picard("Program Record ID already in use in unmapped BAM file.").into(),
                );
            }
            let shared = Arc::new(base.header.tryClone()?);
            let mut sink = if base.options.sort_order == SortOrder::coordinate {
                Sink::newSorter(QuerySorter::with_comparator(
                    shared.clone(),
                    &base.options.io,
                    |a, b| {
                        SAMRecordCoordinateComparator::new()
                            .compare(a, b)
                            .map_err(|err| err.to_string())
                    },
                )?)
            } else {
                let mut h = base.header.tryClone()?;
                h.setSortOrder(base.options.sort_order);
                Sink::newWriter(
                    base.options
                        .io
                        .writer(Arc::new(h), true, &base.options.output)?,
                )
            };
            for_each_insert(
                base,
                provider,
                &shared,
                (reader_type, &mut unmapped),
                &mut aligned,
                &mut hit,
                &mut sink,
            )?;
            // The current lookahead has already been consumed. Picard checks only the next group.
            if aligned.hasNext() {
                let name = aligned
                    .next()?
                    .getReadName()?
                    .unwrap_or_else(|| "null".into());
                return Err(state(Some(&format!(
                    "Reads remaining on alignment iterator: {name}!"
                )))
                .into());
            }
            aligned.close()?;
            sink.close()?;
            if let Sink::Sorter(mut sorter) = sink {
                let mut writer = base.options.io.writer(shared, true, &base.options.output)?;
                sorter.consume(|sorted| {
                    for r in sorted {
                        let mut rec = r?;
                        if !rec.getReadUnmappedFlag() {
                            Self::fixNmMdAndUq(&mut rec, &mut base.walker, base.options.bisulfite)?;
                        }
                        writer.addAlignment(rec)?;
                    }
                    Ok(())
                })?;
                writer.close()?;
                sorter.cleanup();
            }
            Ok(())
        })?;
        drop(unmapped);
        let _ = reader.close();
        Ok(())
    }
}
fn for_each_insert<P: AlignmentProvider>(
    base: &mut AbstractAlignmentMerger,
    provider: &P,
    header: &Arc<SAMFileHeader>,
    (reader_type, unmapped): (SamReaderType, &mut RecordStream<'_>),
    aligned: &mut MultiHitAlignedReadIterator<'_>,
    hit: &mut Option<HitsForInsert>,
    sink: &mut Sink,
) -> NativeResult<()> {
    while let Some(item) = unmapped.next() {
        let mut rec = item?;
        rec.setHeader(header.clone())?;
        base.maybeSetPgTag(&mut rec)?;
        let name = rec.getReadName().unwrap_or("null").to_owned();
        let second = if rec.getReadPairedFlag() {
            let mut mate = unmapped
                .next()
                .ok_or_else(||match reader_type{
                 // Java's SAM reader throws on exhausted next(), BAM returns null,
                 // and the CRAM iterator raises NoSuchElementException.
                 SamReaderType::SAM_TYPE=>state(Some("Cannot call next() on exhausted iterator")),
                 SamReaderType::CRAM_TYPE=>failure("java.util.NoSuchElementException",None),
                 _=>null(r#"Cannot invoke "htsjdk.samtools.SAMRecord.setHeader(htsjdk.samtools.SAMFileHeader)" because "secondOfPair" is null"#),
             })??;
            mate.setHeader(header.clone())?;
            base.maybeSetPgTag(&mut mate)?;
            if rec.getReadName() != mate.getReadName() {
                return Err(picard(&format!(
                    "Second read from pair not found in unmapped bam: {name}, {}",
                    mate.getReadName().unwrap_or("null")
                ))
                .into());
            }
            if !rec.getFirstOfPairFlag()? {
                return Err(picard(&format!(
                    "First record in unmapped bam is not first of pair: {name}"
                ))
                .into());
            }
            if !mate.getReadPairedFlag() {
                return Err(picard(&format!(
                    "Second record in unmapped bam is not marked as paired: {name}"
                ))
                .into());
            }
            if !mate.getSecondOfPairFlag()? {
                return Err(picard(&format!(
                    "Second record in unmapped bam is not second of pair: {name}"
                ))
                .into());
            }
            Some(mate)
        } else {
            None
        };
        let next_name = hit
            .as_ref()
            .map(HitsForInsert::getReadName)
            .transpose()?
            .flatten();
        if let Some(hits) = hit.as_mut()
            && next_name.as_deref() == Some(name.as_str())
        {
            let copy = hits.numHits() > 1 || hits.hasSupplementalHits();
            let contam = base.options.unmap_contaminant && provider.isContaminant(hits)?;
            if let Some(second) = second {
                base.merge_pair(sink, [rec, second], hits, copy, contam)?;
            } else {
                base.merge_fragment(sink, rec, hits, copy, contam)?;
            }
            *hit = AbstractAlignmentMerger::nextAligned(aligned)?;
        } else {
            if let Some(other) = next_name
                && SAMRecordQueryNameComparator::compareReadNames(&name, &other) > 0
            {
                return Err(state(Some(&format!(
                    "Aligned record iterator ({other}) is behind the unmapped reads ({name})"
                )))
                .into());
            }
            if !base.options.aligned_only {
                sink.add(rec)?;
                if let Some(mate) = second {
                    sink.add(mate)?;
                }
            }
        }
    }
    Ok(())
}
impl AbstractAlignmentMerger {
    fn merge_pair(
        &mut self,
        sink: &mut Sink,
        source: [Read; 2],
        hits: &mut HitsForInsert,
        copy: bool,
        contam: bool,
    ) -> NativeResult<()> {
        let mut source = Some(source);
        let mut primary_mates = None;
        for i in 0..hits.numHits() {
            let alignments = [hits.getFirstOfPair(i)?, hits.getSecondOfPair(i)?];
            let primary = alignments
                .iter()
                .flatten()
                .any(|r| !r.borrow().isSecondaryOrSupplementary());
            let mut pair = if copy {
                source.as_ref().unwrap().each_ref().map(Self::clone)
            } else {
                source.take().unwrap()
            };
            self.transferAlignmentInfoToPairedRead(&mut pair, alignments, contam, copy)?;
            if primary && hits.hasSupplementalHits() {
                primary_mates = Some(pair.each_ref().map(Self::clone));
            }
            for r in pair {
                if !r.getReadUnmappedFlag() || primary {
                    self.addIfNotFiltered(sink, r)?;
                }
            }
        }
        if let Some(source) = source {
            for (i, rec) in source.iter().enumerate() {
                let extra = if i == 0 {
                    hits.getSupplementalFirstOfPairOrFragment()
                } else {
                    hits.getSupplementalSecondOfPair()
                };
                for supp in extra {
                    let a = supp
                        .as_ref()
                        .ok_or_else(|| null("null supplemental alignment"))?;
                    let mut out = Self::clone(rec);
                    self.transferAlignmentInfoToFragment(&mut out, &a.borrow(), contam, copy)?;
                    if let Some(mates) = &primary_mates {
                        SamPairUtil::setMateInformationOnSupplementalAlignmentWithCigar(
                            &mut out,
                            &mates[1 - i],
                            self.options.mate_cigar,
                        )?;
                    }
                    if !out.getReadUnmappedFlag() {
                        self.addIfNotFiltered(sink, out)?;
                    }
                }
            }
        }
        Ok(())
    }
    fn merge_fragment(
        &mut self,
        sink: &mut Sink,
        source: Read,
        hits: &mut HitsForInsert,
        copy: bool,
        contam: bool,
    ) -> NativeResult<()> {
        let mut source = Some(source);
        for i in 0..hits.numHits() {
            let mut rec = if copy {
                Self::clone(source.as_ref().unwrap())
            } else {
                source.take().unwrap()
            };
            let alignment = hits.getFragment(i)?;
            let primary = !alignment.borrow().isSecondaryOrSupplementary();
            self.transferAlignmentInfoToFragment(&mut rec, &alignment.borrow(), contam, copy)?;
            if !rec.getReadUnmappedFlag() || primary {
                self.addIfNotFiltered(sink, rec)?;
            }
        }
        if let Some(source) = source {
            for supp in hits.getSupplementalFirstOfPairOrFragment() {
                let a = supp
                    .as_ref()
                    .ok_or_else(|| null("null supplemental alignment"))?;
                let mut out = Self::clone(&source);
                self.transferAlignmentInfoToFragment(&mut out, &a.borrow(), contam, copy)?;
                if !out.getReadUnmappedFlag() {
                    self.addIfNotFiltered(sink, out)?;
                }
            }
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    struct DefaultFilter;
    impl AlignmentProvider for DefaultFilter {
        fn getDictionaryForMergedBam(&self, aligned: &Dictionary) -> NativeResult<Dictionary> {
            Ok(aligned.clone())
        }

        fn getQuerynameSortedAlignedRecords<F>(
            &self,
            _base: &mut AbstractAlignmentMerger,
            _visit: F,
        ) -> NativeResult<()>
        where
            F: FnOnce(
                &mut AbstractAlignmentMerger,
                &mut RecordStream<'_>,
                &Dictionary,
            ) -> NativeResult<()>,
        {
            panic!("the default filter must not read another alignment")
        }
    }

    #[test]
    fn default_provider_keeps_alignments() {
        let mut read = Read::new(None);
        for flags in [0, 4, 256, 512, 1024, 2048, 2064] {
            read.setFlags(flags);
            assert!(!DefaultFilter.ignoreAlignment(&read).unwrap());
            assert_eq!(read.getFlags(), flags);
        }
    }
}
