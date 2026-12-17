//! Port of `picard/sam/AbstractAlignmentMerger.java` (owner: T20).
use super::merge_bam_alignment::{Options, log};
use crate::helpers::{hts_records as hts, hts_records2::record_error};
use ruhtsjdk::htsjdk::samtools::{
    Cigar, CigarElement, CigarOperator as Op, PairOrientation, SAMRecord as Read, SAMRecordError,
    SAMUtils, SAMUtilsError, SamPairUtil, util::CigarUtil,
};
use rupicard_boundary::channel::{Channel, Fault, Transport};
use rupicard_spi::runtime::Level;

pub(super) const CLASS: &str = "picard.sam.AbstractAlignmentMerger";

fn position(r: &mut Read, pos: i32) -> Result<i32, SAMRecordError> {
    let original = r.getCigar()?.clone();
    let mut bases = Vec::new();
    let mut shift = 0;
    let mut leading = true;
    for e in original.getCigarElements() {
        if e.getOperator() == Op::S {
            if leading {
                shift += e.getLength();
            }
            bases.push(
                CigarElement::new(e.getLength(), Op::M).map_err(SAMRecordError::IllegalArgument)?,
            );
        } else {
            leading &= e.getOperator() == Op::H;
            bases.push(*e);
        }
    }
    r.setCigar(Cigar::fromCigarElements(bases));
    let result = r.getReadPositionAtReferencePositionWithDeletion(pos.wrapping_add(shift), true);
    r.setCigar(original);
    result
}

fn overlap(pos: &mut Read, neg: &mut Read) -> Result<(), SAMRecordError> {
    let end = neg.getAlignmentEnd()?;
    let start = pos.getAlignmentStart();
    if pos.getReferenceName() != neg.getReferenceName()
        || start > end
        || neg.getAlignmentStart() > pos.getAlignmentEnd()?
    {
        return Ok(());
    }
    let p = position(pos, end)?;
    if p > 0 && p < pos.getReadLength() {
        CigarUtil::softClip3PrimeEndOfRead(pos, p + 1).map_err(SAMRecordError::IllegalArgument)?;
    }
    let n = position(neg, start - 1)?;
    if n > 0 && n <= neg.getReadLength() {
        CigarUtil::softClip3PrimeEndOfRead(neg, neg.getReadLength() + 1 - n)
            .map_err(SAMRecordError::IllegalArgument)?;
    }
    Ok(())
}

pub(super) fn mates<T: Transport>(
    ch: &mut Channel<T>,
    a: &mut Read,
    b: &mut Read,
    opts: &Options,
) -> Result<(), Fault> {
    if opts.overlap
        && !a.getReadUnmappedFlag()
        && !b.getReadUnmappedFlag()
        && a.getReadNegativeStrandFlag() != b.getReadNegativeStrandFlag()
    {
        (if a.getReadNegativeStrandFlag() {
            overlap(b, a)
        } else {
            overlap(a, b)
        })
        .map_err(|e| record_error(ch, e))?;
    }
    SamPairUtil::setMateInfoWithCigar(b, a, opts.mc)
        .map_err(|e| hts::exception(ch, e.className(), Some(e.getMessage().into())))?;
    if !opts.proper {
        SamPairUtil::setProperPairFlags(b, a, &[PairOrientation::FR])
            .map_err(|e| hts::exception(ch, e.className(), Some(e.getMessage().into())))?;
    }
    Ok(())
}

fn copy(r: &mut Read, a: &Read, opts: &Options) -> Result<(), SAMUtilsError> {
    for attr in a.getAttributes()? {
        let reserved = matches!(
            attr.tag.as_bytes().first(),
            Some(b'X' | b'Y' | b'Z' | b'a'..=b'z')
        );
        if !reserved || opts.retain.contains(&attr.tag) {
            r.setAttribute(attr.tag.as_str(), attr.value)?;
        }
    }
    r.setReadUnmappedFlag(false);
    r.setReferenceName(a.getReferenceName())?;
    r.setAlignmentStart(a.getAlignmentStart());
    r.setReadNegativeStrandFlag(a.getReadNegativeStrandFlag());
    r.setSecondaryAlignment(a.isSecondaryAlignment());
    r.setSupplementaryAlignmentFlag(a.getSupplementaryAlignmentFlag());
    r.setCigar(a.getCigar()?.clone());
    r.setMappingQuality(a.getMappingQuality());
    if r.getReadPairedFlag() {
        r.setProperPairFlag(a.getProperPairFlag()?);
    }
    if r.getReadNegativeStrandFlag() {
        r.reverseComplement()?;
    }
    let missing = r.getReadLength() - a.getReadLength();
    let reference = r
        .getHeader()
        .and_then(|h| h.getSequence(r.getReferenceName()));
    if let Some(seq) = reference {
        let over = r.getAlignmentEnd()? - seq.getSequenceLength();
        if over > 0 {
            let elements = r.getCigar()?.getCigarElements();
            let soft = elements
                .last()
                .filter(|e| e.getOperator() == Op::S)
                .map_or(0, |e| e.getLength());
            let clipped =
                CigarUtil::softClipEndOfRead(r.getReadLength() - over + 1 - soft, elements)
                    .map_err(SAMRecordError::IllegalArgument)?;
            r.setCigar(Cigar::fromCigarElements(clipped));
        }
    }
    r.setCigar(
        CigarUtil::addSoftClippedBasesToEndsOfCigar(
            r.getCigar()?,
            r.getReadNegativeStrandFlag(),
            missing,
            0,
        )
        .map_err(SAMRecordError::IllegalArgument)?,
    );
    if opts.adapters
        && let Some(from) = r.getIntegerAttribute("XT")?
    {
        CigarUtil::softClip3PrimeEndOfRead(r, from).map_err(SAMRecordError::IllegalArgument)?;
    }
    Ok(())
}

pub(super) fn transfer<T: Transport>(
    ch: &mut Channel<T>,
    r: &mut Read,
    a: &Read,
    opts: &Options,
) -> Result<(), Fault> {
    if !r.getReadUnmappedFlag() {
        return Err(hts::exception(ch,"picard.PicardException",Some("UNMAPPED_BAM contains mapped reads.  If you would like to use this file as the UNMAPPED_BAM, first revert it using RevertSam.".into())));
    }
    copy(r, a, opts).map_err(|e| hts::exception(ch, e.className(), Some(e.getMessage())))?;
    let message = if SAMUtils::cigarMapsNoBasesToRef(r.getCigar().map_err(|e| record_error(ch, e))?)
    {
        "Record contains no unclipped bases"
    } else if SAMUtils::recordMapsEntirelyBeyondEndOfReference(a)
        .map_err(|e| hts::exception(ch, e.className(), Some(e.getMessage())))?
    {
        "Record mapped off end of reference"
    } else {
        return Ok(());
    };
    let text = a.toString().map_err(|e| record_error(ch, e))?;
    log(
        ch,
        CLASS,
        Level::Warning,
        &format!("{message}; making unmapped: {text}"),
    )?;
    SAMUtils::makeReadUnmapped(r)
        .map_err(|e| hts::exception(ch, e.className(), Some(e.getMessage())))
}
