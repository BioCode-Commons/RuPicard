//! Port of Picard's SetNmMdAndUqTags.
use super::abstract_alignment_merger::AbstractAlignmentMerger;
use crate::helpers::{
    hts_records::{self as hts, AlignmentIo},
    hts_records2::flag,
};
use crate::picard::cmdline::command_line_program::{Clp, NativeResult, Program};
use ruhtsjdk::htsjdk::samtools::{
    CigarOperator, SAMRecord, SAMTag, SAMTagValue, SamReader, SortOrder,
    reference::ReferenceSequenceFileWalker,
    util::{SequenceUtil, SequenceUtilError},
};
use rupicard_boundary::channel::{Fault, Transport};

const CLASS: &str = "picard.sam.SetNmMdAndUqTags";
#[derive(Default)]
pub struct SetNmMdAndUqTags;

#[allow(non_snake_case)]
impl SetNmMdAndUqTags {
    pub const fn requiresReference() -> bool {
        true
    }
    pub fn doWork(
        input: &str,
        output: &str,
        io: &AlignmentIo,
        bisulfite: bool,
        only_uq: bool,
    ) -> NativeResult<()> {
        let reference = io
            .reference
            .as_deref()
            .ok_or("REFERENCE_SEQUENCE is required")?;
        io.check_conversion(input, output)?;
        let mut reader = io.reader(input)?;
        let header = reader.getSharedFileHeader().ok_or("Missing SAM header")?;
        let order = header.getSortOrder();
        if order != SortOrder::coordinate {
            return Err(format!(
                "Input must be coordinate-sorted for this program to run. Found: {order}"
            )
            .into());
        }
        let mut writer = io.writer(header, true, output)?;
        let mut walker = ReferenceSequenceFileWalker::fromFile(reference)?;
        for item in reader.iterator()? {
            let mut read = item?;
            Self::fixRecord(&mut read, &mut walker, bisulfite, only_uq)?;
            writer.addAlignment(read)?;
        }
        let _ = reader.close();
        writer.close()?;
        Ok(())
    }
    fn fixRecord(
        record: &mut SAMRecord,
        walker: &mut ReferenceSequenceFileWalker<'_>,
        bisulfite: bool,
        only_uq: bool,
    ) -> NativeResult<()> {
        if record.getReadUnmappedFlag() {
            return Ok(());
        }
        if only_uq {
            AbstractAlignmentMerger::fixUq(record, walker, bisulfite)
        } else {
            if !bisulfite {
                let bases = walker.get(record.getReferenceIndex()?)?.getBases();
                // Keep the first CIGAR error, including one-shot CG failures.
                let cigar = record.getCigar().map_err(SequenceUtilError::from)?;
                if let [element] = cigar.getCigarElements()
                    && matches!(
                        element.getOperator(),
                        CigarOperator::M | CigarOperator::EQ | CigarOperator::X
                    )
                    && let Some((md, nm, uq)) =
                        Self::contiguous_tags(record, bases, element.getLength())
                {
                    record
                        .setAttribute(SAMTag::MD, SAMTagValue::String(md))
                        .map_err(SequenceUtilError::from)?;
                    record
                        .setAttribute(SAMTag::NM, SAMTagValue::Integer(nm))
                        .map_err(SequenceUtilError::from)?;
                    record.setAttribute(SAMTag::UQ, SAMTagValue::Integer(uq))?;
                    return Ok(());
                }
            }
            AbstractAlignmentMerger::fixNmMdAndUq(record, walker, bisulfite)
        }
    }

    // A complete single aligned span has no indels and needs no block list.
    // Keep the general implementation for absent qualities, invalid characters,
    // partial spans, and the differing MD and UQ rules for a zero read byte.
    fn contiguous_tags(
        record: &SAMRecord,
        reference: &[u8],
        length: i32,
    ) -> Option<(String, i32, i32)> {
        use std::fmt::Write;
        let start = usize::try_from(record.getAlignmentStart())
            .ok()?
            .checked_sub(1)?;
        let n = usize::try_from(length).ok()?;
        let read = record.getReadBases()?;
        if n == 0 || read.len() != n || reference.len() > i32::MAX as usize {
            return None;
        }
        let target = reference.get(start..)?.get(..n)?;
        let scores = record.getBaseQualities()?;
        if scores.len() != n {
            return None;
        }
        let mut md = String::with_capacity(8);
        let mut matches = 0;
        let mut nm = 0i32;
        let mut uq = 0i32;
        for ((&a, &b), &score) in read.iter().zip(target).zip(scores) {
            if a == 0 || a >= 127 || b >= 127 {
                return None;
            }
            if a == b || SequenceUtil::basesEqual(a, b) {
                matches += 1;
            } else {
                let _ = write!(md, "{matches}{}", char::from(b));
                matches = 0;
                nm += 1;
                uq = uq.wrapping_add(i32::from(score as i8));
            }
        }
        let _ = write!(md, "{matches}");
        Some((md, nm, uq))
    }
}
impl<T: Transport> Program<T> for SetNmMdAndUqTags {
    fn do_work(&mut self, clp: &mut Clp<'_, T>) -> Result<i32, Fault> {
        let (input, output) = hts::paths(clp, CLASS)?;
        let io = AlignmentIo::from_clp(clp)?;
        let bisulfite = flag(clp, CLASS, "IS_BISULFITE_SEQUENCE")?;
        let only_uq = flag(clp, CLASS, "SET_ONLY_UQ")?;
        Self::doWork(&input, &output, &io, bisulfite, only_uq)
            .map(|_| 0)
            .map_err(|e| Fault::InvalidInput(e.to_string()))
    }
}
