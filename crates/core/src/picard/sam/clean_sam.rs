//! Port of `picard/sam/CleanSam.java` (owner: T02).

use ruhtsjdk::htsjdk::samtools::{
    Cigar, CigarOperator, SAMRecord, SAMRecordError, SAMTag, SAMTagValue, SAMUtils, SAMUtilsError,
    SamReader, util::CigarUtil,
};
use rupicard_boundary::channel::{Fault, Transport};

use crate::helpers::hts_records as hts;
use crate::picard::cmdline::command_line_program::{Clp, Program};

const CLASS: &str = "picard.sam.CleanSam";

#[derive(Clone, Copy, Debug, Default)]
pub struct CleanSam;

// The two off-reference checks from Picard's AbstractAlignmentMerger.
// The final soft clip is already counted in read length. The clipping
// operation itself is HTSJDK's (including its handling of insertions).
fn clipped(
    rec: &SAMRecord,
    index: i32,
    end: i32,
    length: i32,
    old: &Cigar,
) -> Result<Option<Cigar>, SAMUtilsError> {
    let seq = rec
        .getHeader()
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
    if last.getOperator() == CigarOperator::S {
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

fn clean(rec: &mut SAMRecord) -> Result<(), SAMUtilsError> {
    if !rec.getReadUnmappedFlag()
        && let Some(cigar) = clipped(
            rec,
            rec.getReferenceIndex()?,
            rec.getAlignmentEnd()?,
            rec.getReadLength(),
            rec.getCigar()?,
        )?
    {
        rec.setCigar(cigar);
    }
    if SAMUtils::hasMateCigar(rec)?
        && let Some(old) = SAMUtils::getMateCigar(rec)?
        && let Some(cigar) = clipped(
            rec,
            rec.getMateReferenceIndex()?,
            SAMUtils::getMateAlignmentEnd(rec)?,
            old.getReadLength(),
            &old,
        )?
    {
        rec.setAttribute(SAMTag::MC, SAMTagValue::String(cigar.toString()))?;
    }
    if rec.getReadUnmappedFlag() && rec.getMappingQuality() != 0 {
        rec.setMappingQuality(0);
    }
    Ok(())
}

impl<T: Transport> Program<T> for CleanSam {
    fn do_work(&mut self, clp: &mut Clp<'_, T>) -> Result<i32, Fault> {
        let opts = hts::common(clp)?;
        let (input, output) = hts::paths(clp, CLASS)?;
        let ch = &mut *clp.ch;
        let validation = match opts.validation_stringency.as_str() {
            "STRICT" => "LENIENT",
            other => other,
        };
        let mut reader = hts::pipeline_reader(ch, &input, validation)?;
        let mut writer = hts::writer(ch, &reader, &output, &opts)?;
        let policy = validation.to_owned();
        let mut effective = opts;
        effective.validation_stringency = policy;
        let copy = (|| {
            let mut it = reader.iterator().map_err(|e| hts::read_error(ch, e))?;
            let mut progress = hts::Progress::new(ch)?;
            writer.pipeline(ch, &output, &effective, |ch, writer| {
                for record in it.by_ref() {
                    let mut record = record.map_err(|e| hts::read_error(ch, e))?;
                    clean(&mut record)
                        .map_err(|e| hts::exception(ch, e.className(), Some(e.getMessage())))?;
                    progress.add(ch, CLASS, writer, &output, record)?;
                }
                Ok(())
            })?;
            writer.close(ch, &output)?;
            it.close();
            Ok(())
        })();
        if let Err(e) = copy {
            writer.abandon(ch)?;
            return Err(e);
        }
        let _ = reader.close();
        Ok(0)
    }
}
