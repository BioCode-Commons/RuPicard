//! Port of `picard/sam/RevertOriginalBaseQualitiesAndAddMateCigar.java` (owner: T03).
use crate::helpers::{
    hts_records as hts, hts_records2 as bam, hts_records3 as pairs, hts_sort::info,
};
use crate::picard::cmdline::command_line_program::{Clp, Program};
use ruhtsjdk::htsjdk::samtools::{
    Cigar, CigarOperator, FactorySamReader, SAMRecord, SAMRecordError, SAMTag, SAMTagValue,
    SAMUtils, SAMUtilsError, SamReader, SamReaderFactoryOption, SortOrder, ValidationStringency,
    util::CigarUtil,
};
use rupicard_boundary::channel::{Channel, Fault, Transport};
use rupicard_boundary::value::Value;
use std::sync::Arc;

const CLASS: &str = "picard.sam.RevertOriginalBaseQualitiesAndAddMateCigar";
#[derive(Default)]
pub struct RevertOriginalBaseQualitiesAndAddMateCigar;

fn eager<T: Transport>(
    ch: &mut Channel<T>,
    path: &str,
    policy: &str,
) -> Result<FactorySamReader<'static>, Fault> {
    crate::helpers::hts_pipeline2::factory()
        .setValidationStringency(ValidationStringency::valueOf(policy).map_err(Fault::Internal)?)
        .enable([SamReaderFactoryOption::EAGERLY_DECODE])
        .open(path)
        .map_err(|e| hts::exception(ch, e.className(), e.getMessage()))
}

fn can_skip<T: Transport>(
    ch: &mut Channel<T>,
    input: &str,
    policy: &str,
    limit: i32,
    restore: bool,
) -> Result<bool, Fault> {
    let mut reader = eager(ch, input, policy)?;
    let mut skip = true;
    let mut message = "Can skip the SAM/BAM/CRAM file".to_owned();
    for (examined, rec) in reader
        .iterator()
        .map_err(|e| hts::read_error(ch, e))?
        .enumerate()
    {
        let rec = rec.map_err(|e| hts::read_error(ch, e))?;
        if examined >= limit.max(0) as usize {
            skip = false;
            message = format!(
                "Found no evidence of OQ or mate with no mate cigar in the first {limit} records.  Will continue..."
            );
            break;
        }
        if restore
            && rec
                .getOriginalBaseQualities()
                .map_err(|e| bam::record_error(ch, e))?
                .is_some()
        {
            skip = false;
            message = "Cannot skip the SAM/BAM/CRAM as we found a record with an OQ".into();
            break;
        }
        if rec.getReadPairedFlag()
            && !rec
                .getMateUnmappedFlag()
                .map_err(|e| bam::record_error(ch, e))?
        {
            if SAMUtils::getMateCigar(&rec)
                .map_err(|e| hts::exception(ch, e.className(), Some(e.getMessage())))?
                .is_none()
            {
                skip = false;
                message =
                    "Cannot skip the SAM/BAM/CRAM as we found a mate with no mate cigar tag".into();
            }
            break;
        }
    }
    let _ = reader.close();
    info(ch, CLASS, &message)?;
    Ok(skip)
}

// Adapted from CleanSam's AbstractAlignmentMerger port. This command
// calls only the two clipping checks and leaves unmapped MAPQ untouched.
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

fn clip(rec: &mut SAMRecord) -> Result<(), SAMUtilsError> {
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
    Ok(())
}

impl<T: Transport> Program<T> for RevertOriginalBaseQualitiesAndAddMateCigar {
    fn do_work(&mut self, clp: &mut Clp<'_, T>) -> Result<i32, Fault> {
        let opts = hts::common(clp)?;
        let (input, output) = hts::paths(clp, CLASS)?;
        let restore = bam::flag(clp, CLASS, "RESTORE_ORIGINAL_QUALITIES")?;
        let Value::Int(limit) = hts::field(clp, CLASS, "MAX_RECORDS_TO_EXAMINE")? else {
            return Err(Fault::Internal("missing MAX_RECORDS_TO_EXAMINE".into()));
        };
        let order = hts::field(clp, CLASS, "SORT_ORDER")?;
        let ch = &mut *clp.ch;
        if can_skip(ch, &input, &opts.validation_stringency, limit, restore)? {
            return Ok(0);
        }
        let mut reader = eager(ch, &input, &opts.validation_stringency)?;
        let mut header = reader
            .getFileHeader()
            .ok_or_else(|| Fault::Internal("missing SAM header".into()))?
            .tryClone()
            .map_err(|e| hts::write_error(ch, e.into(), &output))?;
        header.setSortOrder(match order {
            Value::Enum { name, .. } => {
                SortOrder::valueOf(&name.to_string_lossy()).map_err(Fault::Internal)?
            }
            _ => header.getSortOrder(),
        });
        let header = Arc::new(header);
        let mut writer = hts::writer_with_header(ch, header.clone(), &output, &opts)?;
        let mut mates = pairs::Mates::default();
        let mut paired = false;
        let result = (|| {
            let mut sorted = pairs::output_sorter(ch, header.clone(), &opts, false)?;
            let mut names = pairs::query_sorter(ch, &header, &opts)?;
            let mut progress = hts::Progress::new(ch)?;
            let mut reverted = 0i32;
            for record in reader.iterator().map_err(|e| hts::read_error(ch, e))? {
                let mut rec = record.map_err(|e| hts::read_error(ch, e))?;
                clip(&mut rec)
                    .map_err(|e| hts::exception(ch, e.className(), Some(e.getMessage())))?;
                if restore
                    && let Some(oq) = rec
                        .getOriginalBaseQualities()
                        .map_err(|e| bam::record_error(ch, e))?
                {
                    rec.setBaseQualities(oq);
                    rec.setOriginalBaseQualities(None)
                        .map_err(|e| bam::record_error(ch, e))?;
                    reverted = reverted.wrapping_add(1);
                }
                paired |= rec.getReadPairedFlag() && !rec.getReadUnmappedFlag();
                progress.record(ch, CLASS, " reverted OQs", &rec)?;
                names
                    .add(rec)
                    .map_err(|e| hts::write_error(ch, e, &output))?;
            }
            let _ = reader.close();
            info(
                ch,
                CLASS,
                &format!("Reverted the original base qualities for {reverted} records"),
            )?;
            let mut progress = hts::Progress::new(ch)?;
            writer.pipeline(ch, &output, &opts, |ch, writer| {
                let mut emit = |ch: &mut Channel<T>, rec: SAMRecord| {
                    pairs::add(ch, writer, &output, &mut sorted, rec.clone())?;
                    progress.sync_before_record(ch, writer, &output)?;
                    progress.record(ch, CLASS, " mate cigars added", &rec)
                };
                names.drain(ch, &output, |ch, rec| mates.push(ch, Some(rec), &mut emit))?;
                mates.push(ch, None, emit)?;
                pairs::drain(ch, writer, &output, sorted)?;
                Ok(())
            })?;
            writer.close(ch, &output)
        })();
        if let Err(error) = result {
            writer.abandon(ch)?;
            return Err(error);
        }
        info(
            ch,
            CLASS,
            &format!("Updated {} records with mate cigar", mates.updated),
        )?;
        if !paired {
            info(ch, CLASS, "Did not find any paired mapped reads.")?;
        }
        Ok(0)
    }
}
