//! Port of `picard/sam/RevertSam.java` (owner: T21).
use crate::helpers::{hts_records as hts, hts_records2 as bam, hts_records3 as records, hts_sort};
use crate::picard::cmdline::command_line_program::{Clp, Program};
use crate::picard::nio::picard_hts_path::PicardHtsPath;
use crate::picard::picard_exception::picard_exception;
use ruhtsjdk::htsjdk::samtools::{
    SAMFileHeader, SAMRecord, SAMRecordError, SAMUtils, SAMUtilsError, SamInputResource, SamReader,
    ValidationStringency,
};
use rupicard_boundary::channel::{Channel, Fault, Transport};
use rupicard_boundary::value::Value;
use rupicard_boundary::wire::JavaString;
use rupicard_spi::{bytes, runtime};
use std::sync::Arc;

const CLASS: &str = "picard.sam.RevertSam";

#[derive(Default)]
pub struct RevertSam;

struct Reversion {
    restore: bool,
    dedup: bool,
    unmap: bool,
    clips: bool,
    warnings: u8,
    clear: Vec<String>,
}

fn restore_clips(rec: &mut SAMRecord) -> Result<(), SAMUtilsError> {
    let Some(bases) = rec.getStringAttribute("XB")? else {
        return Ok(());
    };
    let Some(quals) = rec.getStringAttribute("XQ")?.map(str::to_owned) else {
        return Ok(());
    };
    let sequence = rec.getReadString()? + bases;
    rec.setReadString(sequence.as_str());
    let mut quality =
        SAMUtils::phredToFastq(rec.getBaseQualities())?.unwrap_or_else(|| "null".into());
    quality.push_str(&quals);
    rec.setBaseQualities(SAMUtils::fastqToPhred(quality.as_str())?);
    rec.setAttribute("XB", None)?;
    rec.setAttribute("XQ", None)?;
    Ok(())
}

fn unmap(rec: &mut SAMRecord) -> Result<(), SAMRecordError> {
    if rec.getReadNegativeStrandFlag() {
        // Only the standard reverse and reverse-complement sets are admitted.
        rec.reverseComplementInPlace(true)?;
        rec.setReadNegativeStrandFlag(false);
    }
    rec.setReferenceIndex(SAMRecord::NO_ALIGNMENT_REFERENCE_INDEX)?;
    rec.setAlignmentStart(SAMRecord::NO_ALIGNMENT_START);
    rec.setCigarString(SAMRecord::NO_ALIGNMENT_CIGAR);
    rec.setMappingQuality(SAMRecord::NO_MAPPING_QUALITY);
    rec.setInferredInsertSize(0);
    rec.setSecondaryAlignment(false);
    rec.setProperPairFlag(false);
    rec.setReadUnmappedFlag(true);
    rec.setMateAlignmentStart(SAMRecord::NO_ALIGNMENT_START);
    rec.setMateNegativeStrandFlag(false);
    rec.setMateReferenceIndex(SAMRecord::NO_ALIGNMENT_REFERENCE_INDEX)?;
    rec.setMateUnmappedFlag(rec.getReadPairedFlag());
    Ok(())
}

impl Reversion {
    fn apply<T: Transport>(
        &mut self,
        ch: &mut Channel<T>,
        rec: &mut SAMRecord,
        writer: &mut hts::Writer,
        output: &str,
    ) -> Result<(), Fault> {
        if self.restore
            && let Some(q) = rec
                .getOriginalBaseQualities()
                .map_err(|e| bam::record_error(ch, e))?
        {
            rec.setBaseQualities(q);
            rec.setOriginalBaseQualities(None)
                .map_err(|e| bam::record_error(ch, e))?;
        }
        if self.dedup {
            rec.setDuplicateReadFlag(false);
        }
        if !self.unmap {
            return Ok(());
        }
        unmap(rec).map_err(|e| bam::record_error(ch, e))?;
        if self.clips
            && rec
                .hasAttribute("XB")
                .map_err(|e| bam::record_error(ch, e.into()))?
            && rec
                .hasAttribute("XQ")
                .map_err(|e| bam::record_error(ch, e.into()))?
            && let Err(e) = restore_clips(rec)
        {
            let fault = hts::exception(ch, e.className(), Some(e.getMessage()));
            match fault {
                Fault::Thrown(token)
                    if runtime::token_instanceof(ch, token.id, "htsjdk.samtools.SAMException")? =>
                {
                    runtime::token_release(ch, token.id)?;
                    if self.warnings < 100 {
                        writer.sync(ch, output)?;
                        let msg = format!(
                            "Problem with tag XB or XQ, in read {}",
                            rec.getReadName().unwrap_or("null")
                        );
                        runtime::log(
                            ch,
                            CLASS,
                            runtime::Level::Warning,
                            None,
                            &[Value::Str(JavaString::of(&msg))],
                        )?;
                        self.warnings += 1;
                        if self.warnings == 100 {
                            runtime::log(
                                ch,
                                CLASS,
                                runtime::Level::Warning,
                                None,
                                &[Value::Str(JavaString::of(
                                    "No more such warnings will be issued, even if problem persists.",
                                ))],
                            )?;
                        }
                        ch.flush()?;
                    }
                }
                other => return Err(other),
            }
        }
        for tag in &self.clear {
            rec.setAttribute(tag.as_str(), None)
                .map_err(|e| bam::record_error(ch, e.into()))?;
        }
        Ok(())
    }
}

fn path<T: Transport>(clp: &mut Clp<'_, T>, key: &str) -> Result<JavaString, Fault> {
    let Value::HtsPath { raw, .. } = hts::field(clp, CLASS, key)? else {
        return Err(Fault::Internal(format!("missing {key}")));
    };
    PicardHtsPath::new(raw).to_file(clp.ch)
}

impl<T: Transport> Program<T> for RevertSam {
    fn do_work(&mut self, clp: &mut Clp<'_, T>) -> Result<i32, Fault> {
        let opts = hts::common(clp)?;
        let input = path(clp, "INPUT")?.to_string_lossy();
        let output = path(clp, "OUTPUT")?;
        bytes::assert_file_is_writable(clp.ch, &output)?;
        let output = output.to_string_lossy();
        let mut reader = crate::helpers::hts_pipeline2::factory()
            .setValidationStringency(
                ValidationStringency::valueOf(&opts.validation_stringency)
                    .map_err(Fault::Internal)?,
            )
            .openResource(SamInputResource::ofPath(input))
            .map_err(|e| hts::exception(clp.ch, e.className(), e.getMessage()))?;
        let original = reader
            .getFileHeader()
            .ok_or_else(|| Fault::Internal("missing SAM header".into()))?;
        let order = hts_sort::order(clp, CLASS)?;
        let presorted = original.getSortOrder() == order;
        let Value::List(tags) = hts::field(clp, CLASS, "ATTRIBUTE_TO_CLEAR")? else {
            return Err(Fault::Internal("missing ATTRIBUTE_TO_CLEAR".into()));
        };
        let mut revert = Reversion {
            restore: bam::flag(clp, CLASS, "RESTORE_ORIGINAL_QUALITIES")?,
            dedup: bam::flag(clp, CLASS, "REMOVE_DUPLICATE_INFORMATION")?,
            unmap: bam::flag(clp, CLASS, "REMOVE_ALIGNMENT_INFORMATION")?,
            clips: bam::flag(clp, CLASS, "RESTORE_HARDCLIPS")?,
            warnings: 0,
            clear: tags
                .into_iter()
                .map(|v| match v {
                    Value::Str(s) => Ok(s.to_string_lossy()),
                    _ => Err(Fault::Internal("invalid ATTRIBUTE_TO_CLEAR".into())),
                })
                .collect::<Result<_, _>>()?,
        };
        let mut header = SAMFileHeader::new();
        header.setSortOrder(order);
        if !revert.unmap {
            header.setSequenceDictionary(original.getSequenceDictionary().clone());
            header.setProgramRecords(original.getProgramRecords().iter().cloned());
        }
        header.setReadGroups(original.getReadGroups().iter().cloned());
        let ch = &mut *clp.ch;
        if revert.clips && !revert.unmap {
            return Err(picard_exception(
                ch,
                &JavaString::of(
                    "Cannot revert sam file when RESTORE_HARDCLIPS is true and REMOVE_ALIGNMENT_INFORMATION is false.",
                ),
            ));
        }
        let header = Arc::new(header);
        let mut writer = hts::writer_with_header(ch, header.clone(), &output, &opts)?;
        let result = (|| {
            writer.pipeline(ch, &output, &opts, |ch, writer| {
                let mut sorted = records::output_sorter(ch, header, &opts, presorted)?;
                let mut progress = hts::Progress::new(ch)?;
                for item in reader.iterator().map_err(|e| hts::read_error(ch, e))? {
                    let mut rec = item.map_err(|e| hts::read_error(ch, e))?;
                    if rec.isSecondaryOrSupplementary() {
                        continue;
                    }
                    progress.sync_before_record(ch, writer, &output)?;
                    progress.record(ch, CLASS, "Reverted", &rec)?;
                    revert.apply(ch, &mut rec, writer, &output)?;
                    records::add(ch, writer, &output, &mut sorted, rec)?;
                }
                let _ = reader.close();
                records::drain(ch, writer, &output, sorted)?;
                Ok(())
            })?;
            writer.close(ch, &output)
        })();
        if let Err(e) = result {
            writer.abandon(ch)?;
            return Err(e);
        }
        Ok(0)
    }
}
