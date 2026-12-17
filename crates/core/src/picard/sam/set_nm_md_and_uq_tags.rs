//! Port of `picard/sam/SetNmMdAndUqTags.java` (owner: T02).

use ruhtsjdk::htsjdk::samtools::{
    SAMRecord, SAMTag, SAMTagValue, SamReader, SamReaderFactory, SortOrder, ValidationStringency,
    reference::ReferenceSequenceFileWalker,
    util::{SequenceUtil, SequenceUtilError},
};
use rupicard_boundary::channel::{Channel, Fault, Transport};

use rupicard_boundary::wire::JavaString;
use rupicard_spi::runtime;

use crate::helpers::{hts_records as hts, hts_records2 as bam};
use crate::picard::cmdline::command_line_program::{Clp, Program};

// The deprecated subclass inherits both the fields and doWork.
const CLASS: &str = "picard.sam.SetNmMdAndUqTags";

#[derive(Default)]
pub struct SetNmMdAndUqTags;

fn sequence_error<T: Transport>(ch: &mut Channel<T>, error: SequenceUtilError) -> Fault {
    hts::exception(ch, error.className(), Some(error.getMessage()))
}

// AbstractAlignmentMerger.fixNmMdAndUq and fixUq. Do not touch a reference
// for unmapped records or for UQ alone when the qualities are missing.
fn fix_record<T: Transport>(
    ch: &mut Channel<T>,
    read: &mut SAMRecord,
    walker: &mut ReferenceSequenceFileWalker<'_>,
    bisulfite: bool,
    only_uq: bool,
) -> Result<(), Fault> {
    if read.getReadUnmappedFlag() {
        return Ok(());
    }
    if !only_uq {
        let index = read
            .getReferenceIndex()
            .map_err(|e| bam::record_error(ch, e))?;
        let bases = walker
            .get(index)
            .map_err(|e| bam::sam_error(ch, &e))?
            .getBases();
        SequenceUtil::calculateMdAndNmTags(read, bases, true, !bisulfite)
            .map_err(|e| sequence_error(ch, e))?;
        if bisulfite {
            let nm = SequenceUtil::calculateSamNmTagWithOptions(read, bases, 0, true)
                .map_err(|e| sequence_error(ch, e))?;
            read.setAttribute(SAMTag::NM, SAMTagValue::Integer(nm))
                .map_err(|e| bam::record_error(ch, e.into()))?;
        }
    }
    if read.getBaseQualities().is_some_and(|q| !q.is_empty()) {
        let index = read
            .getReferenceIndex()
            .map_err(|e| bam::record_error(ch, e))?;
        let bases = walker
            .get(index)
            .map_err(|e| bam::sam_error(ch, &e))?
            .getBases();
        let uq = SequenceUtil::sumQualitiesOfMismatchesWithOptions(read, bases, 0, bisulfite)
            .map_err(|e| sequence_error(ch, e))?;
        read.setAttribute(SAMTag::UQ, SAMTagValue::Integer(uq))
            .map_err(|e| bam::record_error(ch, e.into()))?;
    }
    Ok(())
}

impl<T: Transport> Program<T> for SetNmMdAndUqTags {
    fn do_work(&mut self, clp: &mut Clp<'_, T>) -> Result<i32, Fault> {
        let opts = hts::common(clp)?;
        let bisulfite = bam::flag(clp, CLASS, "IS_BISULFITE_SEQUENCE")?;
        let only_uq = bam::flag(clp, CLASS, "SET_ONLY_UQ")?;
        let reference = clp
            .reference_sequence
            .as_ref()
            .and_then(|r| r.to_string_exact())
            .ok_or_else(|| Fault::Internal("missing reference after preflight".into()))?;
        let (input, output) = hts::paths(clp, CLASS)?;
        let ch = &mut *clp.ch;
        // Setting the reader's reference can fail on the dictionary before
        // creating OUTPUT. The independent walker is created after the writer.
        let policy =
            ValidationStringency::valueOf(&opts.validation_stringency).map_err(Fault::Internal)?;
        let mut reader = SamReaderFactory::makeDefault()
            .setValidationStringency(policy)
            .referenceSequence(&reference)
            .map_err(|e| {
                // ReferenceSequenceFileFactory.loadDictionary loses the type
                // of integer parse failures (dict-bad-fai). Replay just that
                // parse on the JVM, before any reader or output is opened.
                let message = e.getMessage();
                if e.className() == "htsjdk.samtools.SAMException"
                    && let Some(value) = message
                        .as_deref()
                        .and_then(|m| m.strip_prefix("For input string: \"")?.strip_suffix('"'))
                    && let Err(f) =
                        runtime::parse_number(ch, runtime::Number::Integer, &JavaString::of(value))
                {
                    return f;
                }
                hts::exception(ch, e.className(), message)
            })?
            .open(&input)
            .map_err(|e| hts::exception(ch, e.className(), e.getMessage()))?;
        let order = reader
            .getFileHeader()
            .ok_or_else(|| Fault::Internal("missing SAM header".into()))?
            .getSortOrder();
        if order != SortOrder::coordinate {
            return Err(hts::exception(
                ch,
                "htsjdk.samtools.SAMException",
                Some(format!(
                    "Input must be coordinate-sorted for this program to run. Found: {order}"
                )),
            ));
        }
        let mut writer = hts::writer(ch, &reader, &output, &opts)?;
        let result = (|| {
            let mut walker = ReferenceSequenceFileWalker::fromFile(&reference)
                .map_err(|e| bam::sam_error(ch, &e))?;
            for read in reader.iterator().map_err(|e| hts::read_error(ch, e))? {
                let mut read = read.map_err(|e| hts::read_error(ch, e))?;
                fix_record(ch, &mut read, &mut walker, bisulfite, only_uq)?;
                // HTSJDK's writer progress callback runs only when draining
                // a sorter (SAMFileWriterImpl.close). This writer is presorted.
                writer
                    .bam
                    .addAlignmentMut(&mut read)
                    .map_err(|e| hts::write_error(ch, e, &output))?;
            }
            Ok(())
        })();
        if let Err(f) = result {
            std::mem::forget(writer);
            return Err(f);
        }
        let _ = reader.close();
        writer
            .bam
            .close()
            .map_err(|e| hts::write_error(ch, e, &output))?;
        Ok(0)
    }
}
