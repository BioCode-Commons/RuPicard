//! Port of `picard/sam/MergeSamFiles.java` (owner: T02).
//! MERGE-MULTI and MERGE-INTERVALS exclude reader identity ordering.
//! Even a single reader needs the merged header and the merge lookahead.

use crate::helpers::{hts_records as hts, hts_sort as sort};
use crate::picard::cmdline::command_line_program::{Clp, Program};
use ruhtsjdk::htsjdk::samtools::{
    MergingSamRecordIterator, SamFileHeaderMerger, SamInputResource, SamMergeError, SamReader,
    SamReaderFactory, SortOrder, ValidationStringency,
};
use rupicard_boundary::channel::{Channel, Fault, Transport};
use rupicard_boundary::value::Value;
use rupicard_boundary::wire::JavaString;
use rupicard_spi::{bytes, runtime};

const CLASS: &str = "picard.sam.MergeSamFiles";

#[derive(Clone, Copy, Debug, Default)]
pub struct MergeSamFiles;

fn strings<T: Transport>(clp: &mut Clp<'_, T>, key: &str) -> Result<Vec<String>, Fault> {
    let Value::List(items) = hts::field(clp, CLASS, key)? else {
        return Err(Fault::Internal(format!("missing {key} list")));
    };
    items
        .into_iter()
        .map(|v| match v {
            Value::Str(s) => s
                .to_string_exact()
                .ok_or_else(|| Fault::Internal(format!("invalid {key}"))),
            _ => Err(Fault::Internal(format!("non-string {key}"))),
        })
        .collect()
}

fn merge_error<T: Transport>(ch: &mut Channel<T>, e: SamMergeError) -> Fault {
    match e {
        SamMergeError::Reader(e) => hts::read_error(ch, *e),
        _ => hts::exception(ch, e.className(), e.getMessage()),
    }
}

impl<T: Transport> Program<T> for MergeSamFiles {
    fn custom_command_line_validation(
        &mut self,
        clp: &mut Clp<'_, T>,
    ) -> Result<Option<Vec<Option<JavaString>>>, Fault> {
        if clp.field("CREATE_INDEX")? == Value::Bool(true)
            && sort::order(clp, CLASS)? != SortOrder::coordinate
        {
            return Ok(Some(vec![Some(JavaString::of(
                "Can't CREATE_INDEX unless SORT_ORDER is coordinate",
            ))]));
        }
        Ok(None)
    }

    fn do_work(&mut self, clp: &mut Clp<'_, T>) -> Result<i32, Fault> {
        let opts = hts::common(clp)?;
        let inputs = strings(clp, "INPUT")?;
        let [input] = inputs.as_slice() else {
            return Err(Fault::Internal("expected one INPUT".into()));
        };
        let output = hts::file(clp, CLASS, "OUTPUT")?;
        let order = sort::order(clp, CLASS)?;
        let assume = hts::field(clp, CLASS, "ASSUME_SORTED")? == Value::Bool(true);
        let merge_dicts =
            hts::field(clp, CLASS, "MERGE_SEQUENCE_DICTIONARIES")? == Value::Bool(true);
        let comments = strings(clp, "COMMENT")?;
        let ch = &mut *clp.ch;

        // Preflight checked readability. Picard opens the reader before
        // checking OUTPUT, unlike SortSam.
        let mut reader = hts::open(ch, input, &opts.validation_stringency)?;
        let source = reader
            .getSharedFileHeader()
            .ok_or_else(|| Fault::Internal("missing SAM header".into()))?;
        let matched = source.getSortOrder() == order;
        bytes::assert_file_is_writable(ch, &JavaString::of(&output))?;
        let presorted = matched || order == SortOrder::unsorted || assume;
        let merge_order = if presorted {
            sort::info(
                ch,
                CLASS,
                "Input files are in same order as output so sorting to temp directory is not needed.",
            )?;
            order
        } else {
            let dirs = Value::List(clp.tmp_dir.iter().cloned().map(Value::File).collect());
            let text = runtime::to_string(ch, &dirs)?;
            sort::info(
                ch,
                CLASS,
                &format!("Sorting input files using temp directory {text}"),
            )?;
            SortOrder::unsorted
        };

        let merger = SamFileHeaderMerger::new(merge_order, [source], merge_dicts)
            .map_err(|e| merge_error(ch, e))?;
        let iter = MergingSamRecordIterator::fromReaders(
            &merger,
            std::slice::from_mut(&mut reader),
            assume,
        )
        .map_err(|e| merge_error(ch, e))?;
        let mut header = merger
            .getMergedHeader()
            .tryClone()
            .map_err(|e| hts::write_error(ch, e.into(), &output))?;
        for comment in comments {
            header.addComment(&comment);
        }
        header.setSortOrder(order);
        // The record writer takes a reader for its header. Supply just the
        // merged SAM header in memory, without reopening any path. Its block
        // sink preserves pending BAI bytes and exception causes on EFBIG.
        let text = header.getSAMString();
        let header_only = SamReaderFactory::makeDefault()
            .setValidationStringency(ValidationStringency::SILENT)
            .openResource(SamInputResource::ofInputStream(text.as_bytes()))
            .map_err(|e| hts::exception(ch, e.className(), e.getMessage()))?;
        let mut writer = hts::writer(ch, &header_only, &output, &opts)?;
        let mut sorter = if presorted {
            None
        } else {
            let header = writer
                .bam
                .getSharedHeader()
                .ok_or_else(|| Fault::Internal("missing output header".into()))?;
            Some(sort::Sorter::new(ch, header, &opts)?)
        };
        let result = (|| {
            let mut progress = hts::Progress::new(ch)?;
            for item in iter {
                let rec = item.map_err(|e| merge_error(ch, e))?;
                if let Some(sorter) = &mut sorter {
                    sorter
                        .add(rec.clone())
                        .map_err(|e| hts::write_error(ch, e, &output))?;
                    progress.record(ch, CLASS, "Processed", &rec)?;
                } else {
                    progress.add(ch, CLASS, &mut writer, &output, rec)?;
                }
            }
            sort::info(ch, CLASS, "Finished reading inputs.")
        })();
        if let Err(e) = result {
            std::mem::forget(writer);
            return Err(e);
        }
        let _ = reader.close();
        if let Some(sorter) = sorter {
            writer
                .bam
                .setSortOrderChecking(false)
                .map_err(|e| hts::write_error(ch, e, &output))?;
            if let Err(e) = sorter.drain(ch, &output, |ch, rec| {
                writer
                    .bam
                    .addAlignment(rec)
                    .map_err(|e| hts::write_error(ch, e, &output))
            }) {
                std::mem::forget(writer);
                return Err(e);
            }
        }
        writer
            .bam
            .close()
            .map_err(|e| hts::write_error(ch, e, &output))?;
        Ok(0)
    }
}
