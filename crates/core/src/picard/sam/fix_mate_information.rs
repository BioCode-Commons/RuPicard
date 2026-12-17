//! Port of `picard/sam/FixMateInformation.java` (owner: T03).
use crate::helpers::{
    hts_records as hts, hts_records2 as bam, hts_records3 as records, hts_sort::info,
};
use crate::picard::cmdline::command_line_program::{Clp, Program};
use crate::picard::picard_exception::picard_exception;
use ruhtsjdk::htsjdk::samtools::{SAMRecord, SamReader, SortOrder};
use rupicard_boundary::channel::{Channel, Fault, Transport};
use rupicard_boundary::value::Value;
use rupicard_boundary::wire::JavaString;
use rupicard_spi::{bytes, runtime};
use std::sync::Arc;

const CLASS: &str = "picard.sam.FixMateInformation";

#[derive(Default)]
pub struct FixMateInformation;

impl<T: Transport> Program<T> for FixMateInformation {
    fn do_work(&mut self, clp: &mut Clp<'_, T>) -> Result<i32, Fault> {
        let opts = hts::common(clp)?;
        let Value::List(inputs) = hts::field(clp, CLASS, "INPUT")? else {
            return Err(Fault::Internal("missing INPUT list".into()));
        };
        let [Value::File(input)] = inputs.as_slice() else {
            return Err(Fault::Internal("expected one INPUT".into()));
        };
        let mut reader = hts::pipeline_reader(
            clp.ch,
            &input.to_string_lossy(),
            &opts.validation_stringency,
        )?;
        let original = reader
            .getSharedFileHeader()
            .ok_or_else(|| Fault::Internal("missing SAM header".into()))?;
        let output = hts::file(clp, CLASS, "OUTPUT")?;
        let output = runtime::file_absolute_path(clp.ch, &JavaString::of(&output))?;
        bytes::assert_file_is_writable(clp.ch, &output)?;
        let output = output.to_string_lossy();
        let direct = bam::flag(clp, CLASS, "ASSUME_SORTED")?
            || original.getSortOrder() == SortOrder::queryname;
        let mut mates = records::Mates::new(
            bam::flag(clp, CLASS, "ADD_MATE_CIGAR")?,
            bam::flag(clp, CLASS, "IGNORE_MISSING_MATES")?,
        );
        let order = match hts::field(clp, CLASS, "SORT_ORDER")? {
            Value::Enum { name, .. } => {
                SortOrder::valueOf(&name.to_string_lossy()).map_err(Fault::Internal)?
            }
            _ => original.getSortOrder(),
        };
        let ch = &mut *clp.ch;
        let overlap = direct && reader.isAsynchronous();
        let mut it = reader.iterator().map_err(|e| hts::read_error(ch, e))?;
        // PeekableIterator primes the first element before writer creation.
        let mut first = None;
        let names = if direct {
            first = it.next().transpose().map_err(|e| hts::read_error(ch, e))?;
            None
        } else {
            info(ch, CLASS, "Sorting input into queryname order.")?;
            let mut names = records::query_sorter(ch, &original, &opts)?;
            for item in it.by_ref() {
                let rec = item.map_err(|e| hts::read_error(ch, e))?;
                names
                    .add(rec)
                    .map_err(|e| hts::write_error(ch, e, &output))?;
            }
            info(ch, CLASS, "Sorting by queryname complete.")?;
            Some(names)
        };
        info(
            ch,
            CLASS,
            &format!("Output will be sorted by {}", order.name()),
        )?;
        let mut header = original
            .tryClone()
            .map_err(|e| hts::write_error(ch, e.into(), &output))?;
        header.setSortOrder(order);
        if opts.create_index && order != SortOrder::coordinate {
            return Err(picard_exception(
                ch,
                &JavaString::of("Can't CREATE_INDEX unless sort order is coordinate"),
            ));
        }
        let header = Arc::new(header);
        let mut writer = hts::writer_with_header(ch, header.clone(), &output, &opts)?;
        let result = (|| {
            let query = order == SortOrder::queryname;
            let mut sorted = records::output_sorter(ch, header, &opts, query)?;
            info(
                ch,
                CLASS,
                "Traversing query name sorted records and fixing up mate pair information.",
            )?;
            let mut progress = hts::Progress::new(ch)?;
            // A query-ordered BAM can stream directly from the mate grouper.
            // Only the progress logger can publish effects during this traversal.
            let stream = sorted.is_none();
            let fix = |ch: &mut Channel<T>, writer: &mut hts::Writer| {
                let mut emit = |ch: &mut Channel<T>, rec: SAMRecord| {
                    if stream {
                        return progress.add(ch, CLASS, writer, &output, rec);
                    }
                    let name = progress.observe(&rec);
                    records::add(ch, writer, &output, &mut sorted, rec)?;
                    progress.advance(ch, CLASS, "Processed", name)
                };
                if let Some(names) = names {
                    names.drain(ch, &output, |ch, rec| mates.push(ch, Some(rec), &mut emit))?;
                } else {
                    mates.push(ch, first, &mut emit)?;
                    for item in it.by_ref() {
                        let rec = item.map_err(|e| hts::read_error(ch, e))?;
                        mates.push(ch, Some(rec), &mut emit)?;
                    }
                }
                mates.push(ch, None, emit)
            };
            if overlap && stream {
                writer.pipeline(ch, &output, &opts, fix)?;
            } else {
                fix(ch, &mut writer)?;
            }
            it.close();
            info(
                ch,
                CLASS,
                if query {
                    "Closing output file."
                } else {
                    "Finished processing reads; re-sorting output file."
                },
            )?;
            writer.pipeline(ch, &output, &opts, |ch, writer| {
                records::drain(ch, writer, &output, sorted)
            })?;
            writer.close(ch, &output)
        })();
        if let Err(error) = result {
            writer.abandon(ch)?;
            return Err(error);
        }
        drop(it);
        let _ = reader.close();
        Ok(0)
    }
}
