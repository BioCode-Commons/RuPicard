//! Port of `picard/sam/markduplicates/MarkDuplicatesWithMateCigar.java` (owner: T17).

use super::mark_duplicates_with_mate_cigar_iterator::{Marker, Settings, ordered};
use super::util::abstract_mark_duplicates_command_line_program::{Programs, caps};
use super::util::mark_queue::Buffer;
use super::util::optical_duplicate_finder::{BASE, Finder};
use super::util::read_ends_for_mate_cigar::record_error;
use crate::helpers::hts_records as hts;
use crate::picard::cmdline::command_line_program::{Clp, Program};
use crate::picard::picard_exception::picard_exception;
use ruhtsjdk::htsjdk::samtools::{
    SAMFileWriterImpl, SAMRecord, SAMTagValue, SamReader, SamReaderFactory, SamReaderFactoryOption,
    ScoringStrategy, SortOrder, ValidationStringency,
};
use rupicard_boundary::channel::{Channel, Fault, Transport};
use rupicard_boundary::value::Value;
use rupicard_boundary::wire::JavaString;
use rupicard_spi::{
    arguments::{self, Handle, Target},
    bytes, runtime,
};
use std::collections::BTreeSet;
use std::sync::Arc;

const CLASS: &str = "picard.sam.markduplicates.MarkDuplicatesWithMateCigar";
const PARENT: &str = "picard.sam.markduplicates.util.AbstractMarkDuplicatesCommandLineProgram";

#[derive(Default)]
pub struct MarkDuplicatesWithMateCigar;

#[derive(Default)]
struct Chaining {
    programs: Programs,
    null: bool,
    intermediate: bool,
}

impl Chaining {
    fn update<T: Transport>(
        &mut self,
        ch: &mut Channel<T>,
        rec: &mut SAMRecord,
    ) -> Result<(), Fault> {
        let id = rec
            .getStringAttribute("PG")
            .map_err(|e| record_error(ch, e.into()))?;
        if let Some(new) = self.programs.get(id) {
            rec.setAttribute("PG", SAMTagValue::String(new))
                .map_err(|e| record_error(ch, e.into()))?;
        } else {
            let (flag, kind) = if id.is_none() {
                (&mut self.null, "no")
            } else {
                (&mut self.intermediate, "an intermediate")
            };
            if !*flag {
                *flag = true;
                let text = rec.toString().map_err(|e| record_error(ch, e))?;
                let message = format!(
                    "Encountered a record with {kind} program record, program group chaining will not occur for this read: {text}"
                );
                runtime::log(
                    ch,
                    CLASS,
                    runtime::Level::Warning,
                    None,
                    &[Value::Str(JavaString::of(&message))],
                )?;
                ch.flush()?;
            }
        }
        Ok(())
    }
}

fn count<T: Transport>(ch: &mut Channel<T>, fmt: &str, args: &[Value]) -> Result<(), Fault> {
    let msg = runtime::format(ch, fmt, args)?;
    runtime::log(ch, CLASS, runtime::Level::Info, None, &[Value::Str(msg)])?;
    ch.flush()
}

impl<T: Transport> Program<T> for MarkDuplicatesWithMateCigar {
    fn do_work(&mut self, clp: &mut Clp<'_, T>) -> Result<i32, Fault> {
        let opts = hts::common(clp)?;
        let Value::List(inputs) = hts::field(clp, PARENT, "INPUT")? else {
            return Err(Fault::Internal("missing inputs".into()));
        };
        let [Value::Str(input)] = inputs.as_slice() else {
            return Err(Fault::Internal("expected one input".into()));
        };
        let output = hts::file(clp, PARENT, "OUTPUT")?;
        let metrics = hts::file(clp, PARENT, "METRICS_FILE")?;
        let (
            Value::Int(distance),
            Value::Int(block),
            Value::Bool(skip),
            Value::Bool(remove),
            Value::Int(pixel),
            Value::Long(max_set),
            Value::Enum { name, .. },
            Value::Object { handle, .. },
        ) = (
            hts::field(clp, CLASS, "MINIMUM_DISTANCE")?,
            hts::field(clp, CLASS, "BLOCK_SIZE")?,
            hts::field(clp, CLASS, "SKIP_PAIRS_WITH_NO_MATE_CIGAR")?,
            hts::field(clp, PARENT, "REMOVE_DUPLICATES")?,
            hts::field(clp, BASE, "OPTICAL_DUPLICATE_PIXEL_DISTANCE")?,
            hts::field(clp, BASE, "MAX_OPTICAL_DUPLICATE_SET_SIZE")?,
            hts::field(clp, PARENT, "DUPLICATE_SCORING_STRATEGY")?,
            hts::field(clp, PARENT, "pgTagArgumentCollection")?,
        )
        else {
            return Err(Fault::Internal("invalid mate-cigar arguments".into()));
        };
        let Value::Bool(add_pg) = arguments::field_get(
            clp.ch,
            Target::Object(Handle(handle)),
            "picard.sam.util.PGTagArgumentCollection",
            "ADD_PG_TAG_TO_READS",
        )?
        else {
            return Err(Fault::Internal("missing PG setting".into()));
        };
        runtime::release(clp.ch, handle)?;
        bytes::assert_file_is_writable(clp.ch, &JavaString::of(&output))?;
        bytes::assert_file_is_writable(clp.ch, &JavaString::of(&metrics))?;
        let settings = Settings {
            distance,
            skip,
            remove,
            finder: Finder {
                distance: pixel,
                max_set,
            },
            scoring: ScoringStrategy::valueOf(&name.to_string_lossy()).map_err(Fault::Internal)?,
            caps: caps(runtime::memory(clp.ch)?.max)?,
        };
        let policy =
            ValidationStringency::valueOf(&opts.validation_stringency).map_err(Fault::Internal)?;
        let mut reader = SamReaderFactory::makeDefault()
            .setValidationStringency(policy)
            .enable([SamReaderFactoryOption::EAGERLY_DECODE])
            .open(input.to_string_lossy())
            .map_err(|e| hts::exception(clp.ch, e.className(), e.getMessage()))?;
        let header = reader
            .getSharedFileHeader()
            .ok_or_else(|| Fault::Internal("missing header".into()))?;
        let it = reader.iterator().map_err(|e| hts::read_error(clp.ch, e))?;
        let mut out = header
            .tryClone()
            .map_err(|e| hts::exception(clp.ch, e.className(), Some(e.getMessage())))?;
        if out.getSortOrder() != SortOrder::coordinate {
            return Err(picard_exception(
                clp.ch,
                &JavaString::of("This program requires inputs in coordinate SortOrder"),
            ));
        }

        // Only terminal programs appear in the chain. Reuse the JVM ordering
        // and ID allocation of MarkDuplicates, then set this subclass's PN.
        let mut chain = Chaining::default();
        let previous: BTreeSet<_> = out
            .getProgramRecords()
            .iter()
            .filter_map(|pg| pg.getPreviousProgramGroupId())
            .collect();
        for pg in out.getProgramRecords() {
            if let Some(id) = pg.getId()
                && !previous.contains(id)
            {
                chain.programs.see(Some(id));
            }
        }
        chain.programs.chain(clp, &settings.caps, &mut out)?;
        for pg in header.getProgramRecords() {
            if let Some(id) = chain.programs.get(pg.getId())
                && let Some(new) = out.getProgramRecordMut(id.as_str())
            {
                new.setProgramName(Some("MarkDuplicatesWithMateCigar"));
            }
        }
        let ch = &mut *clp.ch;
        let mut writer = hts::writer_with_header(ch, Arc::new(out), &output, &opts)?;
        let body = (|| {
            let buffer = Buffer::new(
                opts.max_records_in_ram
                    .unwrap_or_else(SAMFileWriterImpl::getDefaultMaxRecordsInRam),
                block,
                clp.tmp_dir.iter().map(JavaString::to_string_lossy),
                header.clone(),
                |r, _, duplicate| {
                    if let Some(r) = r {
                        r.setDuplicateReadFlag(duplicate);
                    }
                },
            );
            let mut marker = Marker::new(ch, header, it, buffer, settings)?;
            let mut next = marker.next(ch)?;
            let mut progress = hts::Progress::new(ch)?;
            while let Some(mut rec) = next {
                next = marker.next(ch)?;
                if let Some(other) = &next {
                    ordered(ch, &rec, other)?;
                }
                progress.record(ch, CLASS, "Read", &rec)?;
                if progress.count % 1_000_000 == 0 {
                    let mem = runtime::memory_after_gc(ch)?;
                    count(
                        ch,
                        "freeMemory: %d; totalMemory: %d; maxMemory: %d; output buffer size: %d; duplicate queue size: %d",
                        &[
                            Value::Long(mem.free),
                            Value::Long(mem.total),
                            Value::Long(mem.max),
                            Value::Long(marker.buffer.size()),
                            Value::Long(marker.queue.len() as i64),
                        ],
                    )?;
                }
                if add_pg {
                    chain.update(ch, &mut rec)?;
                }
                writer.add(ch, &mut rec, &output)?;
            }
            marker.close();
            Ok((marker, progress.count))
        })();
        let (marker, processed) = match body {
            Err(e) => {
                writer.abandon(ch)?;
                return Err(e);
            }
            Ok(pair) => pair,
        };
        writer.close(ch, &output)?;
        count(ch, "Processed %d records", &[Value::Long(processed)])?;
        count(
            ch,
            "Found %d records with no mate cigar optional tag.",
            &[Value::Long(marker.missing)],
        )?;
        count(
            ch,
            "Marking %d records as duplicates.",
            &[Value::Int(marker.queue.duplicates)],
        )?;
        count(
            ch,
            "Found %d optical duplicate clusters.",
            &[Value::Long(marker.libraries.optical_count())],
        )?;
        marker
            .libraries
            .write(clp, &marker.settings.caps, &metrics)?;
        Ok(0)
    }
}
