//! Port of `picard/sam/markduplicates/SimpleMarkDuplicatesWithMateCigar.java` (owner: T17).

use super::util::abstract_mark_duplicates_command_line_program::{Options, caps};
use super::util::library_id_generator::Libraries;
use super::util::optical_duplicate_finder::locate;
use super::util::read_ends_for_mark_duplicates::{End, FR, RF};
use crate::helpers::{hts_records as hts, hts_sort::Sorter};
use crate::picard::cmdline::command_line_program::{Clp, Program};
use crate::picard::picard_exception::picard_exception;
use ruhtsjdk::htsjdk::samtools::util::SortingCollection;
use ruhtsjdk::htsjdk::samtools::{
    BAMRecordCodec, DuplicateSet, DuplicateSetIterator, SAMFileWriterImpl, SAMRecord,
    SAMRecordComparator, SAMRecordDuplicateComparator, SAMRecordError, SamReader, SamReaderFactory,
    SamReaderFactoryOption, SortOrder, ValidationStringency,
};
use rupicard_boundary::batch::Caps;
use rupicard_boundary::channel::{Channel, Fault, Transport};
use rupicard_boundary::value::Value;
use rupicard_boundary::wire::JavaString;
use rupicard_spi::{bytes, runtime};
use std::{cell::OnceCell, collections::BTreeSet, sync::Arc};

// SimpleMarkDuplicatesWithMateCigar uses the other command's logger.
const LOG: &str = "picard.sam.markduplicates.MarkDuplicatesWithMateCigar";

#[derive(Default)]
pub struct SimpleMarkDuplicatesWithMateCigar;

fn error<T: Transport>(ch: &mut Channel<T>, e: SAMRecordError) -> Fault {
    hts::exception(ch, e.className(), e.getMessageOrNull().map(str::to_owned))
}

fn both_mapped(rec: &SAMRecord) -> Result<bool, SAMRecordError> {
    Ok(rec.getReadPairedFlag() && !rec.getReadUnmappedFlag() && !rec.getMateUnmappedFlag()?)
}

fn optical_end(rec: &SAMRecord) -> Result<End, SAMRecordError> {
    let a = rec.getReadNegativeStrandFlag();
    let b = rec.getMateNegativeStrandFlag()?;
    let optical_orientation = match if rec.getFirstOfPairFlag()? {
        (a, b)
    } else {
        (b, a)
    } {
        (false, false) => 2,
        (false, true) => FR,
        (true, true) => 4,
        (true, false) => RF,
    };
    // ReadEnds (not a scored fragment). Simple never assigns a read
    // group index, even for a record with a known library.
    Ok(End {
        library: 0,
        barcode: [0; 3],
        first: (-1, -1),
        orientation: 0,
        second: (-1, -1),
        tile: -1,
        x: -1,
        y: -1,
        index: 0,
        mate_index: -1,
        rg: -1,
        optical_orientation,
        score: 0,
    })
}

struct Mark<'a> {
    opts: &'a Options,
    caps: &'a Caps,
    libraries: Libraries,
    progress: hts::Progress,
    duplicates: i32,
    warned: bool,
}

impl Mark<'_> {
    fn accept<T: Transport>(
        &mut self,
        ch: &mut Channel<T>,
        mut set: DuplicateSet,
        output: &mut Sorter,
    ) -> Result<(), Fault> {
        let rep = set
            .getRepresentative()
            .ok_or_else(|| Fault::Internal("empty duplicate set".into()))?;
        let track = both_mapped(rep).map_err(|e| error(ch, e))?
            && rep.getFirstOfPairFlag().map_err(|e| error(ch, e))?;
        let mut seen = BTreeSet::new();
        let mut ends = Vec::new();
        for rec in set.getRecordsMut(true).map_err(|e| error(ch, e))? {
            let duplicate = rec.getDuplicateReadFlag();
            self.libraries
                .record(rec, duplicate)
                .map_err(|e| error(ch, e))?;
            if !rec.isSecondaryOrSupplementary() {
                if duplicate {
                    self.duplicates = self.duplicates.wrapping_add(1);
                }
                if track && both_mapped(rec).map_err(|e| error(ch, e))? {
                    let name = rec
                        .getReadName()
                        .ok_or_else(|| Fault::Internal("missing read name".into()))?;
                    if seen.insert(name.to_owned()) {
                        let mut end = optical_end(rec).map_err(|e| error(ch, e))?;
                        locate(ch, &mut end, name, -1, &mut self.warned)?;
                        if end.tile != -1 && rec.getReadGroup().map_err(|e| error(ch, e))?.is_some()
                        {
                            end.library = self.libraries.id(rec).map_err(|e| error(ch, e))?;
                        }
                        ends.push(end);
                    }
                }
            }
            if !self.opts.remove || !duplicate {
                // The Simple command requests its PG chain before reading
                // any PG tags. pgIdsSeen and the replacement map are empty.
                rec.getStringAttribute("PG")
                    .map_err(|e| error(ch, e.into()))?;
                rec.setAttribute("PG", None)
                    .map_err(|e| error(ch, e.into()))?;
                output
                    .add(rec.clone())
                    .map_err(|e| hts::write_error(ch, e, &self.opts.output))?;
                self.progress.record(ch, LOG, "Read", rec)?;
            }
        }
        if ends.len() > 1 {
            let flags = self.opts.finder.find(ch, self.caps, &ends, 0)?;
            let optical = flags.iter().filter(|&&v| v).count() as i32;
            self.libraries
                .count_set(ends[0].library, ends.len() as i32, optical);
        }
        Ok(())
    }

    fn report<T: Transport>(self, clp: &mut Clp<'_, T>) -> Result<(), Fault> {
        for (fmt, n) in [
            (
                "Found %d optical duplicate clusters.",
                Value::Long(self.libraries.optical_count()),
            ),
            ("Processed %d records", Value::Long(self.progress.count)),
            (
                "Marking %d records as duplicates.",
                Value::Int(self.duplicates),
            ),
        ] {
            let msg = runtime::format(clp.ch, fmt, &[n])?;
            runtime::log(clp.ch, LOG, runtime::Level::Info, None, &[Value::Str(msg)])?;
        }
        clp.ch.flush()?;
        self.libraries.write(clp, self.caps, &self.opts.metrics)
    }
}

impl<T: Transport> Program<T> for SimpleMarkDuplicatesWithMateCigar {
    fn do_work(&mut self, clp: &mut Clp<'_, T>) -> Result<i32, Fault> {
        run(clp, None)
    }
}

pub(super) fn run<T: Transport>(
    clp: &mut Clp<'_, T>,
    mut umi: Option<&mut super::umi_aware_duplicate_set_iterator::Umis>,
) -> Result<i32, Fault> {
    let opts = Options::read(clp)?;
    let ch = &mut *clp.ch;
    bytes::assert_file_is_writable(ch, &JavaString::of(&opts.output))?;
    bytes::assert_file_is_writable(ch, &JavaString::of(&opts.metrics))?;
    let caps = caps(runtime::memory(ch)?.max)?;
    let policy = ValidationStringency::valueOf(&opts.common.validation_stringency)
        .map_err(Fault::Internal)?;
    // One reader: its route admits exactly one INPUT.
    let [input] = opts.inputs.as_slice() else {
        return Err(Fault::Internal("expected one INPUT".into()));
    };
    let mut reader = SamReaderFactory::makeDefault()
        .setValidationStringency(policy)
        .setUseAsyncIo(hts::threads() > 1)
        .enable([SamReaderFactoryOption::EAGERLY_DECODE])
        .open(input)
        .map_err(|e| hts::exception(ch, e.className(), e.getMessage()))?;
    let header = reader
        .getSharedFileHeader()
        .ok_or_else(|| Fault::Internal("missing header".into()))?;
    let mut it = reader.iterator().map_err(|e| hts::read_error(ch, e))?;
    let mut out = header
        .tryClone()
        .map_err(|e| hts::exception(ch, e.className(), Some(e.getMessage())))?;
    if let Some(order) = opts.assume {
        out.setSortOrder(order);
    }
    if out.getSortOrder() != SortOrder::coordinate {
        return Err(picard_exception(
            ch,
            &JavaString::of("This program requires inputs in coordinate SortOrder"),
        ));
    }
    let out = Arc::new(out);
    let mut writer = hts::writer_with_header(ch, out.clone(), &opts.output, &opts.common)?;
    let body = (|| {
        let mut output = Sorter::new(ch, out, &opts.common)?;
        let cmp = Arc::new(SAMRecordDuplicateComparator::withHeader(&header));
        cmp.setScoringStrategy(opts.scoring);
        // Use the template's temporary directory for both passes.
        // DuplicateSetIterator's implicit sort uses the process default.
        let dir = runtime::property(ch, "java.io.tmpdir")?
            .ok_or_else(|| Fault::Internal("missing java.io.tmpdir".into()))?;
        let failed = OnceCell::<SAMRecordError>::new();
        let check = |ch: &mut Channel<T>| match failed.get() {
            None => Ok(()),
            Some(e) => Err(error(ch, e.clone())),
        };
        let mut sort = SortingCollection::newInstanceFromPaths(
            BAMRecordCodec::new(header.clone()),
            |a: &SAMRecord, b: &SAMRecord| {
                if failed.get().is_some() {
                    return 0;
                }
                cmp.compare(a, b).unwrap_or_else(|e| {
                    let _ = failed.set(e);
                    0
                })
            },
            opts.common
                .max_records_in_ram
                .unwrap_or_else(SAMFileWriterImpl::getDefaultMaxRecordsInRam),
            [dir.to_string_lossy()],
        )
        .map_err(|e| hts::exception(ch, e.className(), e.getMessage()))?;
        for row in it.by_ref() {
            let result = sort.add(row.map_err(|e| hts::read_error(ch, e))?);
            check(ch)?;
            result.map_err(|e| hts::exception(ch, e.className(), e.getMessage()))?;
        }
        it.close();
        let sorted = sort.iterator();
        check(ch)?;
        let sorted = sorted.map_err(|e| hts::exception(ch, e.className(), e.getMessage()))?;
        let mut sets =
            DuplicateSetIterator::withComparator(sorted, header.clone(), true, Some(cmp.clone()))
                .map_err(|e| hts::exception(ch, e.className(), e.getMessage()))?;
        check(ch)?;
        let mut mark = Mark {
            opts: &opts,
            caps: &caps,
            libraries: Libraries::new(&header),
            progress: hts::Progress::new(ch)?,
            duplicates: 0,
            warned: false,
        };
        for set in sets.by_ref() {
            check(ch)?;
            let set = set.map_err(|e| hts::exception(ch, e.className(), e.getMessage()))?;
            if let Some(u) = umi.as_deref_mut() {
                for subset in u.process(ch, &caps, set)? {
                    mark.accept(ch, subset, &mut output)?;
                }
            } else {
                mark.accept(ch, set, &mut output)?;
            }
        }
        sets.close();
        if let Some(u) = umi {
            u.close(ch, &caps)?;
        }
        writer.set_sort_order_checking(ch, false, &opts.output)?;
        writer.pipeline(ch, &opts.output, &opts.common, |ch, writer| {
            output.drain(ch, &opts.output, |ch, mut rec| {
                writer.add(ch, &mut rec, &opts.output)
            })
        })?;
        Ok(mark)
    })();
    let mark = match body {
        Ok(mark) => mark,
        Err(e) => {
            writer.abandon(ch)?;
            return Err(e);
        }
    };
    writer.close(ch, &opts.output)?;
    mark.report(clp)?;
    Ok(0)
}
