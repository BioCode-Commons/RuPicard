//! Port of `picard/sam/markduplicates/CheckDuplicateMarking.java` (owner: T17).

use crate::helpers::hts_pipeline2::bam_sort_error;
use crate::helpers::{hts_records as hts, hts_sort::info};
use crate::picard::cmdline::command_line_program::{Clp, Program};
use crate::picard::picard_exception::picard_exception_from;
use ruhtsjdk::htsjdk::samtools::util::SortingCollection;
use ruhtsjdk::htsjdk::samtools::{
    BAMRecordCodec, SAMFileWriterImpl, SAMRecord, SAMRecordComparator, SAMRecordError,
    SAMRecordQueryNameComparator, SamReader, SortOrder,
};
use rupicard_boundary::channel::{Channel, Fault, Transport};
use rupicard_boundary::value::Value;
use rupicard_boundary::wire::JavaString;
use rupicard_spi::{
    bytes,
    runtime::{self, Level},
};
use std::cell::OnceCell;
use std::fs::File;
use std::io::{BufWriter, Write};

const CLASS: &str = "picard.sam.markduplicates.CheckDuplicateMarking";
const WARNINGS: i32 = 100;

#[derive(Default)]
pub struct CheckDuplicateMarking;

struct Check {
    mode: String,
    name: String,
    duplicate: bool,
    bad: i32,
    progress: hts::Progress,
}

fn log<T: Transport>(ch: &mut Channel<T>, level: Level, message: JavaString) -> Result<(), Fault> {
    runtime::log(ch, CLASS, level, None, &[Value::Str(message)])?;
    ch.flush()
}

fn record_error<T: Transport>(ch: &mut Channel<T>, e: &SAMRecordError) -> Fault {
    hts::exception(ch, e.className(), e.getMessageOrNull().map(str::to_owned))
}

fn output_file<T: Transport>(
    ch: &mut Channel<T>,
    output: Option<&JavaString>,
) -> Result<Option<BufWriter<File>>, Fault> {
    let Some(path) = output else { return Ok(None) };
    match File::create(path.to_string_lossy()) {
        Ok(file) => Ok(Some(BufWriter::new(file))),
        Err(e) => {
            bytes::write_text(ch, bytes::Write::FileWriter, path, &[])?;
            Err(Fault::Internal(format!(
                "FileWriter succeeded after failed open: {e}"
            )))
        }
    }
}

impl Check {
    fn record<T: Transport>(
        &mut self,
        ch: &mut Channel<T>,
        rec: &SAMRecord,
        writer: &mut Option<BufWriter<File>>,
    ) -> Result<(), Fault> {
        if self.mode != "ALL" && rec.isSecondaryOrSupplementary()
            || self.mode == "PRIMARY_MAPPED_ONLY" && rec.getReadUnmappedFlag()
            || self.mode == "PRIMARY_PROPER_PAIR_ONLY"
                && !rec.getProperPairFlag().map_err(|e| record_error(ch, &e))?
        {
            return Ok(());
        }
        let name = rec
            .getReadName()
            .ok_or_else(|| Fault::Internal("missing query name".into()))?;
        if name != self.name {
            name.clone_into(&mut self.name);
            self.duplicate = rec.getDuplicateReadFlag();
        } else if self.duplicate != rec.getDuplicateReadFlag() {
            // Every mismatch is against the first retained alignment in the
            // group. Repeated names appear repeatedly in the output.
            self.bad = self.bad.wrapping_add(1);
            if self.bad <= WARNINGS {
                let message = runtime::format(
                    ch,
                    "Reads with queryname %s have different duplicate flags (at %s:%d)",
                    &[
                        Value::Str(JavaString::of(name)),
                        rec.getContig()
                            .map_or(Value::Null, |s| Value::Str(JavaString::of(s))),
                        Value::Int(rec.getStart()),
                    ],
                )?;
                log(ch, Level::Warning, message)?;
            }
            if self.bad == WARNINGS {
                log(
                    ch,
                    Level::Warning,
                    JavaString::of("Further warnings will be suppressed."),
                )?;
            }
            // PrintWriter swallows IOExceptions after a successful open.
            if let Some(f) = writer {
                let _ = writeln!(f, "{name}");
            }
        }
        self.progress.record(ch, CLASS, "Checked.", rec)
    }

    fn run<T: Transport>(
        &mut self,
        clp: &mut Clp<'_, T>,
        input: &str,
        output: Option<&JavaString>,
    ) -> Result<i32, Fault> {
        let opts = hts::common(clp)?;
        let ch = &mut *clp.ch;
        let mut reader = hts::pipeline_reader(ch, input, &opts.validation_stringency)?;
        let header = reader
            .getSharedFileHeader()
            .ok_or_else(|| Fault::Internal("missing header".into()))?;
        if header.getSortOrder() == SortOrder::queryname {
            let it = reader.iterator().map_err(|e| hts::read_error(ch, e))?;
            let mut writer = output_file(ch, output)?;
            for item in it {
                let rec = item.map_err(|e| hts::read_error(ch, e))?;
                self.record(ch, &rec, &mut writer)?;
            }
        } else {
            info(
                ch,
                CLASS,
                "Input file isn't queryname sorted. Sorting into temp space.",
            )?;
            let mut progress = hts::Progress::new(ch)?;
            let dir = runtime::property(ch, "java.io.tmpdir")?
                .ok_or_else(|| Fault::Internal("missing java.io.tmpdir".into()))?;
            let failed = OnceCell::new();
            let check = |ch: &mut Channel<T>| match failed.get() {
                None => Ok(()),
                Some(e) => Err(record_error(ch, e)),
            };
            let mut sorter = SortingCollection::newInstanceFromPaths(
                BAMRecordCodec::new(header),
                |a: &SAMRecord, b: &SAMRecord| {
                    if failed.get().is_some() {
                        return 0;
                    }
                    SAMRecordQueryNameComparator
                        .compare(a, b)
                        .unwrap_or_else(|e| {
                            let _ = failed.set(e);
                            0
                        })
                },
                opts.max_records_in_ram
                    .unwrap_or_else(SAMFileWriterImpl::getDefaultMaxRecordsInRam),
                [dir.to_string_lossy()],
            )
            .map_err(|e| hts::exception(ch, e.className(), e.getMessage()))?;
            for item in reader.iterator().map_err(|e| hts::read_error(ch, e))? {
                let rec = item.map_err(|e| hts::read_error(ch, e))?;
                let name = progress.observe(&rec);
                let result = sorter.add(rec);
                check(ch)?;
                result.map_err(|e| bam_sort_error(ch, e))?;
                progress.advance(ch, CLASS, "Read into sorter", name)?;
            }
            // Complete the sort before opening even a pre-existing OUTPUT.
            let it = sorter.iterator();
            check(ch)?;
            let it = it.map_err(|e| bam_sort_error(ch, e))?;
            let mut writer = output_file(ch, output)?;
            for item in it {
                check(ch)?;
                let rec = item.map_err(|e| hts::exception(ch, e.className(), e.getMessage()))?;
                self.record(ch, &rec, &mut writer)?;
            }
            sorter.cleanup();
        }
        if self.bad > 0 {
            let message = runtime::format(
                ch,
                "Found %d records that do not agree on their duplicate flag.",
                &[Value::Int(self.bad)],
            )?;
            log(ch, Level::Error, message)?;
        } else {
            info(ch, CLASS, "All records' duplicate markings agree.")?;
        }
        reader.close().map_err(|e| hts::read_error(ch, e))?;
        Ok(i32::from(self.bad > 0))
    }
}

impl<T: Transport> Program<T> for CheckDuplicateMarking {
    fn do_work(&mut self, clp: &mut Clp<'_, T>) -> Result<i32, Fault> {
        let input = hts::file(clp, CLASS, "INPUT")?;
        let output = match hts::field(clp, CLASS, "OUTPUT")? {
            Value::Null => None,
            Value::File(path) => {
                bytes::assert_file_is_writable(clp.ch, &path)?;
                Some(path)
            }
            _ => return Err(Fault::Internal("invalid output".into())),
        };
        let Value::Enum { name, .. } = hts::field(clp, CLASS, "MODE")? else {
            return Err(Fault::Internal("invalid mode".into()));
        };
        let mut check = Check {
            mode: name.to_string_lossy(),
            name: String::new(),
            duplicate: false,
            bad: 0,
            progress: hts::Progress::new(clp.ch)?,
        };
        match check.run(clp, &input, output.as_ref()) {
            Err(Fault::Thrown(t))
                if runtime::token_instanceof(clp.ch, t.id, "java.io.IOException")? =>
            {
                let message = JavaString::of(&format!("Error while reading input file {input}"));
                Err(picard_exception_from(clp.ch, &message, &t))
            }
            result => result,
        }
    }
}
