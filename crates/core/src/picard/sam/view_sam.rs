//! Port of Picard's ViewSam.
use crate::helpers::{
    hts_records::{self as hts, AlignmentIo},
    hts_records2::flag,
};
use crate::picard::cmdline::command_line_program::{Clp, NativeResult, Program};
use ruhtsjdk::htsjdk::samtools::{
    SAMRecord, SAMTextHeaderCodec, SamInputResource, SamReader, SamReaderError, SamReaderFactory,
    ValidationStringency,
    util::{AsciiWriter, IntervalList, SamRecordIntervalIteratorFactory},
};
use rupicard_boundary::{
    channel::{Fault, Transport},
    value::Value,
    wire::JavaString,
};
use std::{
    cell::Cell,
    io::{self, Write},
};

const CLASS: &str = "picard.sam.ViewSam";
#[derive(Default)]
pub struct ViewSam;
#[derive(Default)]
pub struct Selection<'a> {
    pub header_only: bool,
    pub records_only: bool,
    pub unmapped: Option<bool>,
    pub failed: Option<bool>,
    pub intervals: Option<&'a str>,
}
impl Selection<'_> {
    pub fn status(value: &str, positive: &str, negative: &str) -> NativeResult<Option<bool>> {
        match value {
            "All" => Ok(None),
            v if v == negative => Ok(Some(true)),
            v if v == positive => Ok(Some(false)),
            _ => Err(format!("Expected {positive}, {negative} or All, got {value}").into()),
        }
    }
}
// Suppress a trailing buffered fragment if reading the next record failed.
struct Output<'a, W> {
    sink: W,
    discard: &'a Cell<bool>,
}
impl<W: Write> Write for Output<'_, W> {
    fn write(&mut self, bytes: &[u8]) -> io::Result<usize> {
        if !self.discard.get() {
            self.sink.write_all(bytes)?;
            self.sink.flush()?;
        }
        Ok(bytes.len())
    }
    fn flush(&mut self) -> io::Result<()> {
        self.sink.flush()
    }
}
#[allow(non_snake_case)]
impl ViewSam {
    pub fn customCommandLineValidation(
        header_only: bool,
        records_only: bool,
    ) -> Option<&'static str> {
        (header_only && records_only)
            .then_some("Cannot specify both HEADER_ONLY=true and RECORDS_ONLY=true.")
    }
    pub fn doWork(input: &str, selection: &Selection<'_>, io: &AlignmentIo) -> NativeResult<()> {
        if let Some(reason) =
            Self::customCommandLineValidation(selection.header_only, selection.records_only)
        {
            return Err(reason.into());
        }
        Self::writeSamText(input, selection, io, io::stdout().lock())
    }
    pub fn writeSamText<W: Write>(
        input: &str,
        selection: &Selection<'_>,
        io: &AlignmentIo,
        sink: W,
    ) -> NativeResult<()> {
        let mut factory = SamReaderFactory::makeDefault();
        factory.setValidationStringency(ValidationStringency::valueOf(&io.policy)?);
        factory.referenceSequenceNullable(io.reference.as_deref())?;
        let mut reader = factory.openResource(SamInputResource::of(input))?;
        let header = reader.getSharedFileHeader().ok_or("Missing SAM header")?;
        let mut records: Box<dyn Iterator<Item = Result<SAMRecord, SamReaderError>> + '_> =
            if let Some(path) = selection.intervals.filter(|_| !selection.header_only) {
                let list = IntervalList::fromFile(path)?.uniqued()?;
                let indexed = reader.hasIndex();
                Box::new(
                    SamRecordIntervalIteratorFactory::new().makeSamRecordIntervalIterator(
                        &mut reader,
                        list.getIntervals(),
                        indexed,
                    )?,
                )
            } else {
                Box::new(reader.iterator()?)
            };
        let discard = Cell::new(false);
        let mut writer = AsciiWriter::new(Output {
            sink,
            discard: &discard,
        });
        let result = (|| -> NativeResult<()> {
            if !selection.records_only {
                let mut text = Vec::new();
                SAMTextHeaderCodec::new().encodeWithVersion(&mut text, &header, true)?;
                writer.writeString(std::str::from_utf8(&text)?)?;
                writer.flush()?;
            }
            if !selection.header_only {
                for item in records.by_ref() {
                    let rec = item?;
                    if selection
                        .unmapped
                        .is_some_and(|x| x != rec.getReadUnmappedFlag())
                        || selection
                            .failed
                            .is_some_and(|x| x != rec.getReadFailsVendorQualityCheckFlag())
                    {
                        continue;
                    }
                    let line = rec.getSAMString()?;
                    writer.writeString(&line)?;
                    if !line.ends_with('\n') {
                        writer.writeChar(10)?;
                    }
                }
            }
            writer.flush()?;
            Ok(())
        })();
        discard.set(result.is_err());
        drop(records);
        let _ = reader.close();
        result
    }
}
fn selected<T: Transport>(
    clp: &mut Clp<'_, T>,
    key: &str,
    negative: &str,
) -> Result<Option<bool>, Fault> {
    let Value::Enum { name, .. } = hts::field(clp, CLASS, key)? else {
        return Err(Fault::InvalidInput(format!("missing {key}")));
    };
    let name = name.to_string_lossy();
    Ok((name != "All").then_some(name == negative))
}
impl<T: Transport> Program<T> for ViewSam {
    fn custom_command_line_validation(
        &mut self,
        clp: &mut Clp<'_, T>,
    ) -> Result<Option<Vec<Option<JavaString>>>, Fault> {
        Ok(Self::customCommandLineValidation(
            flag(clp, CLASS, "HEADER_ONLY")?,
            flag(clp, CLASS, "RECORDS_ONLY")?,
        )
        .map(|s| vec![Some(JavaString::of(s))]))
    }
    fn do_work(&mut self, clp: &mut Clp<'_, T>) -> Result<i32, Fault> {
        let Value::Str(input) = hts::field(clp, CLASS, "INPUT")? else {
            return Err(Fault::InvalidInput("missing INPUT".into()));
        };
        let path = match hts::field(clp, CLASS, "INTERVAL_LIST")? {
            Value::File(f) => Some(f.to_string_lossy()),
            Value::Null => None,
            _ => return Err(Fault::InvalidInput("invalid INTERVAL_LIST".into())),
        };
        let selection = Selection {
            header_only: flag(clp, CLASS, "HEADER_ONLY")?,
            records_only: flag(clp, CLASS, "RECORDS_ONLY")?,
            unmapped: selected(clp, "ALIGNMENT_STATUS", "Unaligned")?,
            failed: selected(clp, "PF_STATUS", "NonPF")?,
            intervals: path.as_deref(),
        };
        Self::doWork(
            &input.to_string_lossy(),
            &selection,
            &AlignmentIo::from_clp(clp)?,
        )
        .map(|_| 0)
        .map_err(|e| Fault::InvalidInput(e.to_string()))
    }
}
#[cfg(test)]
#[test]
fn filters_and_validation() {
    assert!(ViewSam::customCommandLineValidation(true, true).is_some());
    assert_eq!(
        Selection::status("NonPF", "PF", "NonPF").unwrap(),
        Some(true)
    );
    assert!(Selection::status("invalid", "Aligned", "Unaligned").is_err());
}
