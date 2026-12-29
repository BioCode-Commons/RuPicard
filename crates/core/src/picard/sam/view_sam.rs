//! Port of Picard's ViewSam.
use crate::helpers::{
    hts_records::AlignmentIo,
    lifecycle::{PrintStream, system_out},
};
use crate::picard::cmdline::command_line_program::NativeResult;
use ruhtsjdk::htsjdk::samtools::{
    SAMRecord, SAMTextHeaderCodec, SamInputResource, SamReader, SamReaderError, SamReaderFactory,
    ValidationStringency,
    util::{AsciiWriter, IOUtil, IntervalList, SamRecordIntervalIteratorFactory},
};
use std::{
    cell::{Cell, RefCell},
    io::{self, Write},
};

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
// Suppress a trailing buffered fragment if the command ends before the last record.
struct Output<'a, W> {
    stream: &'a RefCell<PrintStream<W>>,
    discard: &'a Cell<bool>,
}
impl<W: Write> Write for Output<'_, W> {
    fn write(&mut self, bytes: &[u8]) -> io::Result<usize> {
        if !self.discard.get() {
            let mut stream = self.stream.borrow_mut();
            stream.write_all(bytes)?;
            stream.flush()?;
        }
        Ok(bytes.len())
    }
    fn flush(&mut self) -> io::Result<()> {
        self.stream.borrow_mut().flush()
    }
}
#[allow(non_snake_case)]
impl ViewSam {
    pub fn customCommandLineValidation(
        header_only: bool,
        records_only: bool,
    ) -> Option<Vec<String>> {
        (header_only && records_only)
            .then(|| vec!["Cannot specify both HEADER_ONLY=true and RECORDS_ONLY=true.".into()])
    }
    pub fn doWork(input: &str, selection: &Selection<'_>, io: &AlignmentIo) -> NativeResult<i32> {
        Self::writeSamText(input, selection, io, system_out())
    }
    /// The result is 1, without a message, if the text cannot be written.
    pub fn writeSamText<W: Write>(
        input: &str,
        selection: &Selection<'_>,
        io: &AlignmentIo,
        stream: PrintStream<W>,
    ) -> NativeResult<i32> {
        let mut factory = SamReaderFactory::makeDefault();
        factory.setValidationStringency(ValidationStringency::valueOf(&io.policy)?);
        factory.referenceSequenceNullable(io.reference.as_deref())?;
        let mut reader = factory.openResource(SamInputResource::of(input))?;
        let header = reader.getSharedFileHeader().ok_or("Missing SAM header")?;
        let mut records: Box<dyn Iterator<Item = Result<SAMRecord, SamReaderError>> + '_> =
            if let Some(path) = selection.intervals.filter(|_| !selection.header_only) {
                IOUtil::assertFileIsReadable(path)?;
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
        let stream = RefCell::new(stream);
        let failed = || stream.borrow_mut().check_error();
        let discard = Cell::new(false);
        let mut writer = AsciiWriter::new(Output {
            stream: &stream,
            discard: &discard,
        });
        let result = (|| -> NativeResult<i32> {
            if !selection.records_only {
                let mut text = Vec::new();
                SAMTextHeaderCodec::new().encodeWithVersion(&mut text, &header, true)?;
                writer.writeString(std::str::from_utf8(&text)?)?;
                writer.flush()?;
            }
            if !selection.header_only {
                let mut line = Vec::new();
                for item in records.by_ref() {
                    let rec = item?;
                    if failed() {
                        return Ok(1);
                    }
                    if selection
                        .unmapped
                        .is_some_and(|x| x != rec.getReadUnmappedFlag())
                        || selection
                            .failed
                            .is_some_and(|x| x != rec.getReadFailsVendorQualityCheckFlag())
                    {
                        continue;
                    }
                    line.clear();
                    rec.appendSAMString(&mut line)?;
                    if !line.ends_with(b"\n") {
                        line.push(b'\n');
                    }
                    writer.writeString(std::str::from_utf8(&line)?)?;
                }
            }
            writer.flush()?;
            Ok(i32::from(failed()))
        })();
        discard.set(!matches!(result, Ok(0)));
        drop(records);
        let _ = reader.close();
        result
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
#[cfg(test)]
#[test]
fn a_failed_write_ends_the_command_with_1() {
    // Takes `room` writes. The later ones fail, and `late` counts them.
    struct Pipe {
        text: Vec<u8>,
        room: usize,
        late: usize,
    }
    impl Write for &mut Pipe {
        fn write(&mut self, bytes: &[u8]) -> io::Result<usize> {
            if self.room == 0 {
                self.late += 1;
                return Err(io::ErrorKind::BrokenPipe.into());
            }
            self.room -= 1;
            self.text.extend_from_slice(bytes);
            Ok(bytes.len())
        }
        fn flush(&mut self) -> io::Result<()> {
            Ok(())
        }
    }
    let mut text = String::from("@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:chr1\tLN:1000\n");
    let header = text.len();
    for n in 0..10_000 {
        text += &format!("read{n}\t4\t*\t0\t0\t*\t*\t0\t0\tACGTACGT\tIIIIIIII\n");
    }
    let path = std::env::temp_dir().join(format!("rupicard-view-{}.sam", std::process::id()));
    std::fs::write(&path, &text).unwrap();
    let view = |header_only, room| {
        let mut pipe = Pipe {
            text: Vec::new(),
            room,
            late: 0,
        };
        let selection = Selection {
            header_only,
            ..Selection::default()
        };
        let (input, io) = (path.to_str().unwrap(), AlignmentIo::default());
        let stream = PrintStream::new(&mut pipe);
        let status = ViewSam::writeSamText(input, &selection, &io, stream).unwrap();
        assert!(text.as_bytes().starts_with(&pipe.text));
        (status, pipe.text.len(), pipe.late)
    };
    assert_eq!(view(false, usize::MAX), (0, text.len(), 0));
    assert_eq!(view(true, usize::MAX), (0, header, 0));
    // The header is a write of its own, and the records follow in blocks of 128 KiB.
    assert_eq!(view(true, 0), (1, 0, 1));
    assert_eq!(view(false, 0), (1, 0, 1));
    assert_eq!(view(false, 1), (1, header, 1));
    assert_eq!(view(false, 3), (1, header + 2 * 128 * 1024, 1));
    std::fs::remove_file(path).unwrap();
}
