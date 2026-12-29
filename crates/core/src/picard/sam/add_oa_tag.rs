//! Port of Picard's AddOATag.
use crate::helpers::{
    exceptions, hts_records::AlignmentIo, lifecycle::log, progress::progress_logger,
    uncaught::describe,
};
use crate::picard::cmdline::command_line_program::NativeResult;
use ruhtsjdk::htsjdk::samtools::{
    SAMRecord, SAMTag, SAMTagValue, SamReader, TextTagCodec,
    util::{Interval, IntervalList, OverlapDetector},
};

use std::path::Path;

pub struct AddOATag;
#[allow(non_snake_case)]
impl AddOATag {
    pub fn doWork(
        input: &str,
        output: &str,
        intervals: Option<&str>,
        io: &AlignmentIo,
    ) -> NativeResult<i32> {
        match Self::write_tags(input, output, intervals, io) {
            Err(e) if exceptions::is_instance(&*e, "java.io.IOException") => {
                log("AddOATag").errorWithThrowable(&describe(&*e), [""; 0]);
                Ok(1)
            }
            result => result.map(|()| 0),
        }
    }

    fn write_tags(
        input: &str,
        output: &str,
        intervals: Option<&str>,
        io: &AlignmentIo,
    ) -> NativeResult<()> {
        exceptions::assert_file_opens(input, true)?;
        let reference = io.reference.as_deref();
        let inputs = [Some(Path::new(input)), reference].into_iter().flatten();
        io.refuse_input(inputs, output)?;
        let mut reader = io.reader(input)?;
        let header = reader.getSharedFileHeader().ok_or("Missing SAM header")?;
        let mut writer = io.writer(header, true, output)?;
        let progress = progress_logger("AddOATag", 10_000_000, "Wrote", "records");
        writer.setProgressLogger(Some(Box::new(progress)));
        // The original try-with-resources closes both streams even on a bad record.
        let result = (|| -> NativeResult<()> {
            let detector = Self::getOverlapDetectorFromIntervalListFile(intervals, 0, 0)?;
            for item in reader.iterator()? {
                let mut record = item?;
                let selected = match &detector {
                    None => true,
                    Some(d) => match record.getContig() {
                        None => false,
                        Some(name) => {
                            d.overlapsAny(&Interval::new(name, record.getStart(), record.getEnd()?))
                        }
                    },
                };
                if selected {
                    Self::setOATag(&mut record)?;
                }
                writer.addAlignment(record)?;
            }
            Ok(())
        })();
        let closed = writer.close();
        let input_closed = reader.close();
        result?;
        closed?;
        input_closed?;
        Ok(())
    }
    pub fn getOverlapDetectorFromIntervalListFile(
        path: Option<&str>,
        lhs_buffer: i32,
        rhs_buffer: i32,
    ) -> NativeResult<Option<OverlapDetector<Interval>>> {
        let Some(path) = path else { return Ok(None) };
        let list = IntervalList::fromFile(path)?.uniqued()?;
        let mut detector = OverlapDetector::new(lhs_buffer, rhs_buffer);
        detector.addAll(list.getIntervals(), list.getIntervals())?;
        Ok(Some(detector))
    }
    fn setOATag(rec: &mut SAMRecord) -> NativeResult<()> {
        let name = rec.getReferenceName();
        if name.contains(',') {
            return Err(exceptions::error(
                "picard.PicardException",
                format!(
                    "Reference name for record {} contains a comma character.",
                    rec.tryGetReadName()?.unwrap_or("null")
                ),
            )
            .into());
        }
        let strand = if rec.getReadNegativeStrandFlag() {
            '-'
        } else {
            '+'
        };
        let value = if rec.getReadUnmappedFlag() {
            format!("*,0,{strand},*,255,;")
        } else {
            format!(
                "{name},{},{strand},{},{},{};",
                rec.getAlignmentStart(),
                rec.tryGetCigarString()?.unwrap_or("null"),
                rec.getMappingQuality(),
                attribute_text(rec, "NM")?
            )
        };
        let tag = attribute_text(rec, "OA")? + &value;
        rec.setAttribute(SAMTag::OA, SAMTagValue::String(tag))?;
        Ok(())
    }
}
fn attribute_text(rec: &SAMRecord, key: &str) -> NativeResult<String> {
    Ok(match rec.getAttribute(key)? {
        None => String::new(),
        Some(SAMTagValue::String(s)) => s.clone(),
        Some(value) => TextTagCodec::new().encode(key, value)?[5..].to_owned(),
    })
}
#[cfg(test)]
#[test]
fn append_strand_and_missing_fields() -> NativeResult<()> {
    let mut rec = SAMRecord::new(None);
    rec.setReferenceName("chr2")?;
    rec.setAlignmentStart(11);
    rec.setMappingQuality(30);
    rec.setCigarString("3M");
    AddOATag::setOATag(&mut rec)?;
    rec.setReadNegativeStrandFlag(true);
    rec.setReadUnmappedFlag(true);
    AddOATag::setOATag(&mut rec)?;
    assert_eq!(
        attribute_text(&rec, "OA")?,
        "chr2,11,+,3M,30,;*,0,-,*,255,;"
    );
    Ok(())
}
#[cfg(test)]
#[test]
fn operators_and_signed_values_are_written_like_in_java() -> NativeResult<()> {
    for (position, distance) in [
        (1, 0),
        (i32::MAX, i32::MIN),
        (-7, -100_000_000),
        (0, 65_535),
    ] {
        let mut rec = SAMRecord::new(None);
        rec.setReferenceName("chr2")?;
        rec.setAlignmentStart(position);
        rec.setMappingQuality(255);
        rec.setCigarString("1M2I3D4N5S6H7P8=9X");
        rec.setAttribute("NM", SAMTagValue::Integer(distance))?;
        AddOATag::setOATag(&mut rec)?;
        assert_eq!(
            attribute_text(&rec, "OA")?,
            format!("chr2,{position},+,1M2I3D4N5S6H7P8=9X,255,{distance};")
        );
    }
    Ok(())
}
