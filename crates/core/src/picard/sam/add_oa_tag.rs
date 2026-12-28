//! Port of Picard's AddOATag.
use crate::helpers::hts_records::AlignmentIo;
use crate::picard::cmdline::command_line_program::NativeResult;
use ruhtsjdk::htsjdk::samtools::{
    SAMRecord, SAMTag, SAMTagValue, SamReader, TextTagCodec,
    util::{Interval, IntervalList, OverlapDetector},
};

pub struct AddOATag;
#[allow(non_snake_case)]
impl AddOATag {
    pub fn doWork(
        input: &str,
        output: &str,
        intervals: Option<&str>,
        io: &AlignmentIo,
    ) -> NativeResult<()> {
        io.check_conversion(input, output)?;
        let mut reader = io.reader(input)?;
        let header = reader.getSharedFileHeader().ok_or("Missing SAM header")?;
        let mut writer = io.writer(header, true, output)?;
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
            return Err(format!(
                "Reference name for record {} contains a comma character.",
                rec.getReadName().unwrap_or("null")
            )
            .into());
        }
        let strand = if rec.getReadNegativeStrandFlag() {
            '-'
        } else {
            '+'
        };
        let mut tag = attribute_text(rec, "OA")?;
        use std::fmt::Write;
        if rec.getReadUnmappedFlag() {
            write!(tag, "*,0,{strand},*,255,;")?;
        } else {
            write!(
                tag,
                "{name},{},{strand},{},{},{};",
                rec.getAlignmentStart(),
                rec.tryGetCigarString()?.unwrap_or("null"),
                rec.getMappingQuality(),
                attribute_text(rec, "NM")?
            )?;
        }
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
