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
        let packed = io.policy == "SILENT"
            && intervals.is_none()
            && input.ends_with(".bam")
            && output.ends_with(".bam")
            && std::fs::metadata(input).is_ok_and(|m| m.is_file());
        if packed {
            reader.prepare_packed_bam_scan(0);
        }
        let (mut text, mut tags) = (String::new(), Vec::new());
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
                if selected
                    && (!packed || Self::try_packed_oa(&mut record, &mut text, &mut tags).is_none())
                {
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
    // The normal codec owns all fallbacks. For an unchanged simple BAM
    // frame, find NM without creating a linked list only to encode it again.
    // The existing checked insert validates the complete tag stream, including
    // duplicates, ordering, scalar widths, and any pre-existing OA.
    fn try_packed_oa(rec: &mut SAMRecord, text: &mut String, tags: &mut Vec<u8>) -> Option<()> {
        use std::fmt::Write;
        let name = rec.getReferenceName();
        if !name.is_ascii() || name.contains(',') {
            return None;
        }
        let raw = rec.getVariableBinaryRepresentation()?;
        let suffix = usize::try_from(rec.getAttributesBinarySize()).ok()?;
        let offset = raw.len().checked_sub(suffix)?;
        let len = usize::try_from(rec.getReadLength()).ok()?;
        let start = usize::try_from(rec.getReadNameLength().ok()?)
            .ok()?
            .checked_add(1)?;
        // The checked BAM edit below validates read consumption, the CIGAR
        // count and the CG fallback before changing any record bytes.
        if !(1..=0x0fff_ffff).contains(&len) {
            return None;
        }
        let end = offset.checked_sub(len.div_ceil(2) + len)?;
        let words = raw.get(start..end)?;
        let simple = words.len() == 4;
        if simple {
            if u32::from_le_bytes(*words.first_chunk::<4>()?) != (len as u32) << 4 {
                return None;
            }
        } else if !(8..=256).contains(&words.len()) || !words.len().is_multiple_of(4) {
            return None;
        }
        let strand = if rec.getReadNegativeStrandFlag() {
            '-'
        } else {
            '+'
        };
        text.clear();
        if rec.getReadUnmappedFlag() {
            write!(text, "*,0,{strand},*,255,;").ok()?;
        } else {
            // Build the decimal suffix directly in the retained buffer.
            // The simple CIGAR check above bounds len to 28 bits.
            text.reserve(name.len() + 44);
            text.push_str(name);
            text.push(',');
            push_decimal(text, rec.getAlignmentStart());
            text.push(',');
            text.push(strand);
            text.push(',');
            if simple {
                push_decimal(text, len as i32);
                text.push('M');
            } else {
                append_cigar_words(text, words)?;
            }
            text.push(',');
            push_decimal(text, rec.getMappingQuality());
            text.push(',');
            let mut input = raw.get(offset..)?;
            while !input.is_empty() {
                let (&[a, b, kind], tail) = input.split_first_chunk::<3>()?;
                if [a, b] == *b"NM" {
                    let byte = *tail.first()?;
                    let value = match kind {
                        b'C' => i32::from(byte),
                        b'c' => i32::from(byte as i8),
                        _ => return None,
                    };
                    push_decimal(text, value);
                    break;
                }
                input = match kind {
                    b'C' | b'c' => tail.get(1..)?,
                    b'Z' => tail.get(tail.iter().position(|v| *v == 0)? + 1..)?,
                    _ => return None,
                };
            }
            text.push(';');
        }
        rec.try_insert_bam_strings_with_buffer(
            &[(i16::from_le_bytes(*b"OA"), Some(text.as_str()))],
            tags,
        )
        .then_some(())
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
fn append_cigar_words(out: &mut String, words: &[u8]) -> Option<()> {
    use ruhtsjdk::htsjdk::samtools::CigarOperator;
    let (codes, rest) = words.as_chunks::<4>();
    if !rest.is_empty()
        || !(2..=64).contains(&codes.len())
        || (codes.len() == 2 && codes[0][0] & 15 == 4 && codes[1][0] & 15 == 3)
    {
        return None;
    }
    for &word in codes {
        let code = u32::from_le_bytes(word);
        let length = (code >> 4) as i32;
        if length == 0 || code & 15 > 8 {
            return None;
        }
        let op = CigarOperator::binaryToEnum((code & 15) as i32).ok()?;
        push_decimal(out, length);
        out.push(char::from(op.enumToCharacter()));
    }
    Some(())
}

#[cfg(test)]
#[test]
fn multiple_words_retain_order_and_reject_sentinel() {
    let bytes = |words: &[u32]| {
        words
            .iter()
            .flat_map(|v| v.to_le_bytes())
            .collect::<Vec<_>>()
    };
    let mut text = String::new();
    let v: Vec<u32> = (0..9).map(|op| ((op + 1) << 4) | op).collect();
    assert_eq!(append_cigar_words(&mut text, &bytes(&v)), Some(()));
    assert_eq!(text, "1M2I3D4N5S6H7P8=9X");
    for bad in [
        vec![16],
        vec![20, 19],
        vec![16, 0],
        vec![16, 25],
        vec![16; 65],
    ] {
        assert!(append_cigar_words(&mut text, &bytes(&bad)).is_none());
    }
    assert!(append_cigar_words(&mut text, &[1; 9]).is_none());
    text.clear();
    assert!(append_cigar_words(&mut text, &bytes(&[16; 64])).is_some());
    assert_eq!(text, "1M".repeat(64));
}

fn push_decimal(out: &mut String, value: i32) {
    if value < 0 {
        out.push('-');
    }
    let mut n = value.unsigned_abs();
    let mut digits = [0_u8; 10];
    let mut i = digits.len();
    loop {
        i -= 1;
        digits[i] = b'0' + (n % 10) as u8;
        n /= 10;
        if n == 0 {
            break;
        }
    }
    for &digit in &digits[i..] {
        out.push(char::from(digit));
    }
}

#[cfg(test)]
#[test]
fn decimal_suffix_preserves_signed_values() {
    let mut out = String::new();
    for n in (-32768..=65535).chain([i32::MIN, i32::MAX, -100_000_000, 1_000_000_000]) {
        out.clear();
        out.push(',');
        push_decimal(&mut out, n);
        assert_eq!(out, format!(",{n}"));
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
