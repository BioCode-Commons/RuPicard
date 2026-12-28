//! Port of picard/reference/NormalizeFasta.java.
use crate::helpers::{
    hts_fastq::{flag, number},
    hts_records::paths,
};
use crate::picard::cmdline::command_line_program::{Clp, NativeResult, Program, check_files};
use ruhtsjdk::htsjdk::samtools::reference::ReferenceSequenceFileFactory;
use ruhtsjdk::htsjdk::samtools::util::IOUtil;
use rupicard_boundary::channel::{Fault, Transport};
use std::io::Write;

const CLASS: &str = "picard.reference.NormalizeFasta";
#[derive(Default)]
pub struct NormalizeFasta;

pub(super) fn write_sequence(
    out: &mut impl Write,
    name: &str,
    bases: &[u8],
    width: i32,
    empty_line: bool,
) -> NativeResult<()> {
    if width == 0 && bases.len() > 1 {
        return Err("/ by zero".into());
    }
    writeln!(out, ">{name}")?;
    if bases.is_empty() {
        if empty_line {
            writeln!(out)?;
        } else {
            eprintln!("Sequence {name} contains 0 bases.");
        }
    }
    let columns = (width.unsigned_abs() as usize).max(1);
    // Check ordinary bases once per sequence rather than at every line.
    // Keep the same writes at the original boundaries, including failures.
    if bases.len() >= 512 && bases.is_ascii() {
        for line in bases.chunks(columns) {
            out.write_all(line)?;
            out.write_all(b"\n")?;
        }
        return Ok(());
    }
    for line in bases.chunks(columns) {
        if line.is_ascii() {
            out.write_all(line)?;
        } else {
            // Writer.write(int) receives Java's signed byte, then keeps its low 16 bits.
            for &b in line {
                let c = char::from_u32((b as i8 as u16) as u32)
                    .expect("sign-extended byte is a scalar");
                out.write_all(c.encode_utf8(&mut [0; 4]).as_bytes())?;
            }
        }
        out.write_all(b"\n")?;
    }
    Ok(())
}
// Picard tests i % width only after writing the first byte. Short records
// may already have filled the Java character and byte buffers. An exception
// leaves both buffers unflushed, even when the sink is a gzip stream.
fn zero_width(
    reference: &mut dyn ruhtsjdk::htsjdk::samtools::reference::ReferenceSequenceFile,
    out: &mut impl Write,
) -> NativeResult<()> {
    let mut chars = String::new();
    let mut units = 0;
    let mut record = Vec::new();
    let mut encoded = std::io::BufWriter::with_capacity(8192, out);
    let result = (|| -> NativeResult<()> {
        while let Some(seq) = reference.nextSequence()? {
            let bases = seq.getBases();
            let fails = bases.len() > 1;
            record.clear();
            write_sequence(
                &mut record,
                seq.getName(),
                &bases[..bases.len().min(1)],
                0,
                false,
            )?;
            if fails {
                record.pop(); // No final newline before the modulus operation.
            }
            let text = std::str::from_utf8(&record)?;
            for (i, c) in text.char_indices() {
                units += c.len_utf16();
                let boundary = units >= IOUtil::STANDARD_BUFFER_SIZE as usize;
                let split = units > IOUtil::STANDARD_BUFFER_SIZE as usize;
                if !split {
                    chars.push(c);
                }
                if boundary && !(fails && i + c.len_utf8() == text.len()) {
                    for ch in chars.chars() {
                        encoded.write_all(ch.encode_utf8(&mut [0; 4]).as_bytes())?;
                    }
                    chars.clear();
                    units -= IOUtil::STANDARD_BUFFER_SIZE as usize;
                    if split {
                        chars.push(c);
                    }
                }
            }
            if fails {
                return Err("/ by zero".into());
            }
        }
        encoded.write_all(chars.as_bytes())?;
        encoded.flush()?;
        Ok(())
    })();
    let _ = encoded.into_parts();
    result
}

#[allow(non_snake_case)]
impl NormalizeFasta {
    pub fn doWork(input: &str, output: &str, truncate: bool, width: i32) -> NativeResult<()> {
        check_files(&[input], Some(output))?;
        let mut reference =
            ReferenceSequenceFileFactory::getReferenceSequenceFileTruncated(input, truncate)?;
        if width == 0 {
            if IOUtil::hasGzipFileExtension(output) {
                // Only complete DEFLATE blocks survive an arithmetic error.
                // Use the same explicit-finish writer as the BFQ stream.
                let mut out = rupicard_zlib::gzip::GzipWriter::new(
                    std::fs::File::create(output)?,
                    IOUtil::getCompressionLevel(),
                )?;
                zero_width(reference.as_mut(), &mut out)?;
                out.finish()?;
                return Ok(());
            }
            let mut out = IOUtil::openFileForWriting(output)?;
            zero_width(reference.as_mut(), &mut out)?;
            out.close()?;
            return Ok(());
        }
        let mut writer = IOUtil::openFileForBufferedWriting(output)?;
        while let Some(seq) = reference.nextSequence()? {
            write_sequence(&mut writer, seq.getName(), seq.getBases(), width, false)?;
        }
        writer.flush()?;
        writer.get_mut().close()?;
        Ok(())
    }
}
impl<T: Transport> Program<T> for NormalizeFasta {
    fn do_work(&mut self, clp: &mut Clp<'_, T>) -> Result<i32, Fault> {
        let (input, output) = paths(clp, CLASS)?;
        let trunc = flag(clp, CLASS, "TRUNCATE_SEQUENCE_NAMES_AT_WHITESPACE")?;
        let width = number(clp, CLASS, "LINE_LENGTH")?.unwrap_or(100);
        Self::doWork(&input, &output, trunc, width)
            .map(|_| 0)
            .map_err(|e| Fault::InvalidInput(e.to_string()))
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn wrap_without_extra_line() {
        let mut buf = Vec::new();
        write_sequence(&mut buf, "x", b"aCtn", -2, false).unwrap();
        assert_eq!(buf, b">x\naC\ntn\n");
    }
    #[test]
    fn distinguish_empty_records() {
        let mut buf = Vec::new();
        write_sequence(&mut buf, "n", b"", 0, false).unwrap();
        write_sequence(&mut buf, "x", b"", 0, true).unwrap();
        assert_eq!(buf, b">n\n>x\n\n");
    }

    #[test]
    fn signed_byte_encoding() {
        let mut buf = Vec::new();
        write_sequence(&mut buf, "é", &[0xe9], 2, false).unwrap();
        assert_eq!(buf, ">é\n\u{ffe9}\n".as_bytes());
    }
    #[test]
    fn zero_width_has_no_header_on_error() {
        let mut buf = Vec::new();
        assert!(write_sequence(&mut buf, "t", b"AC", 0, false).is_err());
        assert!(buf.is_empty());
    }
}
