//! Port of picard/reference/NormalizeFasta.java.
use crate::helpers::{exceptions, lifecycle::log};
use crate::picard::cmdline::command_line_program::{NativeResult, check_files};
use ruhtsjdk::htsjdk::samtools::reference::ReferenceSequenceFileFactory;
use ruhtsjdk::htsjdk::samtools::{
    Defaults,
    util::{IOUtil, IOUtilOutput},
};
use std::error::Error;
use std::io::{self, BufWriter, Write};

#[derive(Default)]
pub struct NormalizeFasta;

/// The output of both commands. Picard closes its writer only after the last successful read, so a
/// failure leaves a part of the text: whole blocks of UTF-16 units, less the bytes that the encoder
/// still holds. Its buffer of 8192 bytes is written when the next character does not fit.
pub(super) enum FastaWriter {
    Plain(PlainText),
    Gzip(BufWriter<IOUtilOutput>),
}

pub(super) struct PlainText {
    output: IOUtilOutput,
    /// What the encoder holds, then the encoded text of the current block.
    text: Vec<u8>,
    /// Bytes that the encoder holds.
    held: usize,
    /// UTF-16 units of the block, up to `counted` in `text`.
    units: usize,
    counted: usize,
}

impl PlainText {
    const BLOCK: usize = Defaults::NON_ZERO_BUFFER_SIZE as usize;
    const HELD: usize = 8192;

    /// Units that the block still takes, if each byte that is not counted is one.
    fn room(&self) -> usize {
        Self::BLOCK - self.units - (self.text.len() - self.counted)
    }

    fn count(&mut self) {
        self.units += count_units(&self.text[self.counted..]);
        self.counted = self.text.len();
    }

    // Equivalence: EQP-FASTA-OUTPUT
    fn encode_block(&mut self) -> io::Result<()> {
        let (held, block) = self.text.split_at(self.held);
        if self.units == block.len() && held.is_ascii() {
            // As below, for one byte per character: all full buffers but the last one leave.
            let kept = (self.text.len() - 1) % Self::HELD + 1;
            let sent = self.text.len() - kept;
            self.output.write_all(&self.text[..sent])?;
            self.text.copy_within(sent.., 0);
            self.text.truncate(kept);
        } else {
            let mut kept = held.to_vec();
            for character in block.chunk_by(|_, next| next & 0xc0 == 0x80) {
                if kept.len() + character.len() > Self::HELD {
                    self.output.write_all(&kept)?;
                    kept.clear();
                }
                kept.extend_from_slice(character);
            }
            self.text.clear();
            self.text.extend_from_slice(&kept);
        }
        self.held = self.text.len();
        self.units = 0;
        self.counted = self.held;
        Ok(())
    }
}

/// UTF-16 units of UTF-8 text. Characters outside the basic plane have four bytes and two units.
fn count_units(text: &[u8]) -> usize {
    if text.is_ascii() {
        return text.len();
    }
    let units = |&byte: &u8| usize::from(byte & 0xc0 != 0x80) + usize::from(byte >= 0xf0);
    text.iter().map(units).sum()
}

impl FastaWriter {
    pub(super) fn open(path: &str) -> NativeResult<Self> {
        if IOUtil::hasGzipFileExtension(path) {
            return Ok(Self::Gzip(IOUtil::openFileForBulkWriting(path)?));
        }
        Ok(Self::Plain(PlainText {
            output: IOUtil::openFileForWriting(path)?,
            text: Vec::with_capacity(PlainText::BLOCK + PlainText::HELD),
            held: 0,
            units: 0,
            counted: 0,
        }))
    }

    /// Failed writes of the sequences, before the output is closed.
    pub(super) fn check(&self) -> io::Result<()> {
        match self {
            Self::Plain(_) => Ok(()),
            Self::Gzip(writer) => writer.get_ref().check(),
        }
    }

    pub(super) fn finish(mut self) -> io::Result<()> {
        self.flush()?;
        match &mut self {
            Self::Plain(text) => text.output.close(),
            Self::Gzip(writer) => writer.get_mut().close(),
        }
    }
}

impl Write for FastaWriter {
    // Equivalence: EQP-FASTA-OUTPUT
    /// Takes whole characters only. The commands never pass a part of one.
    fn write(&mut self, bytes: &[u8]) -> io::Result<usize> {
        let text = match self {
            Self::Gzip(writer) => return writer.write(bytes),
            Self::Plain(text) => text,
        };
        if bytes.len() < text.room() {
            // Too short to fill the block, whatever it is.
            text.text.extend_from_slice(bytes);
            return Ok(bytes.len());
        }
        text.count();
        let room = text.room();
        let mut taken = bytes.len().min(room);
        if !bytes.is_ascii() {
            let mut units = 0;
            taken = 0;
            for character in bytes.chunk_by(|_, next| next & 0xc0 == 0x80) {
                if units >= room {
                    break;
                }
                taken += character.len();
                units += count_units(character);
            }
            if units > room {
                // The border divides a pair of units. The encoder waits for the second one, so the
                // character goes out with the next block, which already has that unit.
                text.text.extend_from_slice(&bytes[..taken - 4]);
                text.count();
                text.encode_block()?;
                text.text.extend_from_slice(&bytes[taken - 4..taken]);
                (text.units, text.counted) = (1, text.text.len());
                return Ok(taken);
            }
        }
        text.text.extend_from_slice(&bytes[..taken]);
        text.count();
        if text.units == PlainText::BLOCK {
            text.encode_block()?;
        }
        Ok(taken)
    }

    fn flush(&mut self) -> io::Result<()> {
        match self {
            Self::Gzip(writer) => writer.flush(),
            Self::Plain(text) => {
                text.output.write_all(&text.text)?;
                text.text.clear();
                (text.held, text.units, text.counted) = (0, 0, 0);
                text.output.flush()
            }
        }
    }
}

impl Drop for FastaWriter {
    fn drop(&mut self) {
        if let Self::Gzip(writer) = self {
            // Discard pending output on error. On success finish has closed it.
            writer.get_mut().abort();
        }
    }
}

/// `catch (IOException ioe)` around the lines of a sequence.
pub(super) fn write_failure(output: &str, error: Box<dyn Error>) -> Box<dyn Error> {
    if !exceptions::is_instance(&*error, "java.io.IOException") {
        return error;
    }
    let path = IOUtil::absolutePath(output).unwrap_or_else(|_| output.into());
    let message = format!("Error writing to file {}", path.display());
    exceptions::caused(exceptions::picard_error(message), error).into()
}

pub(super) fn write_sequence(
    out: &mut impl Write,
    name: &str,
    bases: &[u8],
    width: i32,
    empty_line: bool,
) -> NativeResult<()> {
    writeln!(out, ">{name}")?;
    if bases.is_empty() {
        if empty_line {
            writeln!(out)?;
        } else {
            log("NormalizeFasta").warnLazy(|| format!("Sequence {name} contains 0 bases."));
        }
    }
    let ascii = bases.is_ascii();
    for line in bases.chunks((width.unsigned_abs() as usize).max(1)) {
        if ascii || line.is_ascii() {
            out.write_all(line)?;
        } else {
            // Writer.write(int) receives Java's signed byte, then keeps its low 16 bits.
            for &b in line {
                let c = char::from_u32((b as i8 as u16) as u32)
                    .expect("sign-extended byte is a scalar");
                out.write_all(c.encode_utf8(&mut [0; 4]).as_bytes())?;
            }
        }
        if width == 0 && bases.len() > 1 {
            // The second base needs the remainder of its index by LINE_LENGTH.
            return Err(exceptions::error("java.lang.ArithmeticException", "/ by zero").into());
        }
        out.write_all(b"\n")?;
    }
    Ok(())
}
#[allow(non_snake_case)]
impl NormalizeFasta {
    pub fn doWork(input: &str, output: &str, truncate: bool, width: i32) -> NativeResult<()> {
        check_files(&[input], Some(output))?;
        let mut reference =
            ReferenceSequenceFileFactory::getReferenceSequenceFileTruncated(input, truncate)?;
        let mut writer = FastaWriter::open(output)?;
        while let Some(seq) = reference.nextSequence()? {
            write_sequence(&mut writer, seq.getName(), seq.getBases(), width, false)
                .map_err(|e| write_failure(output, e))?;
        }
        writer
            .check()
            .map_err(|e| write_failure(output, e.into()))?;
        writer
            .finish()
            .map_err(|e| exceptions::runtime_io(e).into())
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    use crate::helpers::uncaught::describe;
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
    fn zero_width_fails_at_the_second_base() {
        let mut buf = Vec::new();
        write_sequence(&mut buf, "t", b"A", 0, false).unwrap();
        let error = write_sequence(&mut buf, "u", b"CG", 0, false).unwrap_err();
        assert_eq!(
            describe(&*error),
            "java.lang.ArithmeticException: / by zero"
        );
        // The line of the first base is not complete.
        assert_eq!(buf, b">t\nA\n>u\nC");
    }

    #[test]
    #[cfg(target_os = "linux")]
    fn a_failed_write_names_the_file() {
        let input = std::env::temp_dir().join(format!("full-{}.fasta", std::process::id()));
        let full = "java.io.IOException: No space left on device";
        let written =
            format!("picard.PicardException: Error writing to file /dev/full\nCaused by: {full}");
        let closed = format!("htsjdk.samtools.util.RuntimeIOException: {full}\nCaused by: {full}");
        // The text of the short sequence waits for the end, that of the long one does not.
        for (length, expected) in [(100, closed), (200_000, written)] {
            std::fs::write(&input, format!(">x\n{}\n", "A".repeat(length))).unwrap();
            let input = input.to_str().unwrap();
            let error = NormalizeFasta::doWork(input, "/dev/full", false, 60).unwrap_err();
            assert_eq!(describe(&*error), expected);
        }
        std::fs::remove_file(&input).unwrap();
    }

    /// SplitMix64
    struct Random(u64);
    impl Random {
        fn below(&mut self, n: usize) -> usize {
            self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
            let mut z = self.0;
            z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
            z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
            ((z ^ (z >> 31)) % n as u64) as usize
        }
    }

    /// FNV-1a
    fn hash(start: u64, bytes: &[u8]) -> u64 {
        let step = |hash: u64, &b: &u8| (hash ^ u64::from(b)).wrapping_mul(0x0100_0000_01b3);
        bytes.iter().fold(start, step)
    }

    #[test]
    fn a_failure_leaves_the_part_that_java_leaves() {
        const START: u64 = 0xcbf2_9ce4_8422_2325;
        const BLOCK: usize = 131_072;
        let path = std::env::temp_dir().join(format!("left-{}.fasta", std::process::id()));
        let names = [
            &['x'][..],
            &['x'],
            &['x', '\u{e9}', '\u{20ac}'],
            &['\u{20ac}'],
            &['\u{1f600}', '\u{1f600}', 'x'],
            // Only the end of the first block divides a character with two UTF-16 units.
            &['x'],
        ];
        let mut divided = 0;
        for (case, recorded) in RECORDED.into_iter().enumerate() {
            let mut random = Random(case as u64);
            let kind = case % names.len();
            let mut writer = FastaWriter::open(path.to_str().unwrap()).unwrap();
            let (mut text, mut sizes, mut units) = (Vec::new(), START, 0);
            let width = [60, 7, 70_000][random.below(3)];
            let often = kind >= 4;
            let width = if often { 70_000 } else { width };
            while units < 300_000 {
                let n = 1 + random.below(20);
                let mut name: String = (0..n)
                    .map(|_| names[kind][random.below(names[kind].len())])
                    .collect();
                if kind == 5 && units % BLOCK == BLOCK - 2 {
                    name.replace_range(..1, "\u{1f600}");
                }
                let mut end = units + 1;
                for character in name.chars() {
                    end += character.len_utf16();
                    divided += usize::from(character.len_utf16() == 2 && end % BLOCK == 1);
                }
                // Often the text ends next to the end of a block.
                let n = name.encode_utf16().count();
                let left = (BLOCK - units % BLOCK) as i64 - n as i64 - 3;
                let length = if (random.below(3) == 0 || often) && left > 2 && left < 20_000 {
                    let back = match (kind, units / BLOCK) {
                        (5, 0) => 2,
                        // A block may not end one unit too late or too early.
                        (5, _) => case / 6 % 2,
                        _ => random.below(4),
                    };
                    left as usize - back
                } else {
                    random.below(12_000)
                };
                let high = kind == 2 || kind == 1 && random.below(8) == 0;
                let bases: Vec<_> = (0..length)
                    .map(|i| match high && random.below(4) == 0 {
                        true => 0x80 + random.below(128) as u8,
                        false => b"ACGT"[i % 4],
                    })
                    .collect();
                write_sequence(&mut writer, &name, &bases, width, false).unwrap();
                write_sequence(&mut text, &name, &bases, width, false).unwrap();
                units += n + 2 + length + length.div_ceil(width as usize);
                // If the next sequence cannot be read, this is what stays.
                let size = path.metadata().unwrap().len();
                sizes = hash(sizes, &size.to_le_bytes());
            }
            let left = std::fs::read(&path).unwrap();
            assert!(
                left.len() < text.len() && text.starts_with(&left),
                "case {case}"
            );
            writer.finish().unwrap();
            assert!(std::fs::read(&path).unwrap() == text, "case {case}");
            assert_eq!([sizes, hash(START, &text)], recorded, "case {case}");
        }
        std::fs::remove_file(path).unwrap();
        assert!(divided >= 2);
    }

    /// The sizes of the file after each sequence, and the whole text, of a program in Java that
    /// writes the same sequences as `NormalizeFasta` of Picard 3.5.0 does (JDK 17)
    const RECORDED: [[u64; 2]; 12] = [
        [0x4996_32eb_5bc4_5c57, 0x4591_65eb_723e_1223],
        [0xf16e_0a51_11a4_89e1, 0xd563_8e49_7bc4_7b23],
        [0x3be1_f651_5408_13fd, 0xa96f_743c_d03f_c6c4],
        [0xc000_ae8a_476c_8d33, 0xe240_59f2_dfe6_02dd],
        [0xdfd7_74a8_e61d_2085, 0x3bd1_be6f_b7ed_d55b],
        [0x4b02_e1be_e0d5_bc60, 0x8507_a322_0f8a_4b57],
        [0x5d45_0f11_596a_991e, 0x08bf_766e_7dbf_4729],
        [0xfa3d_d125_ed4b_c17d, 0xdaca_31eb_fa7d_d5c7],
        [0xb7a5_69e7_7330_a6e1, 0xc48a_0e6a_3ac8_cf47],
        [0x562e_6083_a233_60f7, 0xa4f5_be0a_1d93_b55c],
        [0x669a_2685_cdda_de06, 0xe22e_4548_3c50_a554],
        [0x42b5_1ebe_4ed1_f4e9, 0xe0e2_bcb6_96e0_0dc9],
    ];
}
