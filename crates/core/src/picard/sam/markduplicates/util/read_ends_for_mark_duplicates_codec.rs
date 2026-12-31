//! Port of `picard/sam/markduplicates/util/ReadEndsForMarkDuplicatesCodec.java` (owner: T15).

use super::{read_ends::ReadEnds, read_ends_for_mark_duplicates::ReadEndsForMarkDuplicates};
use rupicard_jdk::java::lang::throwable::{JResult, JavaException};
use std::io::{self, Read, Write};

#[derive(Default)]
pub struct ReadEndsForMarkDuplicatesCodec<'a> {
    input: Option<&'a mut dyn Read>,
    output: Option<&'a mut dyn Write>,
    pub(super) force_serialization: bool,
    // Only the internal plain spill stream can combine field operations.
    pub(crate) batch_io: bool,
}

impl Clone for ReadEndsForMarkDuplicatesCodec<'_> {
    fn clone(&self) -> Self {
        Self {
            force_serialization: self.force_serialization,
            ..Self::default()
        }
    }
}

#[allow(non_snake_case)]
impl<'a> ReadEndsForMarkDuplicatesCodec<'a> {
    pub fn setOutputStream(&mut self, output: &'a mut dyn Write) {
        self.output = Some(output);
    }

    pub fn setInputStream(&mut self, input: &'a mut dyn Read) {
        self.input = Some(input);
    }

    pub fn getInputStream(&mut self) -> Option<&mut (dyn Read + 'a)> {
        self.input.as_deref_mut()
    }

    pub fn getOutputStream(&mut self) -> Option<&mut (dyn Write + 'a)> {
        self.output.as_deref_mut()
    }

    pub fn setForceSerialization(&mut self) {
        self.force_serialization = true;
    }

    pub fn unsetForceSerialization(&mut self) {
        self.force_serialization = false;
    }

    pub fn encode(&mut self, read: &ReadEndsForMarkDuplicates) -> JResult<()> {
        let batch = self.batch_io;
        let write_mate = read.orientation > ReadEnds::R || self.force_serialization;
        let out = self.getOutputStream().ok_or_else(|| missing_stream(
            r#"Cannot invoke "java.io.DataOutputStream.writeShort(int)" because "this.out" is null"#,
        ))?;
        // 42 bytes per fragment, plus a 4-byte coordinate and 8-byte mate index.
        let mut row = [0u8; 54];
        let mut used = 0;
        let mut put = |bytes: &[u8]| {
            if !batch {
                return out.write_all(bytes).map_err(io_exception);
            }
            row[used..used + bytes.len()].copy_from_slice(bytes);
            used += bytes.len();
            Ok(())
        };
        put(&read.score.to_be_bytes())?;
        put(&read.library_id.to_be_bytes())?;
        put(&read.orientation.to_be_bytes())?;
        put(&read.read1_reference_index.to_be_bytes())?;
        put(&read.read1_coordinate.to_be_bytes())?;
        put(&read.read1_index_in_file.to_be_bytes())?;
        put(&read.read2_reference_index.to_be_bytes())?;
        if write_mate {
            put(&read.read2_coordinate.to_be_bytes())?;
            put(&read.read2_index_in_file.to_be_bytes())?;
        }
        put(&read.read_group.to_be_bytes())?;
        put(&read.tile.to_be_bytes())?;
        put(&read.x.to_be_bytes())?;
        put(&read.y.to_be_bytes())?;
        put(&read.orientation_for_optical_duplicates.to_be_bytes())?;
        put(&read.duplicate_set_size.to_be_bytes())?;
        if batch {
            out.write_all(&row[..used]).map_err(io_exception)?;
        }
        Ok(())
    }

    pub fn decode(&mut self) -> JResult<Option<ReadEndsForMarkDuplicates>> {
        let batch = self.batch_io;
        let force = self.force_serialization;
        let input = self.getInputStream().ok_or_else(|| {
            missing_stream(
                r#"Cannot invoke "java.io.DataInputStream.readShort()" because "this.in" is null"#,
            )
        })?;
        let Some(first) = read_first(input)? else {
            return Ok(None);
        };
        // Keep read_first separate: only its short read counts as normal EOF.
        // The orientation byte selects the exact remaining record size.
        if batch {
            let mut row = [0u8; 52];
            input.read_exact(&mut row[..3]).map_err(io_exception)?;
            let mate = row[2] as i8 > ReadEnds::R || force;
            let n = if mate { 52 } else { 40 };
            input.read_exact(&mut row[3..n]).map_err(io_exception)?;
            // Keep the private spill buffer concrete. A dyn Read over the
            // in-memory slice dispatches once per primitive in the record.
            return Self::decode_fields(&mut &row[..n], first, force).map(Some);
        }
        Self::decode_fields(input, first, force).map(Some)
    }

    #[inline]
    fn decode_fields<R: Read + ?Sized>(
        input: &mut R,
        first: [u8; 2],
        force: bool,
    ) -> JResult<ReadEndsForMarkDuplicates> {
        #[inline]
        fn next<const N: usize>(input: &mut (impl Read + ?Sized)) -> JResult<[u8; N]> {
            let mut bytes = [0; N];
            input.read_exact(&mut bytes).map_err(io_exception)?;
            Ok(bytes)
        }
        let mut value = ReadEndsForMarkDuplicates {
            score: i16::from_be_bytes(first),
            ..Default::default()
        };
        value.library_id = i16::from_be_bytes(next(input)?);
        value.orientation = i8::from_be_bytes(next(input)?);
        value.read1_reference_index = i32::from_be_bytes(next(input)?);
        value.read1_coordinate = i32::from_be_bytes(next(input)?);
        value.read1_index_in_file = i64::from_be_bytes(next(input)?);
        value.read2_reference_index = i32::from_be_bytes(next(input)?);
        if value.orientation > ReadEnds::R || force {
            value.read2_coordinate = i32::from_be_bytes(next(input)?);
            value.read2_index_in_file = i64::from_be_bytes(next(input)?);
        }
        value.read_group = i16::from_be_bytes(next(input)?);
        value.tile = i16::from_be_bytes(next(input)?);
        value.x = i32::from_be_bytes(next(input)?);
        value.y = i32::from_be_bytes(next(input)?);
        value.orientation_for_optical_duplicates = i8::from_be_bytes(next(input)?);
        value.duplicate_set_size = i32::from_be_bytes(next(input)?);
        Ok(value)
    }
}

pub(super) fn missing_stream(message: &'static str) -> JavaException {
    JavaException {
        class: "java.lang.NullPointerException",
        message: Some(message.into()),
    }
}

// All three Java codecs report a writing error even when decode fails.
pub(super) fn io_exception(_: io::Error) -> JavaException {
    JavaException {
        class: "picard.PicardException",
        message: Some("Exception writing ReadEnds to file.".into()),
    }
}

fn read<const N: usize>(input: &mut dyn Read) -> io::Result<[u8; N]> {
    let mut buf = [0; N];
    input.read_exact(&mut buf)?;
    Ok(buf)
}

// Only EOF while reading the first primitive is a normal end of input.
// This includes a final record containing just part of that primitive.
pub(super) fn read_first<const N: usize>(input: &mut dyn Read) -> JResult<Option<[u8; N]>> {
    match read(input) {
        Ok(bytes) => Ok(Some(bytes)),
        Err(e) if e.kind() == io::ErrorKind::UnexpectedEof => Ok(None),
        Err(e) => Err(io_exception(e)),
    }
}

pub(super) fn field<const N: usize>(input: &mut dyn Read) -> JResult<[u8; N]> {
    read(input).map_err(io_exception)
}

pub(super) fn write_ints(out: &mut dyn Write, values: [i32; 3]) -> io::Result<()> {
    for value in values {
        out.write_all(&value.to_be_bytes())?;
    }
    Ok(())
}
