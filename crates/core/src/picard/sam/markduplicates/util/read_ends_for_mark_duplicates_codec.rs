//! Port of `picard/sam/markduplicates/util/ReadEndsForMarkDuplicatesCodec.java` (owner: T15).

use super::{read_ends::ReadEnds, read_ends_for_mark_duplicates::ReadEndsForMarkDuplicates};
use crate::helpers::exceptions::{Outcome, caused, null, picard_error, without_message};
use rupicard_jdk::java::lang::throwable::{JavaException, ThrowableRef};
use std::io::{self, Read, Write};

#[derive(Default)]
pub struct ReadEndsForMarkDuplicatesCodec<'a> {
    input: Option<&'a mut dyn Read>,
    output: Option<&'a mut dyn Write>,
    pub(super) force_serialization: bool,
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

    pub fn encode(&mut self, read: &ReadEndsForMarkDuplicates) -> Outcome<()> {
        let write_mate = read.orientation > ReadEnds::R || self.force_serialization;
        let out = self.getOutputStream().ok_or_else(|| null(
            r#"Cannot invoke "java.io.DataOutputStream.writeShort(int)" because "this.out" is null"#,
        ))?;
        // The fields in Java's order, but passed on in one write.
        let mut entry = [0; Self::LONGEST];
        let mut length = 0;
        let mut put = |bytes: &[u8]| {
            entry[length..length + bytes.len()].copy_from_slice(bytes);
            length += bytes.len();
        };
        put(&read.score.to_be_bytes());
        put(&read.library_id.to_be_bytes());
        put(&read.orientation.to_be_bytes());
        put(&read.read1_reference_index.to_be_bytes());
        put(&read.read1_coordinate.to_be_bytes());
        put(&read.read1_index_in_file.to_be_bytes());
        put(&read.read2_reference_index.to_be_bytes());
        if write_mate {
            put(&read.read2_coordinate.to_be_bytes());
            put(&read.read2_index_in_file.to_be_bytes());
        }
        put(&read.read_group.to_be_bytes());
        put(&read.tile.to_be_bytes());
        put(&read.x.to_be_bytes());
        put(&read.y.to_be_bytes());
        put(&read.orientation_for_optical_duplicates.to_be_bytes());
        put(&read.duplicate_set_size.to_be_bytes());
        out.write_all(&entry[..length]).map_err(io_exception)
    }

    const LONGEST: usize = 54;

    pub fn decode(&mut self) -> Outcome<Option<ReadEndsForMarkDuplicates>> {
        let force = self.force_serialization;
        let input = self.getInputStream().ok_or_else(|| {
            null(r#"Cannot invoke "java.io.DataInputStream.readShort()" because "this.in" is null"#)
        })?;
        let Some(first) = read_first(input)? else {
            return Ok(None);
        };
        let mut value = ReadEndsForMarkDuplicates {
            score: i16::from_be_bytes(first),
            ..Default::default()
        };
        // Up to read2_reference_index, then the rest. The orientation says
        // whether that includes read 2.
        let start: [u8; 23] = field(input)?;
        let mut start = Fields(&start);
        value.library_id = i16::from_be_bytes(start.take());
        value.orientation = i8::from_be_bytes(start.take());
        value.read1_reference_index = i32::from_be_bytes(start.take());
        value.read1_coordinate = i32::from_be_bytes(start.take());
        value.read1_index_in_file = i64::from_be_bytes(start.take());
        value.read2_reference_index = i32::from_be_bytes(start.take());
        if value.orientation > ReadEnds::R || force {
            let mate: [u8; 12] = field(input)?;
            let mut mate = Fields(&mate);
            value.read2_coordinate = i32::from_be_bytes(mate.take());
            value.read2_index_in_file = i64::from_be_bytes(mate.take());
        }
        let end: [u8; 17] = field(input)?;
        let mut end = Fields(&end);
        value.read_group = i16::from_be_bytes(end.take());
        value.tile = i16::from_be_bytes(end.take());
        value.x = i32::from_be_bytes(end.take());
        value.y = i32::from_be_bytes(end.take());
        value.orientation_for_optical_duplicates = i8::from_be_bytes(end.take());
        value.duplicate_set_size = i32::from_be_bytes(end.take());
        Ok(Some(value))
    }
}

/// The unread part of a block of fields.
struct Fields<'a>(&'a [u8]);
impl Fields<'_> {
    fn take<const N: usize>(&mut self) -> [u8; N] {
        let (field, rest) = self.0.split_first_chunk().expect("complete block");
        self.0 = rest;
        *field
    }
}

// All three Java codecs report a writing error even when decode fails.
pub(super) fn io_exception(cause: io::Error) -> ThrowableRef {
    caused_by_stream(picard_error("Exception writing ReadEnds to file."), cause)
}
/// An exception caused by a `DataInputStream` or a `DataOutputStream`.
pub(super) fn caused_by_stream(exception: JavaException, cause: io::Error) -> ThrowableRef {
    match cause.kind() {
        // `DataInputStream` gives no message.
        io::ErrorKind::UnexpectedEof => caused(exception, without_message("java.io.EOFException")),
        _ => caused(exception, cause),
    }
}

fn read<const N: usize>(input: &mut dyn Read) -> io::Result<[u8; N]> {
    let mut buf = [0; N];
    input.read_exact(&mut buf)?;
    Ok(buf)
}

// Only EOF while reading the first primitive is a normal end of input.
// This includes a final record containing just part of that primitive.
pub(super) fn read_first<const N: usize>(input: &mut dyn Read) -> Outcome<Option<[u8; N]>> {
    match read(input) {
        Ok(bytes) => Ok(Some(bytes)),
        Err(e) if e.kind() == io::ErrorKind::UnexpectedEof => Ok(None),
        Err(e) => Err(io_exception(e)),
    }
}

pub(super) fn field<const N: usize>(input: &mut dyn Read) -> Outcome<[u8; N]> {
    read(input).map_err(io_exception)
}

pub(super) fn write_ints(out: &mut dyn Write, values: [i32; 3]) -> io::Result<()> {
    for value in values {
        out.write_all(&value.to_be_bytes())?;
    }
    Ok(())
}
