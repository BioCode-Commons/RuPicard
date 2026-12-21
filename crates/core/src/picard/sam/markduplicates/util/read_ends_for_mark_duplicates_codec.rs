//! Port of `picard/sam/markduplicates/util/ReadEndsForMarkDuplicatesCodec.java` (owner: T15).

use super::{read_ends::ReadEnds, read_ends_for_mark_duplicates::ReadEndsForMarkDuplicates};
use rupicard_jdk::java::lang::throwable::{JResult, JavaException};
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

    pub fn encode(&mut self, read: &ReadEndsForMarkDuplicates) -> JResult<()> {
        let write_mate = read.orientation > ReadEnds::R || self.force_serialization;
        let out = self.getOutputStream().ok_or_else(|| missing_stream(
            r#"Cannot invoke "java.io.DataOutputStream.writeShort(int)" because "this.out" is null"#,
        ))?;
        let mut put = |bytes: &[u8]| out.write_all(bytes).map_err(io_exception);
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
        put(&read.duplicate_set_size.to_be_bytes())
    }

    pub fn decode(&mut self) -> JResult<Option<ReadEndsForMarkDuplicates>> {
        let force = self.force_serialization;
        let input = self.getInputStream().ok_or_else(|| {
            missing_stream(
                r#"Cannot invoke "java.io.DataInputStream.readShort()" because "this.in" is null"#,
            )
        })?;
        let Some(first) = read_first(input)? else {
            return Ok(None);
        };
        let mut value = ReadEndsForMarkDuplicates {
            score: i16::from_be_bytes(first),
            ..Default::default()
        };
        value.library_id = i16::from_be_bytes(field(input)?);
        value.orientation = i8::from_be_bytes(field(input)?);
        value.read1_reference_index = i32::from_be_bytes(field(input)?);
        value.read1_coordinate = i32::from_be_bytes(field(input)?);
        value.read1_index_in_file = i64::from_be_bytes(field(input)?);
        value.read2_reference_index = i32::from_be_bytes(field(input)?);
        if value.orientation > ReadEnds::R || force {
            value.read2_coordinate = i32::from_be_bytes(field(input)?);
            value.read2_index_in_file = i64::from_be_bytes(field(input)?);
        }
        value.read_group = i16::from_be_bytes(field(input)?);
        value.tile = i16::from_be_bytes(field(input)?);
        value.x = i32::from_be_bytes(field(input)?);
        value.y = i32::from_be_bytes(field(input)?);
        value.orientation_for_optical_duplicates = i8::from_be_bytes(field(input)?);
        value.duplicate_set_size = i32::from_be_bytes(field(input)?);
        Ok(Some(value))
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

// Private temporary data. RuHTSJDK owns the sorted runs and merges
// equal keys in creation order. Use one fixed layout for both collections
// and for mates waiting on a different reference.
use super::read_ends_for_mark_duplicates::End;
use ruhtsjdk::htsjdk::samtools::{PairInfoCodec, util::SortingCollectionCodec};

#[derive(Clone, Copy)]
pub(crate) struct Codec;

fn boundary(input: &mut dyn Read) -> io::Result<Option<u8>> {
    let mut byte = [0];
    Ok((input.read(&mut byte)? != 0).then_some(byte[0]))
}

impl SortingCollectionCodec<End> for Codec {
    fn encode(&mut self, e: &End, out: &mut dyn Write) -> io::Result<()> {
        out.write_all(&[e.orientation, e.optical_orientation])?;
        for n in [e.library, e.tile, e.rg, e.score] {
            out.write_all(&n.to_be_bytes())?;
        }
        for n in [e.first.0, e.first.1, e.second.0, e.second.1, e.x, e.y]
            .into_iter()
            .chain(e.barcode)
        {
            out.write_all(&n.to_be_bytes())?;
        }
        out.write_all(&e.index.to_be_bytes())?;
        out.write_all(&e.mate_index.to_be_bytes())
    }

    fn decode(&mut self, input: &mut dyn Read) -> io::Result<Option<End>> {
        let Some(orientation) = boundary(input)? else {
            return Ok(None);
        };
        let optical_orientation = read::<1>(input)?[0];
        let mut short = || read(input).map(i16::from_be_bytes);
        let (library, tile, rg, score) = (short()?, short()?, short()?, short()?);
        let mut int = || read(input).map(i32::from_be_bytes);
        Ok(Some(End {
            orientation,
            optical_orientation,
            library,
            tile,
            rg,
            score,
            first: (int()?, int()?),
            second: (int()?, int()?),
            x: int()?,
            y: int()?,
            barcode: [int()?, int()?, int()?],
            index: i64::from_be_bytes(read(input)?),
            mate_index: i64::from_be_bytes(read(input)?),
        }))
    }
}

impl PairInfoCodec<String, End> for Codec {
    fn encode(&mut self, out: &mut dyn Write, key: &String, value: &End) -> io::Result<()> {
        out.write_all(&(key.len() as u32).to_be_bytes())?;
        out.write_all(key.as_bytes())?;
        SortingCollectionCodec::encode(self, value, out)
    }
    fn decode(&mut self, input: &mut dyn Read) -> io::Result<(String, End)> {
        let mut bytes = vec![0; u32::from_be_bytes(read(input)?) as usize];
        input.read_exact(&mut bytes)?;
        let key = String::from_utf8(bytes).map_err(io::Error::other)?;
        let value =
            SortingCollectionCodec::decode(self, input)?.ok_or(io::ErrorKind::UnexpectedEof)?;
        Ok((key, value))
    }
}

#[derive(Clone, Copy)]
pub(crate) struct Member {
    pub index: i32,
    pub representative: i32,
    pub size: i32,
}

#[derive(Clone, Copy)]
pub(crate) struct MemberCodec;

impl SortingCollectionCodec<Member> for MemberCodec {
    fn encode(&mut self, m: &Member, out: &mut dyn Write) -> io::Result<()> {
        write_ints(out, [m.index, m.representative, m.size])
    }
    fn decode(&mut self, input: &mut dyn Read) -> io::Result<Option<Member>> {
        let Some(first) = boundary(input)? else {
            return Ok(None);
        };
        let [b, c, d] = read(input)?;
        Ok(Some(Member {
            index: i32::from_be_bytes([first, b, c, d]),
            representative: i32::from_be_bytes(read(input)?),
            size: i32::from_be_bytes(read(input)?),
        }))
    }
}
