//! Port of `picard/sam/markduplicates/util/ReadEndsForMarkDuplicatesCodec.java` (owner: T15).

// Private temporary data. RuHTSJDK owns the sorted runs and merges
// equal keys in creation order. Use one fixed layout for both collections
// and for mates waiting on a different reference.
use super::read_ends_for_mark_duplicates::End;
use ruhtsjdk::htsjdk::samtools::{PairInfoCodec, util::SortingCollectionCodec};
use std::io::{self, Read, Write};

#[derive(Clone, Copy)]
pub(crate) struct Codec;

fn read<const N: usize>(input: &mut dyn Read) -> io::Result<[u8; N]> {
    let mut buf = [0; N];
    input.read_exact(&mut buf)?;
    Ok(buf)
}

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
        for n in [m.index, m.representative, m.size] {
            out.write_all(&n.to_be_bytes())?;
        }
        Ok(())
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
