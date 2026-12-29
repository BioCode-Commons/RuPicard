//! Port of `picard/sam/markduplicates/util/DiskBasedReadEndsForMarkDuplicatesMap.java` (owner: T15).

use super::{
    read_ends_for_mark_duplicates::ReadEndsForMarkDuplicates,
    read_ends_for_mark_duplicates_codec::{
        ReadEndsForMarkDuplicatesCodec as PlainCodec, caused_by_stream,
    },
    read_ends_for_mark_duplicates_map::ReadEndsForMarkDuplicatesMap,
    read_ends_for_mark_duplicates_with_barcodes::ReadEndsForMarkDuplicatesWithBarcodes,
    read_ends_for_mark_duplicates_with_barcodes_codec::ReadEndsForMarkDuplicatesWithBarcodesCodec as BarcodeCodec,
};
use crate::helpers::exceptions::{Outcome, null, picard_error};
use ruhtsjdk::htsjdk::samtools::{CoordinateSortedPairInfoMap, PairInfoCodec, PairInfoMapError};
use rupicard_jdk::java::lang::throwable::{JavaException, ThrowableRef};
use std::io::{self, Read, Write};

/// A resident record keeps its runtime type. The configured codec determines
/// which fields survive a trip to disk.
#[derive(Clone, Debug)]
pub enum Record {
    Plain(ReadEndsForMarkDuplicates),
    Barcoded(ReadEndsForMarkDuplicatesWithBarcodes),
}

pub struct DiskBasedReadEndsForMarkDuplicatesMap {
    pair_info_map: CoordinateSortedPairInfoMap<String, Option<Record>, SpillCodec>,
    initialized: bool,
}

impl DiskBasedReadEndsForMarkDuplicatesMap {
    pub fn new<'a>(max_open_files: i32, codec: impl Into<EndCodec<'a>>) -> Outcome<Self> {
        let settings = match codec.into() {
            EndCodec::Plain(c) => SpillCodec {
                barcoded: false,
                force: c.force_serialization,
            },
            EndCodec::Barcoded(c) => SpillCodec {
                barcoded: true,
                force: c.force_serialization,
            },
        };
        let pair_info_map =
            CoordinateSortedPairInfoMap::new(max_open_files, settings).map_err(map_error)?;
        Ok(Self {
            pair_info_map,
            initialized: false,
        })
    }
}

impl DiskBasedReadEndsForMarkDuplicatesMap {
    // CoordinateSortedPairInfoMap::remove needs &K, here &String. Reuse
    // the existing key instead of allocating another one on every lookup.
    pub(crate) fn remove_prepared(
        &mut self,
        mate_sequence_index: i32,
        key: &String,
    ) -> Outcome<Option<Record>> {
        // Java compares the initial sentinel before allocating its resident map.
        // After the first load, -2 behaves like an ordinary sequence index.
        if !self.initialized && mate_sequence_index == -2 {
            return Err(null(
                r#"Cannot invoke "java.util.Map.remove(Object)" because "this.mapInRam" is null"#,
            )
            .into());
        }
        self.initialized = true;
        let result = self.pair_info_map.remove(mate_sequence_index, key);
        if let Err(error) = &result
            && no_stream(error)
        {
            // With a zero-slot cache there can be no successful disk entries.
            // The failed spill left the active map intact. Its first key is
            // validated by writeUTF before Java attempts the null-stream write.
            let mut entries = self.pair_info_map.iterator().map_err(map_error)?;
            let (first, _) = entries.nextEntry().map_err(map_error)?;
            write_utf(&mut io::sink(), &first).map_err(spilling_error)?;
        }
        result.map(Option::flatten).map_err(map_error)
    }
}

#[allow(non_snake_case)]
impl ReadEndsForMarkDuplicatesMap<Record> for DiskBasedReadEndsForMarkDuplicatesMap {
    fn remove(&mut self, mate_sequence_index: i32, key: &str) -> Outcome<Option<Record>> {
        self.remove_prepared(mate_sequence_index, &key.to_owned())
    }

    fn put(&mut self, mate_sequence_index: i32, key: String, read_ends: Record) -> Outcome<()> {
        if !self.initialized && mate_sequence_index == -2 {
            return Err(null(
                r#"Cannot invoke "java.util.Map.containsKey(Object)" because "this.mapInRam" is null"#,
            )
            .into());
        }
        // Modified UTF-8 uses at most twice as many bytes as UTF-8.
        // Only report a length error after the map actually tries to spill.
        let too_long =
            key.len() > usize::from(u16::MAX) / 2 && write_utf(&mut io::sink(), &key).is_err();
        let result = self
            .pair_info_map
            .put(mate_sequence_index, key, Some(read_ends));
        if too_long && result.as_ref().is_err_and(no_stream) {
            return Err(spilling_error(io::ErrorKind::InvalidInput.into()));
        }
        result.map_err(map_error)
    }

    fn size(&self) -> i32 {
        self.pair_info_map.size()
    }

    fn sizeInRam(&self) -> i32 {
        self.pair_info_map.sizeInRam()
    }
}

fn no_stream(error: &PairInfoMapError) -> bool {
    matches!(error, PairInfoMapError::IllegalState(s) if s == "No open file available for pair information")
}

fn map_error(error: PairInfoMapError) -> ThrowableRef {
    if let PairInfoMapError::Io(e) = &error
        && let Some(cause) = e.get_ref().and_then(|e| e.downcast_ref::<ThrowableRef>())
    {
        return cause.clone();
    }
    // Java constructs a DataOutputStream around the null stream returned
    // by the zero-capacity cache, and fails on the first writeUTF.
    if no_stream(&error) {
        return null(
            r#"Cannot invoke "java.io.OutputStream.write(byte[], int, int)" because "this.out" is null"#,
        )
        .into();
    }
    JavaException {
        class: error.className(),
        message: error.getMessage().map(Into::into),
    }
    .into()
}

pub enum EndCodec<'a> {
    Plain(PlainCodec<'a>),
    Barcoded(BarcodeCodec<'a>),
}

impl<'a> From<PlainCodec<'a>> for EndCodec<'a> {
    fn from(value: PlainCodec<'a>) -> Self {
        Self::Plain(value)
    }
}

impl<'a> From<BarcodeCodec<'a>> for EndCodec<'a> {
    fn from(value: BarcodeCodec<'a>) -> Self {
        Self::Barcoded(value)
    }
}

pub struct Codec<'a> {
    ends: EndCodec<'a>,
}

fn loading_error(cause: io::Error) -> ThrowableRef {
    let exception = picard_error("Error loading ReadEndsForMarkDuplicatesMap from disk");
    caused_by_stream(exception, cause)
}

fn spilling_error(cause: io::Error) -> ThrowableRef {
    let exception = picard_error("Error spilling ReadEndsForMarkDuplicatesMap to disk.");
    caused_by_stream(exception, cause)
}

#[allow(non_snake_case)]
impl<'a> Codec<'a> {
    pub fn new(codec: impl Into<EndCodec<'a>>) -> Self {
        Self { ends: codec.into() }
    }

    fn base(&mut self) -> &mut PlainCodec<'a> {
        match &mut self.ends {
            EndCodec::Plain(c) => c,
            EndCodec::Barcoded(c) => c,
        }
    }

    pub fn setInputStream(&mut self, input: &'a mut dyn Read) {
        self.base().setInputStream(input);
    }

    pub fn setOutputStream(&mut self, output: &'a mut dyn Write) {
        self.base().setOutputStream(output);
    }

    fn input(&mut self) -> Outcome<&mut (dyn Read + 'a)> {
        let stream = self.base().getInputStream();
        stream.ok_or_else(|| null(
            r#"Cannot invoke "java.io.DataInputStream.readUTF()" because the return value of "picard.sam.markduplicates.util.ReadEndsForMarkDuplicatesCodec.getInputStream()" is null"#,
        ).into())
    }

    fn output(&mut self) -> Outcome<&mut (dyn Write + 'a)> {
        let stream = self.base().getOutputStream();
        stream.ok_or_else(|| null(
            r#"Cannot invoke "java.io.DataOutputStream.writeUTF(String)" because the return value of "picard.sam.markduplicates.util.ReadEndsForMarkDuplicatesCodec.getOutputStream()" is null"#,
        ).into())
    }

    pub fn decode(&mut self) -> Outcome<(String, Option<Record>)> {
        let key = read_utf(self.input()?).map_err(loading_error)?;
        Ok((key, self.read_record()?))
    }

    pub fn encode(&mut self, key: &str, read_ends: &Record) -> Outcome<()> {
        write_utf(self.output()?, key).map_err(spilling_error)?;
        self.write_record(read_ends)
    }

    fn read_record(&mut self) -> Outcome<Option<Record>> {
        match &mut self.ends {
            EndCodec::Plain(c) => Ok(c.decode()?.map(Record::Plain)),
            EndCodec::Barcoded(c) => Ok(c.decode()?.map(Record::Barcoded)),
        }
    }

    fn write_record(&mut self, value: &Record) -> Outcome<()> {
        match (&mut self.ends, value) {
            (EndCodec::Plain(c), Record::Plain(v)) => c.encode(v),
            (EndCodec::Plain(c), Record::Barcoded(v)) => c.encode(&v.read),
            (EndCodec::Barcoded(c), Record::Plain(v)) => c.encode(v),
            (EndCodec::Barcoded(c), Record::Barcoded(v)) => c.encode(v),
        }
    }
}

// RuHTSJDK lends a different stream to each call. Carry the selected codec's
// settings across calls without cloning it: the Java barcode clone resets force.
struct SpillCodec {
    barcoded: bool,
    force: bool,
}

impl SpillCodec {
    fn bind<'a>(&self) -> Codec<'a> {
        let mut codec = if self.barcoded {
            Codec::new(BarcodeCodec::default())
        } else {
            Codec::new(PlainCodec::default())
        };
        if self.force {
            codec.base().setForceSerialization();
        }
        codec
    }
}

impl PairInfoCodec<String, Option<Record>> for SpillCodec {
    fn encode(
        &mut self,
        output: &mut dyn Write,
        key: &String,
        value: &Option<Record>,
    ) -> io::Result<()> {
        let mut codec = self.bind();
        codec.setOutputStream(output);
        if let Some(value) = value {
            return codec.encode(key, value).map_err(io::Error::other);
        }
        // A truncated first score can leave a key with a null value in RAM.
        // On the next spill the key is written before the record is rejected.
        write_utf(output, key)
            .map_err(spilling_error)
            .map_err(io::Error::other)?;
        Err(io::Error::other(ThrowableRef::from(if self.barcoded {
            picard_error("Read was not a ReadEndsForMarkDuplicatesWithBarcodes")
        } else {
            null(r#"Cannot read field "score" because "read" is null"#)
        })))
    }

    fn decode(&mut self, input: &mut dyn Read) -> io::Result<(String, Option<Record>)> {
        let mut codec = self.bind();
        codec.setInputStream(input);
        codec.decode().map_err(io::Error::other)
    }
}

// DataOutputStream.writeUTF counts modified UTF-8 bytes, encoding each UTF-16
// code unit independently. Java checks the full length before writing a prefix.
fn write_utf(out: &mut dyn Write, key: &str) -> io::Result<()> {
    let mut buf = Vec::with_capacity(2 + key.len().min(65535));
    buf.extend_from_slice(&[0, 0]);
    for c in key.encode_utf16() {
        match c {
            1..=127 => buf.push(c as u8),
            0..=2047 => buf.extend_from_slice(&[0xc0 | (c >> 6) as u8, 0x80 | (c as u8 & 63)]),
            _ => buf.extend_from_slice(&[
                0xe0 | (c >> 12) as u8,
                0x80 | ((c >> 6) as u8 & 63),
                0x80 | (c as u8 & 63),
            ]),
        }
        if buf.len() - 2 > u16::MAX as usize {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "encoded string too long",
            ));
        }
    }
    let len = (buf.len() - 2) as u16;
    buf[..2].copy_from_slice(&len.to_be_bytes());
    out.write_all(&buf)
}

// Read the complete payload before interpreting the first character. In
// particular a malformed key leaves the stream at the following record.
fn read_utf_units(input: &mut dyn Read) -> io::Result<Vec<u16>> {
    let mut header = [0u8; 2];
    input.read_exact(&mut header)?;
    let mut payload = vec![0; usize::from(u16::from_be_bytes(header))];
    input.read_exact(&mut payload)?;
    let mut units = Vec::with_capacity(payload.len());
    let mut bytes = payload.into_iter();
    let malformed = || io::Error::new(io::ErrorKind::InvalidData, "malformed modified UTF-8 key");
    while let Some(first) = bytes.next() {
        // DataInputStream accepts zero and overlong two/three-byte encodings.
        let (mut unit, n) = match first {
            0..=127 => (u16::from(first), 0),
            192..=223 => (u16::from(first & 31), 1),
            224..=239 => (u16::from(first & 15), 2),
            _ => return Err(malformed()),
        };
        for _ in 0..n {
            let next = bytes
                .next()
                .filter(|b| b & 0xc0 == 0x80)
                .ok_or_else(malformed)?;
            unit = (unit << 6) | u16::from(next & 63);
        }
        units.push(unit);
    }
    Ok(units)
}

fn read_utf(input: &mut dyn Read) -> io::Result<String> {
    String::from_utf16(&read_utf_units(input)?)
        .map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn utf_preserves_code_units_and_framing() {
        let mut buf = Vec::new();
        write_utf(&mut buf, "\0\u{1f9ec}").unwrap();
        assert_eq!(buf, [0, 8, 192, 128, 237, 160, 190, 237, 183, 172]);
        let units = [0xd800, 0, 0xdc00];
        buf.extend_from_slice(&[0, 8, 237, 160, 128, 192, 128, 237, 176, 128]);
        let mut input = &buf[..];
        assert_eq!(read_utf(&mut input).unwrap(), "\0\u{1f9ec}");
        assert_eq!(read_utf_units(&mut input).unwrap(), units);
        assert!(input.is_empty());
    }
    #[test]
    fn a_failure_of_the_disk_is_the_cause() {
        use crate::helpers::uncaught::describe;
        let end = io::Error::from(io::ErrorKind::UnexpectedEof);
        assert_eq!(
            describe(&loading_error(end)),
            "picard.PicardException: Error loading ReadEndsForMarkDuplicatesMap from disk\n\
             Caused by: java.io.EOFException"
        );
        let full = io::Error::from_raw_os_error(28);
        assert_eq!(
            describe(&spilling_error(full)),
            "picard.PicardException: Error spilling ReadEndsForMarkDuplicatesMap to disk.\n\
             Caused by: java.io.IOException: No space left on device"
        );
        // An exception of the codec comes out of the map of HTSJDK as it was.
        let codec = ThrowableRef::from(picard_error("x"));
        let error = PairInfoMapError::Io(io::Error::other(codec));
        assert_eq!(describe(&map_error(error)), "picard.PicardException: x");
    }
    #[test]
    fn length_is_in_bytes_and_overflow_writes_nothing() {
        let mut out = Vec::new();
        write_utf(&mut out, &"\u{800}".repeat(21845)).unwrap();
        assert_eq!(&out[..2], &[255, 255]);
        assert!(write_utf(&mut out, &"\0".repeat(32768)).is_err());
        assert_eq!(out.len(), 65537);
        let mut malformed = &[0, 3, 0xff, 1, 2, 19][..];
        assert!(read_utf_units(&mut malformed).is_err());
        assert_eq!(malformed, &[19]);
    }
}
