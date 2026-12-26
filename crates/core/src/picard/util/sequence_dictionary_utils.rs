//! Port of picard/util/SequenceDictionaryUtils.java.
use crate::picard::cmdline::command_line_program::NativeResult;
use ruhtsjdk::htsjdk::samtools::{
    SAMSequenceDictionary, SAMSequenceDictionaryCodec, SAMSequenceRecord,
    reference::{ReferenceSequence, ReferenceSequenceFile, ReferenceSequenceFileFactory},
    util::{
        IOUtil, Md5CalculatingOutputStream, SequenceUtil, SortingCollection,
        SortingCollectionCodec, StringUtil,
    },
};
use std::{
    io::{self, Read, Write},
    path::{Path, PathBuf},
};

enum PendingSequence {
    Whole(ReferenceSequence),
    Indexed {
        name: String,
        length: i32,
        md5: String,
    },
}

pub struct SamSequenceRecordsIterator {
    file: Box<dyn ReferenceSequenceFile>,
    pending: Option<PendingSequence>,
    ordinal: i32,
    assembly: Option<String>,
    uri: Option<String>,
    species: Option<String>,
}
#[allow(non_snake_case)]
impl SamSequenceRecordsIterator {
    pub fn new(reference: &Path, truncate: bool) -> NativeResult<Self> {
        let file =
            ReferenceSequenceFileFactory::getReferenceSequenceFileTruncated(reference, truncate)?;
        let mut reader = Self {
            file,
            ordinal: 0,
            pending: None,
            assembly: None,
            uri: None,
            species: None,
        };
        reader.pending = reader.read_pending()?;
        Ok(reader)
    }

    fn read_pending(&mut self) -> NativeResult<Option<PendingSequence>> {
        // A path-based indexed reader checks dictionary names, order and
        // lengths against the index at open. Without that guarantee use
        // the original iterator, including its name and whitespace rules.
        if self.file.isIndexed()
            && let Some(dict) = self.file.getSequenceDictionary()
        {
            let Some(rec) = dict.getSequenceByIndex(self.ordinal) else {
                return Ok(None);
            };
            let name = rec.getSequenceName().unwrap_or("null").to_owned();
            self.ordinal += 1;
            let mut stream = Md5CalculatingOutputStream::new(io::sink(), None);
            let mut block = Vec::new();
            let mut length = 0;
            let mut result = Ok(());
            let found = self.file.visit_sequence_chunks(&name, &mut |_, bytes| {
                if result.is_ok() {
                    block.clear();
                    block.extend_from_slice(bytes);
                    StringUtil::toUpperCaseInPlace(&mut block);
                    length += block.len() as i32;
                    result = stream.write(&block);
                }
            })?;
            if !found {
                return Ok(None);
            }
            result?;
            stream.close()?;
            let md5 = stream.md5()?.to_owned();
            return Ok(Some(PendingSequence::Indexed { name, length, md5 }));
        }
        Ok(self.file.nextSequence()?.map(PendingSequence::Whole))
    }
    pub fn setGenomeAssembly(&mut self, value: Option<&str>) {
        self.assembly = value.map(str::to_owned);
    }
    pub fn setSpecies(&mut self, value: Option<&str>) {
        self.species = value.map(str::to_owned);
    }
    pub fn setUri(&mut self, value: Option<&str>) {
        self.uri = value.map(str::to_owned);
    }
    fn md5Hash(bytes: &[u8]) -> String {
        SequenceUtil::calculateMD5String(bytes)
    }
    fn makeSequenceRecord(&self, seq: PendingSequence) -> NativeResult<SAMSequenceRecord> {
        // Metadata can change between hasNext and next. Apply it only
        // when handing the record to the caller, as in the original.
        let (mut rec, md5) = match seq {
            PendingSequence::Whole(mut seq) => {
                let rec = SAMSequenceRecord::new(seq.getName(), seq.length())?;
                StringUtil::toUpperCaseInPlace(seq.getBasesMut());
                (rec, Self::md5Hash(seq.getBases()))
            }
            PendingSequence::Indexed { name, length, md5 } => {
                (SAMSequenceRecord::new(&name, length)?, md5)
            }
        };
        rec.setMd5(Some(&md5));
        rec.setAssembly(self.assembly.as_deref());
        rec.setAttribute("UR", self.uri.as_deref());
        rec.setSpecies(self.species.as_deref());
        Ok(rec)
    }
    pub fn hasNext(&self) -> bool {
        self.pending.is_some()
    }
    // The Java method reports an explicit error on exhaustion. It advances
    // before returning the record, even when a caller sets a sequence limit.
    #[allow(clippy::should_implement_trait)]
    pub fn next(&mut self) -> NativeResult<SAMSequenceRecord> {
        let seq = self
            .pending
            .take()
            .ok_or("next() was called when hasNext() was false.")?;
        let record = self.makeSequenceRecord(seq)?;
        self.pending = self.read_pending()?;
        Ok(record)
    }
}

pub struct SequenceDictionaryUtils;
type NameCollection = SortingCollection<String, StringCodec, fn(&String, &String) -> i32>;
pub struct DictionaryNames {
    names: NameCollection,
    directory: PathBuf,
}
impl Drop for DictionaryNames {
    fn drop(&mut self) {
        self.names.cleanup();
        let _ = std::fs::remove_dir(&self.directory);
    }
}
#[allow(non_snake_case)]
impl SequenceDictionaryUtils {
    pub fn encodeDictionary(
        writer: &mut impl Write,
        records: &mut SamSequenceRecordsIterator,
    ) -> NativeResult<()> {
        let mut codec = SAMSequenceDictionaryCodec::new(writer);
        codec.encodeHeaderLine(false)?;
        let mut scratch = Self::makeSortingCollection()?;
        while records.hasNext() {
            let record = records.next()?;
            codec.encodeSequenceRecord(&record)?;
            scratch.names.add(
                record
                    .getSequenceName()
                    .ok_or("Missing sequence name")?
                    .to_owned(),
            )?;
        }
        let mut previous = None;
        for item in scratch.names.iterator()? {
            let current = item?;
            if previous.as_ref() == Some(&current) {
                return Err(format!(
                    "Sequence name {current} appears more than once in reference file"
                )
                .into());
            }
            previous = Some(current);
        }
        Ok(())
    }
    pub fn makeSortingCollection() -> NativeResult<DictionaryNames> {
        // This setting affects spill frequency only. Account for the smaller
        // of physical memory and any cgroup limit in place of Runtime.maxMemory.
        let physical = std::fs::read_to_string("/proc/meminfo")
            .ok()
            .and_then(|s| {
                s.lines()
                    .find(|l| l.starts_with("MemTotal:"))?
                    .split_whitespace()
                    .nth(1)?
                    .parse::<u64>()
                    .ok()
            })
            .map(|k| k.saturating_mul(1024));
        let limit = std::fs::read_to_string("/sys/fs/cgroup/memory.max")
            .ok()
            .and_then(|s| s.trim().parse::<u64>().ok());
        let bytes = physical.into_iter().chain(limit).min().unwrap_or(1 << 30);
        let capacity = (bytes / 256 / 10).clamp(1, (i32::MAX - 32) as u64) as i32;
        let directory = IOUtil::createTempDir("SamDictionaryNames")?;
        let compare: fn(&String, &String) -> i32 =
            |a, b| a.encode_utf16().cmp(b.encode_utf16()) as i32;
        let names: NameCollection = SortingCollection::newInstanceFromPaths(
            StringCodec::default(),
            compare,
            capacity,
            [&directory],
        )?;
        Ok(DictionaryNames { names, directory })
    }
    pub fn assertSequenceDictionariesEqual(
        first: Option<&SAMSequenceDictionary>,
        left: &str,
        second: Option<&SAMSequenceDictionary>,
        right: &str,
    ) -> NativeResult<()> {
        SequenceUtil::assertSequenceDictionariesEqual(first,second).map_err(|e|format!("Sequence dictionary for ({left}) does not match sequence dictionary for ({right}): {e}"))?;
        Ok(())
    }
}

// SortingCollection supplies a fresh stream to each operation. Store the
// stream mode and the reusable modified UTF-8 buffer instead of raw handles.
#[derive(Default)]
struct StringCodec {
    buffer: Vec<u8>,
    reading: Option<bool>,
}
impl Clone for StringCodec {
    fn clone(&self) -> Self {
        Self::default()
    }
}
impl SortingCollectionCodec<String> for StringCodec {
    fn setOutputStream(&mut self, _output: &mut dyn Write) -> io::Result<()> {
        self.reading = Some(false);
        self.buffer.clear();
        Ok(())
    }
    fn setInputStream(&mut self, _input: &mut dyn Read) -> io::Result<()> {
        self.reading = Some(true);
        self.buffer.clear();
        Ok(())
    }
    fn encode(&mut self, text: &String, out: &mut dyn Write) -> io::Result<()> {
        if self.reading != Some(false) {
            return Err(io::Error::other("Output stream is unset"));
        }
        self.buffer.clear();
        for ch in text.encode_utf16() {
            let b = ch as u8;
            match ch {
                1..=127 => self.buffer.push(b),
                0..=2047 => self
                    .buffer
                    .extend_from_slice(&[0xc0 | (ch >> 6) as u8, 0x80 | (b & 63)]),
                _ => self.buffer.extend_from_slice(&[
                    0xe0 | (ch >> 12) as u8,
                    0x80 | ((ch >> 6) as u8 & 63),
                    0x80 | (b & 63),
                ]),
            }
        }
        let length = u16::try_from(self.buffer.len())
            .map_err(|_| io::Error::new(io::ErrorKind::InvalidInput, "encoded string too long"))?;
        out.write_all(&length.to_be_bytes())?;
        out.write_all(&self.buffer)
    }
    fn decode(&mut self, input: &mut dyn Read) -> io::Result<Option<String>> {
        if self.reading != Some(true) {
            return Err(io::Error::other("Input stream is unset"));
        }
        let mut length = [0u8; 2];
        if let Err(e) = input.read_exact(&mut length) {
            return if e.kind() == io::ErrorKind::UnexpectedEof {
                Ok(None)
            } else {
                Err(e)
            };
        }
        self.buffer.resize(u16::from_be_bytes(length) as usize, 0);
        if let Err(e) = input.read_exact(&mut self.buffer) {
            return if e.kind() == io::ErrorKind::UnexpectedEof {
                Ok(None)
            } else {
                Err(e)
            };
        }
        let invalid = || {
            io::Error::new(
                io::ErrorKind::InvalidData,
                "Malformed modified UTF-8 sequence name",
            )
        };
        let mut bytes = self.buffer.iter().copied();
        let mut units = Vec::new();
        while let Some(b) = bytes.next() {
            let (mut ch, trailing) = match b {
                0..=127 => (u16::from(b), 0),
                192..=223 => (u16::from(b & 31), 1),
                224..=239 => (u16::from(b & 15), 2),
                _ => return Err(invalid()),
            };
            for _ in 0..trailing {
                let v = bytes
                    .next()
                    .filter(|b| b & 192 == 128)
                    .ok_or_else(invalid)?;
                ch = (ch << 6) | u16::from(v & 63);
            }
            units.push(ch);
        }
        String::from_utf16(&units).map(Some).map_err(|_| invalid())
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn java_modified_utf8_spill() {
        let mut codec = StringCodec::default();
        let mut data = Vec::new();
        codec.setOutputStream(&mut data).unwrap();
        let name = "a\0é😀".to_owned();
        codec.encode(&name, &mut data).unwrap();
        assert_eq!(
            data,
            [0, 11, 97, 192, 128, 195, 169, 237, 160, 189, 237, 184, 128]
        );
        let mut input = data.as_slice();
        let mut decoder = codec.clone();
        decoder.setInputStream(&mut input).unwrap();
        assert_eq!(decoder.decode(&mut input).unwrap(), Some(name));
        assert_eq!(decoder.decode(&mut input).unwrap(), None);
        assert!(codec.encode(&"X".repeat(65536), &mut data).is_err());
    }
    #[test]
    fn spilled_names_preserve_utf16_order() {
        let mut sorted = SortingCollection::newInstanceFromPaths(
            StringCodec::default(),
            |a, b| a.encode_utf16().cmp(b.encode_utf16()) as i32,
            2,
            [std::env::temp_dir()],
        )
        .unwrap();
        for name in ["\u{e000}", "😀", "b", "aa", "aa"] {
            sorted.add(name.into()).unwrap();
        }
        let values = sorted
            .iterator()
            .unwrap()
            .collect::<Result<Vec<_>, _>>()
            .unwrap();
        assert_eq!(values, ["aa", "aa", "b", "😀", "\u{e000}"]);
    }
}
