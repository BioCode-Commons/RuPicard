//! Port of picard/util/SequenceDictionaryUtils.java.
use crate::{
    helpers::{exceptions, work_memory::run_length},
    picard::cmdline::command_line_program::NativeResult,
};
use ruhtsjdk::htsjdk::samtools::{
    SAMSequenceDictionary, SAMSequenceDictionaryCodec, SAMSequenceRecord,
    reference::{ReferenceSequence, ReferenceSequenceFile, ReferenceSequenceFileFactory},
    util::{
        IOUtil, SequenceUtil, SequenceUtilError, SortingCollection, SortingCollectionCodec,
        StringUtil,
        parallelism::{Ordered, threads},
    },
};
use rupicard_jdk::java::lang::throwable::ThrowableRef;
use std::{
    collections::VecDeque,
    io::{self, Read, Write},
    path::{Path, PathBuf},
};

/// The bases of consecutive sequences. Short ones stand in one text, because threads that free the
/// small pieces of each other are slow.
#[derive(Default)]
struct Bases {
    short: Vec<u8>,
    /// Where each of the short sequences ends.
    ends: Vec<usize>,
    /// A long sequence behind them. With one thread, it is any sequence, alone.
    long: Option<ReferenceSequence>,
    /// Bytes that all of them need until their records are returned.
    size: usize,
}
impl Bases {
    /// Bytes that are worth a job, about a millisecond of work.
    const JOB: usize = 1024 * 1024;
    /// What a sequence needs without its name and its bases: the record, the MD5 as a text and
    /// the end. This is generous, so that a file with millions of tiny sequences stays on disk.
    const RECORD: usize = 256;

    fn is_empty(&self) -> bool {
        self.ends.is_empty() && self.long.is_none()
    }
    fn add(&mut self, seq: ReferenceSequence) {
        self.size += seq.getBases().len() + seq.getName().len() + Self::RECORD;
        if seq.getBases().len() < Self::JOB / 8 {
            self.short.extend_from_slice(seq.getBases());
            self.ends.push(self.short.len());
        } else {
            self.long = Some(seq);
        }
    }
    fn is_full(&self) -> bool {
        self.long.is_some() || self.size >= Self::JOB
    }
    // Equivalence: EQP-DICTIONARY-AHEAD
    /// Append the MD5 of each sequence in upper case, and remove the sequences.
    fn hash(&mut self, hashes: &mut String) {
        self.size = 0;
        StringUtil::toUpperCaseInPlace(&mut self.short);
        let mut start = 0;
        for end in self.ends.drain(..) {
            hashes.push_str(&SequenceUtil::calculateMD5String(&self.short[start..end]));
            start = end;
        }
        self.short.clear();
        if let Some(mut seq) = self.long.take() {
            StringUtil::toUpperCaseInPlace(seq.getBasesMut());
            hashes.push_str(&SequenceUtil::calculateMD5String(seq.getBases()));
        }
    }
}

/// With one thread, one sequence is read ahead of the record that is returned, as in Picard.
/// Otherwise more of them are, and the pool computes the MD5.
pub struct SamSequenceRecordsIterator {
    file: Box<dyn ReferenceSequenceFile>,
    /// The sequences that have been read and not returned. Nothing is read behind a failure.
    read: VecDeque<NativeResult<SAMSequenceRecord>>,
    /// What came behind them.
    end: Option<NativeResult<()>>,
    /// The MD5 of the first of them from `hash` on, each of 32 characters.
    hashes: String,
    hash: usize,
    /// The jobs for the others: the MD5, their size, and the empty buffers.
    ahead: Ordered<(String, usize, Bases)>,
    /// The size of the jobs whose results have not been taken.
    size: usize,
    /// Buffers for the next job.
    spare: Vec<Bases>,
    /// Sequences that nobody will ask for are not read ahead.
    limit: usize,
    assembly: Option<String>,
    uri: Option<String>,
    species: Option<String>,
}
#[allow(non_snake_case)]
impl SamSequenceRecordsIterator {
    // Equivalence: EQP-DICTIONARY-AHEAD
    pub fn new(reference: &Path, truncate: bool) -> NativeResult<Self> {
        let file = ReferenceSequenceFileFactory::getReferenceSequenceFileTruncated(
            IOUtil::absolutePath(reference)?,
            truncate,
        )?;
        let mut it = Self {
            file,
            read: VecDeque::new(),
            end: None,
            hashes: String::new(),
            hash: 0,
            ahead: Ordered::new(),
            size: 0,
            spare: Vec::new(),
            limit: 0,
            assembly: None,
            uri: None,
            species: None,
        };
        it.advance()?;
        it.limit = usize::MAX;
        Ok(it)
    }
    /// The caller stops after this number of records.
    pub fn setLimit(&mut self, limit: usize) {
        self.limit = limit;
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
    fn makeSequenceRecord(&self, mut rec: SAMSequenceRecord) -> SAMSequenceRecord {
        rec.setAssembly(self.assembly.as_deref());
        rec.setAttribute("UR", self.uri.as_deref());
        rec.setSpecies(self.species.as_deref());
        rec
    }
    // Equivalence: EQP-DICTIONARY-AHEAD
    fn next_hash(&mut self) -> &str {
        while self.hash == self.hashes.len() {
            let (hashes, size, spare) = self.ahead.take().expect("each sequence has a job");
            (self.hashes, self.hash) = (hashes, 0);
            self.size -= size;
            self.spare.push(spare);
        }
        self.hash += 32;
        &self.hashes[self.hash - 32..self.hash]
    }
    // Equivalence: EQP-DICTIONARY-AHEAD
    /// Read the sequence after the last record that was returned, and more for the pool. A
    /// failure to read a sequence is due when no sequence before it is left.
    fn advance(&mut self) -> NativeResult<()> {
        /// Bytes in memory besides the last sequence that was read.
        const AHEAD: usize = 512 * 1024 * 1024;
        while self.end.is_none()
            && (self.read.is_empty()
                || (threads() > 1
                    && self.read.len() < self.limit
                    && self.size < AHEAD
                    && !self.ahead.is_full()))
        {
            let mut bases = self.spare.pop().unwrap_or_default();
            while self.end.is_none()
                && (bases.is_empty()
                    || (threads() > 1 && self.read.len() < self.limit && !bases.is_full()))
            {
                match self.file.nextSequence() {
                    Ok(Some(seq)) => {
                        let record = SAMSequenceRecord::new(seq.getName(), seq.length());
                        if record.is_err() {
                            self.end = Some(Ok(()));
                        }
                        self.read.push_back(record.map_err(Into::into));
                        if threads() == 1 {
                            bases.long = Some(seq);
                        } else {
                            bases.add(seq);
                        }
                    }
                    Ok(None) => self.end = Some(Ok(())),
                    Err(e) => self.end = Some(Err(e.into())),
                }
            }
            if threads() == 1 {
                self.hashes.drain(..self.hash);
                self.hash = 0;
                bases.hash(&mut self.hashes);
                self.spare.push(bases);
            } else {
                let size = bases.size;
                self.size += size;
                self.ahead.submit(move || {
                    let mut hashes = String::new();
                    bases.hash(&mut hashes);
                    (hashes, size, bases)
                });
            }
        }
        if self.read.is_empty()
            && let Some(end) = self.end.replace(Ok(()))
        {
            return end;
        }
        Ok(())
    }
    pub fn hasNext(&self) -> bool {
        !self.read.is_empty()
    }
    // The Java method reports an explicit error on exhaustion. It advances
    // before returning the record, even when a caller sets a sequence limit.
    #[allow(clippy::should_implement_trait)]
    pub fn next(&mut self) -> NativeResult<SAMSequenceRecord> {
        let record = self.read.pop_front().ok_or_else(|| {
            exceptions::error(
                "java.util.NoSuchElementException",
                "next() was called when hasNext() was false.",
            )
        })?;
        let mut record = record?;
        self.limit = self.limit.saturating_sub(1);
        // Reading goes on while the pool still computes the MD5 of this one.
        self.advance()?;
        record.setMd5(Some(self.next_hash()));
        Ok(self.makeSequenceRecord(record))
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
                return Err(exceptions::error(
                    "picard.PicardException",
                    format!("Sequence name {current} appears more than once in reference file"),
                )
                .into());
            }
            previous = Some(current);
        }
        Ok(())
    }
    // Equivalence: EQP-SORT-USERS
    pub fn makeSortingCollection() -> NativeResult<DictionaryNames> {
        // 256 bytes for one name and a tenth of the memory for all names.
        let capacity =
            run_length(|memory| (memory / 256 / 10).min(i64::from(i32::MAX - 32)) as i32);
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
        SequenceUtil::assertSequenceDictionariesEqual(first, second).map_err(|error| {
            let message = format!(
                "Sequence dictionary for ({left}) does not match sequence dictionary for ({right})"
            );
            Self::differ(message, error)
        })?;
        Ok(())
    }
    /// `catch (SequenceListsDifferException e) { throw new PicardException(message, e); }`. Another
    /// exception of the comparison passes, such as that of an M5 that is no number.
    pub fn differ(message: String, error: SequenceUtilError) -> ThrowableRef {
        match error {
            SequenceUtilError::Dictionaries(_) => {
                exceptions::caused(exceptions::picard_error(message), error)
            }
            _ => exceptions::of(&error),
        }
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
    fn a_wrong_md5_is_no_difference() {
        let dictionary = |md5: &str| {
            let mut record = SAMSequenceRecord::new("c", 9).unwrap();
            record.setMd5(Some(md5));
            let mut dictionary = SAMSequenceDictionary::new();
            dictionary.addSequence(record).unwrap();
            dictionary
        };
        let compare = |other: &str| {
            let (first, second) = (dictionary("ab"), dictionary(other));
            let compare = SequenceDictionaryUtils::assertSequenceDictionariesEqual;
            let error = compare(Some(&first), "a", Some(&second), "b").err()?;
            let error = exceptions::of(&*error);
            Some((error.toString().to_string(), error.getCause().is_some()))
        };
        assert_eq!(compare("00AB"), None);
        let text = "picard.PicardException: Sequence dictionary for (a) does not match \
                    sequence dictionary for (b)";
        assert_eq!(compare("ac"), Some((text.to_owned(), true)));
        let text = "java.lang.NumberFormatException: For input string: \"zz\" under radix 16";
        assert_eq!(compare("zz"), Some((text.to_owned(), false)));
    }

    /// The records of a FASTA file as name, length and MD5, and the failure that ends them.
    fn records(name: &str, text: &str, limit: usize) -> (Vec<(String, i32, String)>, String) {
        let path =
            std::env::temp_dir().join(format!("rupicard-{name}-{}.fasta", std::process::id()));
        std::fs::write(&path, text).unwrap();
        let mut found = Vec::new();
        let result = SamSequenceRecordsIterator::new(&path, true).and_then(|mut it| {
            it.setLimit(limit);
            while it.hasNext() && found.len() < limit {
                let record = it.next()?;
                found.push((
                    record.getSequenceName().unwrap().to_owned(),
                    record.getSequenceLength(),
                    record.getMd5().unwrap().to_owned(),
                ));
            }
            Ok(())
        });
        std::fs::remove_file(path).unwrap();
        (
            found,
            result.map_or_else(|e| e.to_string(), |()| String::new()),
        )
    }
    /// Many short sequences, one of several jobs, an empty one and one that is a job alone.
    fn sequences() -> Vec<(String, String)> {
        let length = |i: usize| match i {
            7 => 3_000_000,
            8 => 0,
            _ => i * 7919 % 50_000,
        };
        (0..300)
            .map(|i| {
                (
                    format!("s{i}"),
                    "acGTn".chars().cycle().skip(i).take(length(i)).collect(),
                )
            })
            .collect()
    }
    fn fasta(sequences: &[(String, String)]) -> String {
        let line = |(name, bases): &(String, String)| format!(">{name} text\n{bases}\n");
        sequences.iter().map(line).collect()
    }
    fn expected(sequences: &[(String, String)]) -> Vec<(String, i32, String)> {
        let record = |(name, bases): &(String, String)| {
            let md5 = SequenceUtil::calculateMD5String(bases.to_uppercase().as_bytes());
            (name.clone(), bases.len() as i32, md5)
        };
        sequences.iter().map(record).collect()
    }

    #[test]
    fn millions_of_tiny_sequences_stay_in_the_file() {
        // The record, the MD5 and the end of its bases
        assert!(size_of::<SAMSequenceRecord>() + 32 + size_of::<usize>() <= Bases::RECORD);
        // Without bases, with one, and with long names
        for (kind, bases, name) in [("empty", "", 1), ("one", "A", 1), ("names", "", 2000)] {
            let count = 4 * 2 * threads() * Bases::JOB / (Bases::RECORD + name);
            let path = std::env::temp_dir()
                .join(format!("rupicard-tiny-{kind}-{}.fasta", std::process::id()));
            let line = |i: usize| format!(">{i:0name$}\n{bases}\n");
            std::fs::write(&path, (0..count).map(line).collect::<String>()).unwrap();
            let mut it = SamSequenceRecordsIterator::new(&path, true).unwrap();
            let mut seen = 0;
            while it.hasNext() {
                let size = it.read.len() * (Bases::RECORD + name + bases.len());
                // Two jobs for each thread, and what the results of a job before have left
                let most = (2 * threads() + 1) * (Bases::JOB + Bases::RECORD + name + 8);
                assert!(size <= most, "{kind}: {size} bytes");
                it.next().unwrap();
                seen += 1;
            }
            std::fs::remove_file(path).unwrap();
            assert_eq!(seen, count);
        }
    }

    #[test]
    fn sequences_read_ahead_give_the_records_in_order() {
        let sequences = sequences();
        let text = fasta(&sequences);
        for limit in [0, 1, 7, 8, 299, 300, 301, usize::MAX] {
            let (found, failure) = records("ahead", &text, limit);
            let count = limit.min(sequences.len());
            assert!(found == expected(&sequences[..count]), "{limit}");
            assert_eq!(failure, "");
        }
        assert_eq!(records("empty", "", 5), (Vec::new(), String::new()));
    }

    #[test]
    fn nothing_is_read_behind_a_sequence_without_a_record() {
        let sequences = sequences();
        for good in [0, 1, 8, 200] {
            let text = fasta(&sequences[..good]) + ">*c\nACGT\n>\nACGT\n";
            let (found, failure) = records("name", &text, usize::MAX);
            assert!(found == expected(&sequences[..good]), "{good}");
            assert!(failure.contains("Sequence name '*c'"), "{failure}");
        }
    }

    #[test]
    fn a_buffer_is_empty_after_its_job() {
        let md5 = |bases: &str| SequenceUtil::calculateMD5String(bases.as_bytes());
        let mut bases = Bases::default();
        for i in 0..3 {
            assert!(bases.is_empty() && bases.size == 0);
            for text in ["ac", "", "gN"] {
                bases.add(ReferenceSequence::new("s", 0, text));
            }
            assert_eq!(bases.size, 4 + 3 * (1 + Bases::RECORD));
            let mut hashes = String::from("before");
            bases.hash(&mut hashes);
            assert_eq!(
                hashes,
                ["before", &md5("AC"), &md5(""), &md5("GN")].concat(),
                "{i}"
            );
        }
    }

    /// The sequence that the file gives after `count` records have been taken with this limit.
    fn next_in_file(name: &str, text: &str, limit: usize, count: usize) -> String {
        let path =
            std::env::temp_dir().join(format!("rupicard-{name}-{}.fasta", std::process::id()));
        std::fs::write(&path, text).unwrap();
        let mut it = SamSequenceRecordsIterator::new(&path, true).unwrap();
        it.setLimit(limit);
        for _ in 0..count {
            let _ = it.next();
        }
        std::fs::remove_file(path).unwrap();
        let next = it.file.nextSequence().unwrap().unwrap();
        next.getName().to_owned()
    }

    #[test]
    fn no_more_is_read_than_picard_reads() {
        // Picard reads one sequence more than it returns.
        let sequences = sequences();
        let text = fasta(&sequences);
        for limit in [1, 2, 9, 200] {
            let expected = format!("s{}", limit + 1);
            assert_eq!(next_in_file("limit", &text, limit, limit), expected);
        }
        // It reads nothing behind a sequence that has no record.
        for good in [0, 1, 9] {
            let text = fasta(&sequences[..good]) + ">*c\nACGT\n>after\nAC\n";
            assert_eq!(next_in_file("behind", &text, 1000, good + 1), "after");
        }
    }

    #[test]
    fn a_sequence_that_cannot_be_read_hides_the_record_before_it() {
        let sequences = sequences();
        for good in [0, 1, 2, 8, 9, 200] {
            let text = fasta(&sequences[..good]) + ">\nACGT\n>last\nAC\n";
            let (found, failure) = records("hidden", &text, usize::MAX);
            assert!(
                found == expected(&sequences[..good.saturating_sub(1)]),
                "{good}"
            );
            assert!(
                failure.contains("Missing sequence name in FASTA"),
                "{failure}"
            );
            // The caller stops before it comes to the sequence.
            if good > 1 {
                let (found, failure) = records("early", &text, good - 1);
                assert!(found == expected(&sequences[..good - 1]), "{good}");
                assert_eq!(failure, "");
            }
        }
    }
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
