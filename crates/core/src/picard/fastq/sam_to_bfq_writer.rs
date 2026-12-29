//! Picard's SAM/BAM/CRAM to MAQ BFQ writer.
#![allow(non_snake_case)]

use crate::{
    helpers::{
        bfq_gzip::{BfqGzip, Lanes},
        exceptions,
        lifecycle::log,
    },
    picard::cmdline::command_line_program::{
        NativeResult, local_path, refuse_input, warn_if_replaced,
    },
};
use ruhtsjdk::htsjdk::io::{HtsPath, IOPath};
use ruhtsjdk::htsjdk::samtools::{
    ReservedTagConstants, SAMRecord, SAMTagValue, SAMUtils, SamReadIterator, SamReader,
    SamReaderFactory, SortOrder,
    filter::{
        AggregateFilter, FailsVendorReadQualityFilter, FilteringSamIterator, SamRecordFilter,
        TagFilter, WholeReadClippedFilter,
    },
    util::{BinaryCodec, IOUtil, PeekableIterator, parallelism},
};
use std::{
    cell::RefCell,
    fs::File,
    io::{self, Write},
    path::{Path, PathBuf},
    rc::Rc,
};

const SEED_REGION_LENGTH: i32 = 28;
const MAX_SEED_REGION_NOCALL_FIXES: i32 = 2;

const NO_CALL: u8 = 4;
const UNKNOWN: u8 = 5;
/// The code of a base in the file, or one of the values above.
const CODES: [u8; 256] = {
    let mut codes = [UNKNOWN; 256];
    let mut i = 0;
    while i < 4 {
        codes[b"ACGT"[i] as usize] = i as u8;
        codes[b"acgt"[i] as usize] = i as u8;
        i += 1;
    }
    codes[b'N' as usize] = NO_CALL;
    codes[b'n' as usize] = NO_CALL;
    codes[b'.' as usize] = NO_CALL;
    codes
};

// File.getAbsolutePath() does not resolve symlinks or "..".
pub(super) fn absolute_file(file: &str) -> NativeResult<String> {
    let path = IOUtil::absolutePath(local_path(file)?)?;
    Ok(path.to_string_lossy().into_owned())
}

// BinaryCodec calls flush only on explicit close. Failed writes drop the
// encoder without turning an interrupted gzip member into a complete one.
struct FinishOnClose(BfqGzip<File>);

impl FinishOnClose {
    fn open(
        path: &Path,
        lanes: Option<&Rc<RefCell<Lanes<File>>>>,
        lane: usize,
    ) -> NativeResult<BinaryCodec<'static>> {
        let failure = |cause: Box<dyn std::error::Error>| {
            let full = IOUtil::absolutePath(path).unwrap_or_else(|_| path.to_path_buf());
            let raw = full.to_string_lossy();
            let uri = HtsPath::new(&raw)
                .map_or_else(|_| format!("file://{raw}"), |p| p.getURI().to_owned());
            let error = exceptions::error(
                "htsjdk.samtools.SAMException",
                format!("Error opening file for writing: {uri}"),
            );
            exceptions::caused(error, cause)
        };
        let file = File::create(path)
            .map_err(|e| failure(exceptions::nio_file(&path.to_string_lossy(), &e).into()))?;
        let level = IOUtil::getCompressionLevel();
        let gzip = BfqGzip::new(file, level, lanes, lane).map_err(|e| failure(e.into()))?;
        Ok(BinaryCodec::fromOutputStream(Self(gzip)))
    }
}
impl Write for FinishOnClose {
    fn write(&mut self, bytes: &[u8]) -> io::Result<usize> {
        self.0.write(bytes)
    }
    fn flush(&mut self) -> io::Result<()> {
        self.0.finish()
    }
}

pub struct SamToBfqWriter {
    sam_file: PathBuf,
    output_prefix: String,
    name_prefix: Option<String>,
    reference_sequence: Option<PathBuf>,
    paired_reads: bool,
    wrote: i32,
    increment: i32,
    chunk: i32,
    codec1: BinaryCodec<'static>,
    codec2: BinaryCodec<'static>,
    bases: Vec<u8>,
    /// What the two codecs share if the pool compresses for them.
    lanes: Option<Rc<RefCell<Lanes<File>>>>,
    include_non_pf_reads: bool,
    clip_adapters: bool,
    bases_to_write: Option<i32>,
}

impl SamToBfqWriter {
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        sam_file: &str,
        reference_sequence: Option<&str>,
        output_prefix: &str,
        total: Option<i32>,
        chunk: Option<i32>,
        paired_reads: bool,
        name_prefix: Option<&str>,
        include_non_pf_reads: bool,
        clip_adapters: bool,
        bases_to_write: Option<i32>,
    ) -> NativeResult<Self> {
        let sam_file = local_path(sam_file)?;
        IOUtil::assertFileIsReadable(&sam_file)?;
        let mut writer = Self {
            sam_file,
            reference_sequence: reference_sequence.map(local_path).transpose()?,
            output_prefix: output_prefix.to_owned(),
            paired_reads,
            name_prefix: name_prefix.map(str::to_owned),
            include_non_pf_reads: false,
            clip_adapters,
            bases_to_write,
            wrote: 0,
            increment: 1,
            chunk: chunk.unwrap_or(0),
            codec1: BinaryCodec::new(),
            codec2: BinaryCodec::new(),
            bases: Vec::new(),
            lanes: (parallelism::threads() > 1).then(|| Rc::new(RefCell::new(Lanes::new()))),
        };
        // In the source constructor this count runs before includeNonPfReads
        // is assigned, even when the caller explicitly requested non-PF reads.
        if let Some(total) = total {
            let writable = f64::from(writer.countWritableRecords()?);
            writer.increment = (writable / f64::from(total)).floor() as i32;
            if writer.increment == 0 {
                writer.increment = 1;
            }
        }
        writer.include_non_pf_reads = include_non_pf_reads;
        Ok(writer)
    }

    pub fn simple(
        sam_file: &str,
        output_prefix: &str,
        paired_reads: bool,
        name_prefix: Option<&str>,
        include_non_pf_reads: bool,
    ) -> NativeResult<Self> {
        Self::new(
            sam_file,
            None,
            output_prefix,
            None,
            None,
            paired_reads,
            name_prefix,
            include_non_pf_reads,
            true,
            None,
        )
    }

    // Equivalence: EQP-READ-ONLY
    pub fn writeBfqFiles(&mut self) -> NativeResult<()> {
        // The optional reference is supplied only to the counting pass.
        let mut reader = SamReaderFactory::makeDefault().open(&self.sam_file)?;
        let iter = reader.final_bam_tag_iterator()?;
        let tag = TagFilter::new(ReservedTagConstants::XN, SAMTagValue::Integer(1));
        let quality = FailsVendorReadQualityFilter::new();
        let clipped = WholeReadClippedFilter::new();
        let result = if self.paired_reads {
            self.writePairedEndBfqs(iter, tag, quality, clipped)
        } else {
            let mut filters: Vec<Box<dyn SamRecordFilter>> = vec![Box::new(tag), Box::new(clipped)];
            if !self.include_non_pf_reads {
                filters.push(Box::new(quality));
            }
            self.writeSingleEndBfqs(iter, AggregateFilter::new(filters))
        };
        if let Err(error) = result.and_then(|()| self.close_codecs()) {
            // What was written before the failure belongs in the files. If that fails, Java would
            // not have come to this failure.
            let error = self.settle().err().unwrap_or(error);
            // The caller may retain or reuse the writer after an exception.
            // Drop both incomplete streams now, without calling close().
            self.codec1 = BinaryCodec::new();
            self.codec2 = BinaryCodec::new();
            return Err(error);
        }
        log("SamToBfqWriter").info([format!("Wrote {} bfq records.", self.wrote)]);
        reader.close()?;
        Ok(())
    }

    fn writePairedEndBfqs(
        &mut self,
        mut iter: SamReadIterator<'_>,
        mut tag: TagFilter,
        mut quality: FailsVendorReadQualityFilter,
        mut clipped: WholeReadClippedFilter,
    ) -> NativeResult<()> {
        let mut index = 0i32;
        self.initializeNextBfqFiles(index)?;
        let mut records = 0i32;
        while let Some(first) = iter.next() {
            let first = first?;
            let Some(second) = iter.next() else {
                return Err(exceptions::error(
                    "picard.PicardException",
                    format!(
                        "Mismatched number of records in {}",
                        absolute_file(&self.sam_file.to_string_lossy())?
                    ),
                )
                .into());
            };
            let second = second?;
            if second.tryGetReadName()? != first.tryGetReadName()?
                || first.getFirstOfPairFlag()? == second.getFirstOfPairFlag()?
            {
                return Err(exceptions::error(
                    "picard.PicardException",
                    format!(
                        "Unmatched read pairs in {}: {}, {}.",
                        absolute_file(&self.sam_file.to_string_lossy())?,
                        first.tryGetReadName()?.unwrap_or("null"),
                        second.tryGetReadName()?.unwrap_or("null")
                    ),
                )
                .into());
            }
            if tag.filterOutPair(&first, &second)?
                || (!self.include_non_pf_reads && quality.filterOutPair(&first, &second)?)
                || clipped.filterOutPair(&first, &second)?
            {
                continue;
            }
            records = records.wrapping_add(1);
            if records.wrapping_rem(self.increment) == 0 {
                // The suffix follows input order. The selected stream follows
                // the first-of-pair bit, even when the mates arrive reversed.
                self.writeFastqRecord(first.getFirstOfPairFlag()?, first, "/1")?;
                self.writeFastqRecord(second.getFirstOfPairFlag()?, second, "/2")?;
                self.wrote_record(&mut index, "written")?;
            }
        }
        Ok(())
    }
    fn writeSingleEndBfqs(
        &mut self,
        iter: SamReadIterator<'_>,
        filters: AggregateFilter<'_>,
    ) -> NativeResult<()> {
        let mut index = 0i32;
        self.initializeNextBfqFiles(index)?;
        let mut records = 0i32;
        let mut filtered = FilteringSamIterator::fromReader(iter, filters, false)?;
        while filtered.hasNext() {
            let record = filtered.nextOrError()?;
            records = records.wrapping_add(1);
            if records.wrapping_rem(self.increment) == 0 {
                self.writeFastqRecord(true, record, "/1")?;
                self.wrote_record(&mut index, "processed")?;
            }
        }
        Ok(())
    }
    fn wrote_record(&mut self, index: &mut i32, done: &str) -> NativeResult<()> {
        self.wrote = self.wrote.wrapping_add(1);
        if self.wrote % 1_000_000 == 0 {
            log("SamToBfqWriter").info([format!("{} records {done}.", self.wrote)]);
        }
        // A boundary at EOF still opens a final empty chunk.
        if self.chunk > 0 && self.wrote % self.chunk == 0 {
            *index = index.wrapping_add(1);
            self.initializeNextBfqFiles(*index)?;
        }
        Ok(())
    }

    // Equivalence: EQP-BFQ-GZIP
    /// Without the pool every call of a codec has reached its file when it returns.
    fn settle(&mut self) -> NativeResult<()> {
        let Some(lanes) = &self.lanes else {
            return Ok(());
        };
        let failure = lanes.borrow_mut().settle().err();
        if failure.is_some() {
            // The codec reports it as the failure of a write, not of its close.
            lanes.borrow_mut().failure = failure;
            self.codec1.writeBytes(&[0])?;
        }
        Ok(())
    }
    fn close_codecs(&mut self) -> NativeResult<()> {
        self.settle()?;
        self.codec1.close()?;
        if self.paired_reads {
            self.codec2.close()?;
        }
        Ok(())
    }
    fn initializeNextBfqFiles(&mut self, file_index: i32) -> NativeResult<()> {
        self.close_codecs()?;
        let path = Self::getOutputFile(&self.output_prefix, 1, file_index)?;
        // No file of the chunk is opened if one of them is the input. That is the only argument
        // that is still read: the reference is for the count, which is over.
        let input = [&self.sam_file];
        refuse_input(input, &path)?;
        if self.paired_reads {
            refuse_input(input, Self::file_name(&self.output_prefix, 2, file_index))?;
        }
        self.codec1 = self.open(&path, 0)?;
        if self.paired_reads {
            let path = Self::getOutputFile(&self.output_prefix, 2, file_index)?;
            self.codec2 = self.open(&path, 1)?;
        }
        Ok(())
    }
    fn open(&self, path: &Path, lane: usize) -> NativeResult<BinaryCodec<'static>> {
        warn_if_replaced(&self.reference_sequence, &path.to_string_lossy());
        let codec = FinishOnClose::open(path, self.lanes.as_ref(), lane)?;
        let path = absolute_file(&path.to_string_lossy())?;
        log("SamToBfqWriter").info(["Now writing to file ", &path]);
        Ok(codec)
    }

    // Equivalence: EQP-BFQ-BYTES
    fn writeFastqRecord(
        &mut self,
        first_stream: bool,
        record: SAMRecord,
        suffix: &str,
    ) -> NativeResult<()> {
        let codec = if first_stream {
            &mut self.codec1
        } else {
            &mut self.codec2
        };
        let name = format!("{}{suffix}", record.tryGetReadName()?.unwrap_or("null"));
        let name = self
            .name_prefix
            .as_deref()
            .and_then(|p| name.strip_prefix(p))
            .unwrap_or(&name);
        // Keep the write order for errors: the name, and sometimes the length,
        // are already in the file when sequence encoding throws.
        codec.writeString(name, true, true)?;
        let length = record.getReadLength().max(0) as usize;
        self.bases.resize(length, 0);
        let (seqs, scores) = match record.pending_bam_bases_and_qualities(&mut self.bases) {
            Some(fields) => fields,
            None => {
                let seqs = record.tryGetReadBases()?.ok_or_else(|| {
                    exceptions::null("Cannot read the array length because \"readBases\" is null")
                })?;
                let scores = record.tryGetBaseQualities()?.ok_or_else(|| exceptions::null(r#"Cannot invoke "String.toCharArray()" because the return value of "htsjdk.samtools.SAMRecord.getBaseQualityString()" is null"#))?;
                // The text of an empty array is *, which gives the score 9.
                (
                    if seqs.is_empty() { b"*" } else { seqs },
                    if scores.is_empty() {
                        &[b'*' - 33]
                    } else {
                        scores
                    },
                )
            }
        };
        if scores
            .iter()
            .any(|&q| i32::from(q) > SAMUtils::MAX_PHRED_SCORE)
        {
            record.getBaseQualityString()?;
        }
        let seq_len = seqs.len() as i32;
        let mut retained = seq_len;
        if self.clip_adapters
            && let Some(trim) = record.getIntegerAttribute(ReservedTagConstants::XT)?
        {
            let n = record.getReadLength();
            if n != seq_len {
                return Err(exceptions::error(
                    "java.lang.IllegalArgumentException",
                    format!("length of read and seqs differ. Found {n} and '{seq_len}."),
                )
                .into());
            }
            retained = seq_len.min(SEED_REGION_LENGTH.max(trim.wrapping_sub(1)));
        }
        let count = self.bases_to_write.unwrap_or(seq_len);
        codec.writeInt(count)?;
        let encoded = Self::encodeSeqsAndQuals(seqs, scores, retained, count)?;
        codec.writeBytes(&encoded)?;
        Ok(())
    }

    fn encodeSeqsAndQuals(
        seqs: &[u8],
        scores: &[u8],
        retained: i32,
        count: i32,
    ) -> NativeResult<Vec<u8>> {
        if count < 0 {
            return Err(exceptions::error(
                "java.lang.NegativeArraySizeException",
                count.to_string(),
            )
            .into());
        }
        if count >= i32::MAX - 1 {
            return Err(exceptions::error(
                "java.lang.OutOfMemoryError",
                "Requested array size exceeds VM limit",
            )
            .into());
        }
        let mut encoded = Vec::new();
        encoded
            .try_reserve_exact(count as usize)
            .map_err(|_| exceptions::error("java.lang.OutOfMemoryError", "Java heap space"))?;
        let mut fixes = 0;
        for (i, &base) in seqs.iter().take(retained.min(count) as usize).enumerate() {
            let &score = scores
                .get(i)
                .ok_or_else(|| exceptions::bounds(i as i32, scores.len()))?;
            let (base, quality) = match CODES[usize::from(base)] {
                NO_CALL if i >= SEED_REGION_LENGTH as usize => (0, 1),
                NO_CALL => {
                    fixes += 1;
                    (0, u8::from(fixes <= MAX_SEED_REGION_NOCALL_FIXES))
                }
                UNKNOWN => {
                    let base = char::from(base);
                    return Err(exceptions::error(
                        "picard.PicardException",
                        format!("Unknown base when writing bfq file: {base}"),
                    )
                    .into());
                }
                code => (code, score.min(63)),
            };
            encoded.push(Self::encodeBaseAndQuality(base, quality));
        }
        encoded.resize(count as usize, Self::encodeBaseAndQuality(0, 1));
        Ok(encoded)
    }
    fn encodeBaseAndQuality(base: u8, quality: u8) -> u8 {
        (base << 6) | quality
    }
    // Equivalence: EQP-READ-ONLY
    fn countWritableRecords(&self) -> NativeResult<i32> {
        let mut factory = SamReaderFactory::makeDefault();
        let reference =
            crate::helpers::hts_records::absolute_reference(self.reference_sequence.as_deref())?;
        factory.referenceSequenceNullable(reference.as_deref())?;
        let mut reader = factory.open(&self.sam_file)?;
        if !reader
            .getFileHeader()
            .is_some_and(|h| h.getSortOrder() == SortOrder::queryname)
        {
            return Err(exceptions::error(
                "picard.PicardException",
                format!(
                    "Input file ({}) needs to be sorted by queryname.",
                    absolute_file(&self.sam_file.to_string_lossy())?
                ),
            )
            .into());
        }
        let mut count = 0i32;
        {
            let mut it = PeekableIterator::fromCloseable(reader.final_bam_tag_iterator()?);
            if self.paired_reads {
                while let Some(first) = it.next() {
                    let first = first?;
                    // PeekableIterator.next() returns null after the final read.
                    // The Java short-circuit operators govern which access fails.
                    let second = it.next().transpose()?;
                    if first.getAttribute(ReservedTagConstants::XN)?.is_some()
                        && second.as_ref().ok_or_else(|| exceptions::error("java.lang.NullPointerException", r#"Cannot invoke "htsjdk.samtools.SAMRecord.getAttribute(String)" because "second" is null"#))?
                        .getAttribute(ReservedTagConstants::XN)?.is_some(){
                        continue;
                    }
                    if !self.include_non_pf_reads && (first.getReadFailsVendorQualityCheckFlag() ||
                        second.as_ref().ok_or_else(|| exceptions::error("java.lang.NullPointerException", r#"Cannot invoke "htsjdk.samtools.SAMRecord.getReadFailsVendorQualityCheckFlag()" because "second" is null"#))?
                        .getReadFailsVendorQualityCheckFlag()){
                        continue;
                    }
                    count = count.wrapping_add(1);
                }
            } else {
                let mut filters: Vec<Box<dyn SamRecordFilter>> = vec![Box::new(TagFilter::new(
                    ReservedTagConstants::XN,
                    SAMTagValue::Integer(1),
                ))];
                if !self.include_non_pf_reads {
                    filters.push(Box::new(FailsVendorReadQualityFilter::new()));
                }
                let mut filtered = FilteringSamIterator::fromResults(
                    &mut it,
                    AggregateFilter::new(filters),
                    false,
                )?;
                while filtered.hasNext() {
                    filtered.nextOrError()?;
                    count = count.wrapping_add(1);
                }
            }
            it.close();
        }
        reader.close()?;
        Ok(count)
    }

    fn file_name(output_prefix: &str, read: i32, index: i32) -> PathBuf {
        format!("{output_prefix}{index}.{read}.bfq").into()
    }
    fn getOutputFile(output_prefix: &str, read: i32, index: i32) -> NativeResult<PathBuf> {
        let path = Self::file_name(output_prefix, read, index);
        IOUtil::assertFileIsWritable(&path)?;
        Ok(path)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::helpers::bam_projection::tests::{Random, directory, to_bam};
    use std::{fs, os::unix::fs::symlink};

    /// The header of the gzip file fails for a full device. A pipe whose reader has left takes the
    /// header and fails later: with the last bytes, or with a block of a long file.
    #[test]
    #[cfg(target_os = "linux")]
    fn a_failed_write_is_reported_where_java_notices_it() {
        let folder = std::env::temp_dir().join(format!("bfq-full-{}", std::process::id()));
        fs::create_dir_all(&folder).unwrap();
        let path = |name: &str| folder.join(name).to_str().unwrap().to_owned();
        let full = path("full.0.1.bfq");
        symlink("/dev/full", &full).unwrap();
        let pipe = path("pipe.0.1.bfq");
        let made = std::process::Command::new("mkfifo").arg(&pipe).status();
        assert!(made.unwrap().success());
        let input = path("in.sam");
        fs::write(&input, "@HD\tVN:1.6\n").unwrap();
        let mut state = 7_u64;
        let mut random = || {
            state = state
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1);
            (state >> 60) as usize % 4
        };
        let mut record = SAMRecord::new(None);
        record.setReadName("r");
        let bases: Vec<u8> = (0..10_000).map(|_| b"ACGT"[random()]).collect();
        record.setReadBases(bases);
        record.setBaseQualities(vec![40; 10_000]);
        let write = |output: &str, reads: usize, lanes: bool, opened: &dyn Fn()| {
            let prefix = path(output);
            let mut writer = SamToBfqWriter::new(
                &input, None, &prefix, None, None, false, None, true, true, None,
            )
            .unwrap();
            writer.lanes = lanes.then(|| Rc::new(RefCell::new(Lanes::new())));
            writer.initializeNextBfqFiles(0)?;
            opened();
            for _ in 0..reads {
                writer.writeFastqRecord(true, record.clone(), "")?;
            }
            writer.close_codecs()
        };
        let describe =
            |result: NativeResult<()>| crate::helpers::uncaught::describe(&*result.unwrap_err());
        let expected = format!(
            "htsjdk.samtools.SAMException: Error opening file for writing: file://{full}\n\
             Caused by: java.io.IOException: No space left on device"
        );
        let mut messages = Vec::new();
        // The first block comes after some of these reads. With the pool the last one shows it.
        for reads in (1..=10).chain([100]) {
            let texts = [false, true].map(|lanes| {
                assert_eq!(describe(write("full.", 1, lanes, &|| ())), expected);
                let pipe = pipe.clone();
                let reader = std::thread::spawn(move || {
                    let mut header = [0; 10];
                    io::Read::read_exact(&mut File::open(pipe).unwrap(), &mut header).unwrap();
                });
                let reader = RefCell::new(Some(reader));
                let left = || reader.take().unwrap().join().unwrap();
                describe(write("pipe.", reads, lanes, &left))
            });
            assert_eq!(texts[0], texts[1], "{reads}");
            messages.push(texts[0].clone());
        }
        messages.dedup();
        let expected = [
            "Broken pipe",
            "Write error; BinaryCodec in writemode; streamed file (filename not available)",
        ]
        .map(|message| {
            format!(
                "htsjdk.samtools.util.RuntimeIOException: {message}\n\
                 Caused by: java.io.IOException: Broken pipe"
            )
        });
        assert_eq!(messages, expected);
        fs::remove_dir_all(&folder).unwrap();
    }

    /// The input is one of the files that the command writes, by its name or by a link. The files
    /// of the chunks before are complete, and no file of the chunk is touched.
    #[test]
    fn an_output_file_that_is_the_input_is_refused() {
        let folder = std::env::temp_dir().join(format!("bfq-input-{}", std::process::id()));
        let mut text = "@HD\tVN:1.6\tSO:unsorted\n".to_owned();
        for pair in 0..5 {
            for flag in [77, 141] {
                let bases = format!("{}\t{}", "ACGT".repeat(5), "I".repeat(20));
                text += &format!("r{pair}\t{flag}\t*\t0\t0\t*\t*\t0\t0\t{bases}\n");
            }
        }
        let list = |out: &Path| {
            let entries = fs::read_dir(out).unwrap().map(|entry| entry.unwrap());
            let mut files: Vec<_> = entries
                .map(|e| (e.file_name(), fs::read(e.path()).unwrap()))
                .collect();
            files.sort();
            files
        };
        for paired in [false, true] {
            // Chunks of two reads or pairs, so there are files with the numbers 0, 1, 2 and so on.
            for (chunk, read) in [(0, 1), (0, 2), (1, 1), (1, 2), (2, 1), (2, 2)] {
                for link in ["", "symbolic", "hard"] {
                    let mut results = Vec::new();
                    for lanes in [false, true] {
                        fs::create_dir_all(folder.join("out")).unwrap();
                        let file = folder.join(format!("out/f.{chunk}.{read}.bfq"));
                        let input = if link.is_empty() {
                            file.clone()
                        } else {
                            folder.join("in.sam")
                        };
                        fs::write(&input, &text).unwrap();
                        match link {
                            "symbolic" => symlink(&input, &file).unwrap(),
                            "hard" => fs::hard_link(&input, &file).unwrap(),
                            _ => (),
                        }
                        let prefix = folder.join("out/f.");
                        let mut writer = SamToBfqWriter::new(
                            input.to_str().unwrap(),
                            None,
                            prefix.to_str().unwrap(),
                            None,
                            Some(2),
                            paired,
                            None,
                            true,
                            true,
                            None,
                        )
                        .unwrap();
                        writer.lanes = lanes.then(|| Rc::new(RefCell::new(Lanes::new())));
                        let result = writer.writeBfqFiles().map_err(|e| e.to_string());
                        assert_eq!(fs::read_to_string(&input).unwrap(), text);
                        let files = list(&folder.join("out"));
                        fs::remove_dir_all(&folder).unwrap();
                        if read == 1 || paired {
                            let message = result.unwrap_err();
                            assert!(message.contains("Input and output cannot be the same file."));
                            let before = chunk * if paired { 2 } else { 1 };
                            assert_eq!(files.len(), before + 1);
                        } else {
                            // Without pairs there is no second file.
                            result.unwrap();
                        }
                        results.push(files);
                    }
                    assert_eq!(results[0], results[1]);
                }
            }
        }
    }

    #[test]
    fn scores_are_packed_including_no_calls() {
        for len in [1, 2, 3, 27, 28, 29, 93, 151, 512] {
            let bases: String = "nN.ACGTacgt".chars().cycle().take(len).collect();
            for quality in 0..=93_u8 {
                let quals = vec![quality; len];
                let mut fixes = 0;
                let expected: Vec<u8> = bases
                    .bytes()
                    .enumerate()
                    .map(|(i, base)| {
                        let code = match base.to_ascii_uppercase() {
                            b'A' => 0,
                            b'C' => 1,
                            b'G' => 2,
                            b'T' => 3,
                            // At most two of the first 28 bases without a call get a quality.
                            _ if i < 28 => {
                                fixes += 1;
                                return u8::from(fixes <= 2);
                            }
                            _ => return 1,
                        };
                        code << 6 | quality.min(63)
                    })
                    .collect();
                let n = len as i32;
                let actual =
                    SamToBfqWriter::encodeSeqsAndQuals(bases.as_bytes(), &quals, n, n).unwrap();
                assert_eq!(actual, expected);
            }
        }
        for bad in b"R*=\0\xff\x40\x80" {
            assert!(SamToBfqWriter::encodeSeqsAndQuals(&[*bad], &[20], 1, 1).is_err());
        }
    }

    /// The file that Java's loop over the two texts of a record gives, for SAM and for BAM input.
    #[test]
    fn a_record_gives_the_bytes_of_its_texts() {
        let folder = directory("bfq-texts");
        let sam = folder.join("in.sam");
        let mut random = Random(11);
        for round in 0..60 {
            let mut text = "@HD\tVN:1.6\tSO:queryname\n".to_owned();
            let mut expected = Vec::new();
            let width = (round % 4 == 3).then(|| random.below(50) as i32);
            for i in 0..random.below(40) {
                let n = random.below(80) as usize;
                let mut letters = |of: &[u8]| -> String {
                    let mut letter = || of[random.below(of.len() as u32) as usize] as char;
                    (0..n).map(|_| letter()).collect()
                };
                let mut bases = letters(b"ACGTACGTACGTN");
                let scores: Vec<u8> = (b'!'..=b'~').collect();
                let mut quals = letters(&scores);
                // A missing sequence is an unknown base. It is in no file here.
                if n == 0 {
                    bases = "A".into();
                }
                if quals.is_empty() || quals == "*" {
                    quals = "*".into();
                }
                let trim = (i % 3 == 0).then(|| 2 + random.below(90) as i32);
                let tag = trim
                    .map(|trim| format!("\tXT:i:{trim}"))
                    .unwrap_or_default();
                text += &format!("p{i:02}\t4\t*\t0\t0\t*\t*\t0\t0\t{bases}\t{quals}{tag}\n");
                let name = format!("{i:02}/1\0");
                expected.extend((name.len() as i32).to_le_bytes());
                expected.extend(name.bytes());
                let length = bases.len() as i32;
                let kept = trim.map_or(length, |trim| length.min((trim - 1).max(28)));
                let count = width.unwrap_or(length);
                expected.extend(count.to_le_bytes());
                let mut fixes = 0;
                for at in 0..count {
                    let texts = (
                        bases.as_bytes().get(at as usize),
                        quals.as_bytes().get(at as usize),
                    );
                    expected.push(match texts {
                        (Some(b'N'), Some(_)) if at < kept => {
                            fixes += i32::from(at < 28);
                            u8::from(at >= 28 || fixes <= 2)
                        }
                        (Some(&base), Some(score)) if at < kept => {
                            let code = b"ACGT".iter().position(|&b| b == base).unwrap() as u8;
                            code << 6 | (score - 33).min(63)
                        }
                        _ => 1,
                    });
                }
            }
            fs::write(&sam, text).unwrap();
            for input in [&sam, &to_bam(&sam)] {
                let prefix = folder.join("out.").to_str().unwrap().to_owned();
                let mut writer = SamToBfqWriter::new(
                    input.to_str().unwrap(),
                    None,
                    &prefix,
                    None,
                    None,
                    false,
                    Some("p"),
                    true,
                    true,
                    width,
                )
                .unwrap();
                writer.writeBfqFiles().unwrap();
                let file = folder.join("out.0.1.bfq");
                let mut found = Vec::new();
                io::Read::read_to_end(
                    &mut IOUtil::openGzipFileForReading(&file).unwrap(),
                    &mut found,
                )
                .unwrap();
                assert_eq!(found, expected, "{round}");
            }
        }
        fs::remove_dir_all(&folder).unwrap();
    }
}
