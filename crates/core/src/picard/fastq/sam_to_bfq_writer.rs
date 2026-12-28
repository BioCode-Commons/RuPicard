//! Picard's SAM/BAM/CRAM to MAQ BFQ writer.
#![allow(non_snake_case)]

use crate::{
    helpers::bfq_gzip::BfqGzip,
    picard::cmdline::command_line_program::{NativeResult, local_path},
};
use ruhtsjdk::htsjdk::io::{HtsPath, IOPath};
use ruhtsjdk::htsjdk::samtools::{
    ReservedTagConstants, SAMRecord, SAMRecordError, SAMTagValue, SamReadIterator, SamReader,
    SamReaderFactory, SortOrder,
    filter::{
        AggregateFilter, FailsVendorReadQualityFilter, FilteringSamIterator, SamRecordFilter,
        TagFilter, WholeReadClippedFilter,
    },
    util::{BinaryCodec, IOUtil, IOUtilError, PeekableIterator},
};
use std::{
    cell::Cell,
    fs::File,
    io::{self, Write},
    path::{Path, PathBuf},
};

const SEED_REGION_LENGTH: i32 = 28;
const MAX_SEED_REGION_NOCALL_FIXES: i32 = 2;

fn java_error(class: &str, message: Option<String>) -> String {
    // RuHTSJDK #37 wraps the lazy reference source's missing-reference
    // error as an I/O failure. Preserve genuine I/O errors unchanged.
    let class = if class == "htsjdk.samtools.util.RuntimeIOException"
        && message.as_deref().is_some_and(|m| {
            m.starts_with("A reference must be supplied that includes the reference sequence for ")
                && m.ends_with('.')
        }) {
        "java.lang.IllegalArgumentException"
    } else {
        class
    };
    match message {
        Some(text) => format!("{class}: {text}"),
        None => class.to_owned(),
    }
}
fn file_error(e: IOUtilError) -> String {
    format!("{}: {}", e.className(), e.getMessage())
}
fn record_error(e: SAMRecordError) -> String {
    java_error(e.className(), e.getMessageOrNull().map(str::to_owned))
}
fn codec_error(e: std::io::Error) -> String {
    format!("htsjdk.samtools.util.RuntimeIOException: {e}")
}

// File.getAbsolutePath() does not resolve symlinks or "..".
pub(super) fn absolute_file(file: &str) -> NativeResult<String> {
    let path = local_path(file)?;
    let full = if path.is_absolute() {
        path
    } else {
        std::env::current_dir()?.join(path)
    };
    Ok(full.to_string_lossy().into_owned())
}

// BinaryCodec calls flush only on explicit close. Failed writes drop the
// encoder without turning an interrupted gzip member into a complete one.
struct FinishOnClose(BfqGzip<File>);

impl FinishOnClose {
    fn open(path: &Path) -> NativeResult<BinaryCodec<'static>> {
        let open_error = |_: io::Error| {
            let full = std::path::absolute(path).unwrap_or_else(|_| path.to_path_buf());
            let raw = full.to_string_lossy();
            let uri = HtsPath::new(&raw)
                .map_or_else(|_| format!("file://{raw}"), |p| p.getURI().to_owned());
            format!("htsjdk.samtools.SAMException: Error opening file for writing: {uri}")
        };
        let file = File::create(path).map_err(open_error)?;
        let gzip = BfqGzip::new(file, IOUtil::getCompressionLevel()).map_err(open_error)?;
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

const BFQ_FILTER_KEYS: [i16; 2] = [i16::from_le_bytes(*b"XN"), i16::from_le_bytes(*b"XT")];

// FilteringSamIterator deliberately reads ahead before applying its filter.
// Keep that order, including failures, and skip tag materialization only
// when both reserved tags are provably absent.
struct BfqFilter<'a, 'pending> {
    no_adapter: &'pending Cell<bool>,
    ordinary: AggregateFilter<'a>,
    include_non_pf: bool,
}

impl SamRecordFilter for BfqFilter<'_, '_> {
    fn filterOut(&mut self, record: &SAMRecord) -> Result<bool, SAMRecordError> {
        let untagged = record.pending_bam_tags_absent(&BFQ_FILTER_KEYS);
        self.no_adapter.set(untagged);
        if untagged {
            Ok(!self.include_non_pf && record.getReadFailsVendorQualityCheckFlag())
        } else {
            self.ordinary.filterOut(record)
        }
    }

    fn filterOutPair(
        &mut self,
        first: &SAMRecord,
        second: &SAMRecord,
    ) -> Result<bool, SAMRecordError> {
        self.ordinary.filterOutPair(first, second)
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
        IOUtil::assertFileIsReadable(&sam_file).map_err(file_error)?;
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

    pub fn writeBfqFiles(&mut self) -> NativeResult<()> {
        // The optional reference is supplied only to the counting pass.
        let mut reader = SamReaderFactory::makeDefault()
            .open(&self.sam_file)
            .map_err(|e| java_error(e.className(), e.getMessage()))?;
        // This is an owned, single-pass local reader. Keep normal validation,
        // but allow already checked fields to remain packed until needed.
        let iter = if self.sam_file.is_file() {
            reader.prepare_packed_bam_scan(0);
            reader.final_bam_tag_iterator()
        } else {
            reader.iterator()
        }
        .map_err(|e| java_error(e.className(), e.getMessage()))?;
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
            // The caller may retain or reuse the writer after an exception.
            // Drop both incomplete streams now, without calling close().
            self.codec1 = BinaryCodec::new();
            self.codec2 = BinaryCodec::new();
            return Err(error);
        }
        reader
            .close()
            .map_err(|e| java_error(e.className(), e.getMessage()))?;
        Ok(())
    }

    fn writePairedEndBfqs(
        &mut self,
        mut iter: SamReadIterator<'_>,
        mut tag: TagFilter,
        mut quality: FailsVendorReadQualityFilter,
        mut clipped: WholeReadClippedFilter,
    ) -> NativeResult<()> {
        let mut name_buffer = String::new();
        let mut index = 0i32;
        self.initializeNextBfqFiles(index)?;
        let mut records = 0i32;
        while let Some(first) = iter.next() {
            let first = first.map_err(|e| java_error(e.className(), e.getMessage()))?;
            let Some(second) = iter.next() else {
                return Err(format!(
                    "picard.PicardException: Mismatched number of records in {}",
                    absolute_file(&self.sam_file.to_string_lossy())?
                )
                .into());
            };
            let second = second.map_err(|e| java_error(e.className(), e.getMessage()))?;
            // On a miss preserve the original getter order and diagnostics.
            let different_names = second.compare_pending_bam_names(&first).map_or_else(
                || second.getReadName() != first.getReadName(),
                |order| !order.is_eq(),
            );
            if different_names
                || first.getFirstOfPairFlag().map_err(record_error)?
                    == second.getFirstOfPairFlag().map_err(record_error)?
            {
                return Err(format!(
                    "picard.PicardException: Unmatched read pairs in {}: {}, {}.",
                    absolute_file(&self.sam_file.to_string_lossy())?,
                    first.getReadName().unwrap_or("null"),
                    second.getReadName().unwrap_or("null")
                )
                .into());
            }
            let untagged = first.pending_bam_tags_absent(&BFQ_FILTER_KEYS)
                && second.pending_bam_tags_absent(&BFQ_FILTER_KEYS);
            if (!untagged && tag.filterOutPair(&first, &second).map_err(record_error)?)
                || (!self.include_non_pf_reads
                    && quality
                        .filterOutPair(&first, &second)
                        .map_err(record_error)?)
                || (!untagged
                    && clipped
                        .filterOutPair(&first, &second)
                        .map_err(record_error)?)
            {
                continue;
            }
            records = records.wrapping_add(1);
            if records.wrapping_rem(self.increment) == 0 {
                // The suffix follows input order. The selected stream follows
                // the first-of-pair bit, even when the mates arrive reversed.
                self.writeFastqRecord(
                    first.getFirstOfPairFlag().map_err(record_error)?,
                    first,
                    "/1",
                    &mut name_buffer,
                    untagged,
                )?;
                self.writeFastqRecord(
                    second.getFirstOfPairFlag().map_err(record_error)?,
                    second,
                    "/2",
                    &mut name_buffer,
                    untagged,
                )?;
                self.wrote_record(&mut index)?;
            }
        }
        Ok(())
    }
    fn writeSingleEndBfqs(
        &mut self,
        iter: SamReadIterator<'_>,
        filters: AggregateFilter<'_>,
    ) -> NativeResult<()> {
        let mut name_buffer = String::new();
        let mut index = 0i32;
        self.initializeNextBfqFiles(index)?;
        let mut records = 0i32;
        let no_adapter = Cell::new(false);
        let filters = BfqFilter {
            no_adapter: &no_adapter,
            ordinary: filters,
            include_non_pf: self.include_non_pf_reads,
        };
        let mut filtered = FilteringSamIterator::fromReader(iter, filters, false)
            .map_err(|e| java_error(e.className(), e.getMessage()))?;
        while filtered.hasNext() {
            // The by-record filter has already accepted the pending row.
            // nextOrError looks ahead and replaces this flag before returning.
            let no_trim = no_adapter.replace(false);
            let record = filtered
                .nextOrError()
                .map_err(|e| java_error(e.className(), e.getMessage()))?;
            records = records.wrapping_add(1);
            if records.wrapping_rem(self.increment) == 0 {
                self.writeFastqRecord(true, record, "/1", &mut name_buffer, no_trim)?;
                self.wrote_record(&mut index)?;
            }
        }
        Ok(())
    }
    fn wrote_record(&mut self, index: &mut i32) -> NativeResult<()> {
        self.wrote = self.wrote.wrapping_add(1);
        // A boundary at EOF still opens a final empty chunk.
        if self.chunk > 0 && self.wrote % self.chunk == 0 {
            *index = index.wrapping_add(1);
            self.initializeNextBfqFiles(*index)?;
        }
        Ok(())
    }

    fn close_codecs(&mut self) -> NativeResult<()> {
        self.codec1.close().map_err(codec_error)?;
        if self.paired_reads {
            self.codec2.close().map_err(codec_error)?;
        }
        Ok(())
    }
    fn initializeNextBfqFiles(&mut self, file_index: i32) -> NativeResult<()> {
        self.close_codecs()?;
        let path = Self::getOutputFile(&self.output_prefix, 1, file_index)?;
        self.codec1 = FinishOnClose::open(&path)?;
        if self.paired_reads {
            let path = Self::getOutputFile(&self.output_prefix, 2, file_index)?;
            self.codec2 = FinishOnClose::open(&path)?;
        }
        Ok(())
    }

    fn writeFastqRecord(
        &mut self,
        first_stream: bool,
        record: SAMRecord,
        suffix: &str,
        name_buffer: &mut String,
        no_adapter: bool,
    ) -> NativeResult<()> {
        let codec = if first_stream {
            &mut self.codec1
        } else {
            &mut self.codec2
        };
        // Strip the prefix after appending the suffix, including prefixes
        // which extend across the original name. Reuse storage within the pass.
        name_buffer.clear();
        let input_name = record
            .pending_bam_ascii_name()
            .or_else(|| record.getReadName())
            .unwrap_or("null");
        name_buffer.push_str(input_name);
        name_buffer.push_str(suffix);
        // The record is consumed here. Only the emitted name needs the
        // suffix, so leave the original BAM and its pending tags untouched.
        let name = self
            .name_prefix
            .as_deref()
            .and_then(|p| name_buffer.strip_prefix(p))
            .unwrap_or(name_buffer.as_str());
        // Keep the write order for errors: the name, and sometimes the length,
        // are already in the file when sequence encoding throws.
        codec.writeString(name, true, true).map_err(codec_error)?;
        // Ordinary short reads have one Phred byte and one ASCII byte per
        // base. Avoid constructing two Java strings only to undo the offset.
        // Keep the original path for sentinels, clipping and malformed input.
        if self.bases_to_write.is_none() {
            // This record is consumed by the writer. Decode ordinary short
            // BAM reads into reusable stack space, without allocating a
            // shared bases array. Keep getter order for all other records.
            let mut decoded = [0u8; 512];
            let pair = match record.pending_bam_bases_and_qualities(&mut decoded) {
                Some(pair) => Some(pair),
                None => {
                    let raw_scores = record.pending_bam_qualities();
                    if let Some(bases) = record.tryGetReadBases().map_err(record_error)?
                        && !bases.is_empty()
                        && bases.len() <= 512
                        && let Some(scores) = match raw_scores {
                            Some(q) => Some(q),
                            None => record.tryGetBaseQualities().map_err(record_error)?,
                        }
                        && bases.len() == scores.len()
                    {
                        Some((bases, scores))
                    } else {
                        None
                    }
                }
            };
            if let Some((bases, scores)) = pair {
                let mut buf = [0u8; 512];
                let dst = &mut buf[..bases.len()];
                if pack_standard_read(bases, scores, dst)
                    && (!self.clip_adapters
                        || no_adapter
                        || record.pending_bam_tags_absent(&BFQ_FILTER_KEYS[1..])
                        || record
                            .getIntegerAttribute(ReservedTagConstants::XT)
                            .map_err(|e| record_error(e.into()))?
                            .is_none())
                {
                    codec.writeInt(dst.len() as i32).map_err(codec_error)?;
                    return codec.writeBytes(dst).map_err(|e| codec_error(e).into());
                }
            }
        }
        let seqs = record.getReadString().map_err(record_error)?;
        let quals=record.getBaseQualityString().map_err(record_error)?
            .ok_or(r#"java.lang.NullPointerException: Cannot invoke "String.toCharArray()" because the return value of "htsjdk.samtools.SAMRecord.getBaseQualityString()" is null"#)?;
        let seq_len = seqs.encode_utf16().count() as i32;
        let mut retained = seq_len;
        if self.clip_adapters
            && let Some(trim) = record
                .getIntegerAttribute(ReservedTagConstants::XT)
                .map_err(|e| record_error(e.into()))?
        {
            let n = record.getReadLength();
            if n != seq_len {
                return Err(format!("java.lang.IllegalArgumentException: length of read and seqs differ. Found {n} and '{seq_len}.").into());
            }
            retained = seq_len.min(SEED_REGION_LENGTH.max(trim.wrapping_sub(1)));
        }
        let count = self.bases_to_write.unwrap_or(seq_len);
        codec.writeInt(count).map_err(codec_error)?;
        let encoded = Self::encodeSeqsAndQuals(&seqs, &quals, retained, count)?;
        codec.writeBytes(&encoded).map_err(codec_error)?;
        Ok(())
    }

    fn encodeSeqsAndQuals(
        seqs: &str,
        quals: &str,
        retained: i32,
        count: i32,
    ) -> NativeResult<Vec<u8>> {
        if count < 0 {
            return Err(format!("java.lang.NegativeArraySizeException: {count}").into());
        }
        if count >= i32::MAX - 1 {
            return Err("java.lang.OutOfMemoryError: Requested array size exceeds VM limit".into());
        }
        let mut encoded = Vec::new();
        encoded
            .try_reserve_exact(count as usize)
            .map_err(|_| "java.lang.OutOfMemoryError: Java heap space")?;
        let mut fixes = 0;
        let mut quality_units = quals.encode_utf16();
        for (i, base) in seqs
            .encode_utf16()
            .take(retained.min(count) as usize)
            .enumerate()
        {
            let q=quality_units.next().ok_or_else(||format!(
                "java.lang.ArrayIndexOutOfBoundsException: Index {i} out of bounds for length {}",quals.encode_utf16().count()
            ))?;
            let mut quality = (i32::from(q) - 33).min(63);
            let base = char::from_u32(u32::from(base)).unwrap_or(char::REPLACEMENT_CHARACTER);
            let bits = match base {
                'A' | 'a' => 0,
                'C' | 'c' => 1,
                'G' | 'g' => 2,
                'T' | 't' => 3,
                'N' | 'n' | '.' => {
                    quality = if i >= SEED_REGION_LENGTH as usize {
                        1
                    } else if fixes < MAX_SEED_REGION_NOCALL_FIXES {
                        fixes += 1;
                        1
                    } else {
                        0
                    };
                    0
                }
                _ => {
                    return Err(format!(
                        "picard.PicardException: Unknown base when writing bfq file: {base}"
                    )
                    .into());
                }
            };
            encoded.push(Self::encodeBaseAndQuality(bits, quality));
        }
        encoded.resize(count as usize, Self::encodeBaseAndQuality(0, 1));
        Ok(encoded)
    }
    fn encodeBaseAndQuality(base: i32, quality: i32) -> u8 {
        ((base << 6) | quality) as u8
    }

    fn countWritableRecords(&self) -> NativeResult<i32> {
        let mut factory = SamReaderFactory::makeDefault();
        factory
            .referenceSequenceNullable(self.reference_sequence.as_deref())
            .map_err(|e| java_error(e.className(), e.getMessage()))?;
        let mut reader = factory
            .open(&self.sam_file)
            .map_err(|e| java_error(e.className(), e.getMessage()))?;
        if !reader
            .getFileHeader()
            .is_some_and(|h| h.getSortOrder() == SortOrder::queryname)
        {
            return Err(format!(
                "picard.PicardException: Input file ({}) needs to be sorted by queryname.",
                absolute_file(&self.sam_file.to_string_lossy())?
            )
            .into());
        }
        let mut count = 0i32;
        {
            let mut it = PeekableIterator::fromCloseable(
                reader
                    .iterator()
                    .map_err(|e| java_error(e.className(), e.getMessage()))?,
            );
            if self.paired_reads {
                while let Some(first) = it.next() {
                    let first = first.map_err(|e| java_error(e.className(), e.getMessage()))?;
                    // PeekableIterator.next() returns null after the final read.
                    // The Java short-circuit operators govern which access fails.
                    let second = it
                        .next()
                        .transpose()
                        .map_err(|e| java_error(e.className(), e.getMessage()))?;
                    if first.getAttribute(ReservedTagConstants::XN).map_err(|e|record_error(e.into()))?.is_some()
                        && second.as_ref().ok_or(r#"java.lang.NullPointerException: Cannot invoke "htsjdk.samtools.SAMRecord.getAttribute(String)" because "second" is null"#)?
                        .getAttribute(ReservedTagConstants::XN).map_err(|e|record_error(e.into()))?.is_some(){
                        continue;
                    }
                    if !self.include_non_pf_reads && (first.getReadFailsVendorQualityCheckFlag() ||
                        second.as_ref().ok_or(r#"java.lang.NullPointerException: Cannot invoke "htsjdk.samtools.SAMRecord.getReadFailsVendorQualityCheckFlag()" because "second" is null"#)?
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
                )
                .map_err(|e| java_error(e.className(), e.getMessage()))?;
                while filtered.hasNext() {
                    filtered
                        .nextOrError()
                        .map_err(|e| java_error(e.className(), e.getMessage()))?;
                    count = count.wrapping_add(1);
                }
            }
            it.close();
        }
        reader
            .close()
            .map_err(|e| java_error(e.className(), e.getMessage()))?;
        Ok(count)
    }

    fn getOutputFile(output_prefix: &str, read: i32, index: i32) -> NativeResult<PathBuf> {
        let path = Path::new(&format!("{output_prefix}{index}.{read}.bfq")).to_owned();
        IOUtil::assertFileIsWritable(&path).map_err(file_error)?;
        Ok(path)
    }
}

// Invalid scores anywhere in the read must take the original error path,
// including scores for no-calls that would normally be overwritten.
fn pack_standard_read(bases: &[u8], scores: &[u8], dst: &mut [u8]) -> bool {
    const BITS: [u8; 256] = {
        let mut t = [255; 256];
        t[b'A' as usize] = 0;
        t[b'a' as usize] = 0;
        t[b'C' as usize] = 64;
        t[b'c' as usize] = 64;
        t[b'G' as usize] = 128;
        t[b'g' as usize] = 128;
        t[b'T' as usize] = 192;
        t[b't' as usize] = 192;
        t[b'N' as usize] = 1;
        t[b'n' as usize] = 1;
        t[b'.' as usize] = 1;
        t
    };
    debug_assert_eq!(bases.len(), scores.len());
    debug_assert_eq!(bases.len(), dst.len());

    // Validate the entire run before writing, so a miss follows the
    // original no-call handling and stops on the same invalid byte.
    let mut regular = true;
    for (&base, &score) in bases.iter().zip(scores) {
        regular &= ((base == b'A') | (base == b'C') | (base == b'G') | (base == b'T'))
            & (score <= 93);
    }
    if regular {
        for ((&base, &score), out) in bases.iter().zip(scores).zip(dst) {
            // ASCII bits 1 and 2 are 00, 01, 11, 10 for A, C, G, T.
            // Invert the lower bit when the high bit is set.
            let high = (base & 6) << 5;
            *out = (high ^ ((high & 128) >> 1)) | score.min(63);
        }
        return true;
    }
    let mut fixes = 0;
    for (i, ((&base, &score), out)) in bases.iter().zip(scores).zip(dst).enumerate() {
        if score > 93 {
            return false;
        }
        *out = match BITS[usize::from(base)] {
            255 => return false,
            1 if i >= SEED_REGION_LENGTH as usize => 1,
            1 if fixes < MAX_SEED_REGION_NOCALL_FIXES => {
                fixes += 1;
                1
            }
            1 => 0,
            bits => bits | score.min(63),
        };
    }
    true
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn packed_scores_match_java_string_path_including_no_calls() {
        for len in [1, 2, 3, 27, 28, 29, 93, 151, 512] {
            let alphabet = b"nN.ACGTacgt";
            let bases: Vec<_> = alphabet.iter().copied().cycle().take(len).collect();
            let mut dst = vec![0; len];
            for q in 0..=93 {
                let scores = vec![q; len];
                assert!(pack_standard_read(&bases, &scores, &mut dst));
                let qualities = char::from(q + 33).to_string().repeat(len);
                let text = std::str::from_utf8(&bases).unwrap();
                let expected =
                    SamToBfqWriter::encodeSeqsAndQuals(text, &qualities, len as i32, len as i32)
                        .unwrap();
                assert_eq!(dst, expected);
            }
        }
        for bad in [b'R', b'*', b'=', 0, 255] {
            assert!(!pack_standard_read(&[bad], &[20], &mut [0]));
        }
        for bad in [94, 128, 255] {
            assert!(!pack_standard_read(b"NNN", &[1, 2, bad], &mut [0; 3]));
        }
    }
}
