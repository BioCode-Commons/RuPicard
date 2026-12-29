//! Port of picard/sam/SamToFastq.java (owner: T04).
#![allow(non_snake_case)]
use super::sam_to_fastq_with_tags::SamToFastqWithTags;
use crate::helpers::paths::absolute_path;
use crate::{
    helpers::{
        bam_projection::Scan,
        exceptions,
        hts_records::AlignmentIo,
        lifecycle::err_println,
        progress::{RecordForms, progress_logger},
    },
    picard::cmdline::command_line_program::{NativeResult, OutputFiles, refuse_input},
};
use ruhtsjdk::htsjdk::samtools::{
    SAMReadGroupRecord, SAMRecord, SAMTagValue, SAMUtils, SamReader,
    fastq::{FastqEncoder, FastqRecord},
    util::{
        CustomGzipOutputStream, GzipPieces, GzipQueue, IOUtil, Md5CalculatingOutputStream,
        SequenceUtil, StringUtil, TrimmingUtil, parallelism,
    },
};
use rupicard_jdk::java::io::file::path_uri;
use std::{
    collections::HashMap,
    fs::File,
    io::{self, BufWriter, Write},
    ops::Range,
    path::{Path, PathBuf},
};

pub(super) fn writable(path: &Path) -> NativeResult<()> {
    IOUtil::assertFileIsWritable(path).map_err(Box::<dyn std::error::Error>::from)
}

// Picard has no finally around this loop. Dropping a buffered writer after an
// exception must release its descriptor without emitting its pending bytes or
// finishing a gzip member that the JVM would leave incomplete.
enum Stream {
    Plain(File),
    Gzip(Box<CustomGzipOutputStream<File>>),
    Pieces(Option<Box<GzipPieces<File>>>),
}
struct Output {
    stream: Stream,
    // A physical plain write must follow all preceding compressed writes.
    before_plain: Option<GzipQueue<File>>,
    digest: Option<Md5CalculatingOutputStream<io::Sink>>,
}
impl Write for Output {
    fn write(&mut self, b: &[u8]) -> io::Result<usize> {
        let n = match &mut self.stream {
            Stream::Plain(x) => {
                if let Some(q) = &self.before_plain {
                    q.drain();
                }
                x.write(b)?
            }
            Stream::Gzip(x) => Write::write(x, b)?,
            Stream::Pieces(x) => x.as_mut().expect("open member").write(b)?,
        };
        if let Some(x) = &mut self.digest {
            x.write(&b[..n])?;
        }
        Ok(n)
    }
    fn flush(&mut self) -> io::Result<()> {
        match &mut self.stream {
            Stream::Plain(x) => x.flush(),
            Stream::Gzip(x) => x.flush(),
            Stream::Pieces(x) => x.as_mut().expect("open member").flush(),
        }
    }
}
pub(super) struct Writer {
    path: PathBuf,
    out: Option<BufWriter<Output>>,
    failed: bool,
    scratch: Scratch,
}
#[derive(Default)]
struct Scratch {
    read_name: String,
    reversed: Vec<u8>,
    qualities: Vec<u8>,
}
impl Drop for Writer {
    fn drop(&mut self) {
        if let Some(out) = self.out.take() {
            let (output, _) = out.into_parts();
            if let Stream::Gzip(mut gzip) = output.stream {
                gzip.abort();
            }
        }
    }
}
impl Writer {
    fn open(path: &Path, md5: bool, queue: Option<&GzipQueue<File>>) -> NativeResult<Self> {
        let failure = |cause: Box<dyn std::error::Error>| {
            let uri = path_uri(path).unwrap_or_else(|_| path.display().to_string());
            let text = format!("Error opening file for writing: {uri}");
            exceptions::caused(
                exceptions::error("htsjdk.samtools.SAMException", text),
                cause,
            )
        };
        let file = File::create(path)
            .map_err(|e| failure(exceptions::nio_file(&path.to_string_lossy(), &e).into()))?;
        let stream = if !IOUtil::hasGzipFileExtension(path) {
            Stream::Plain(file)
        } else if let Some(q) = queue {
            Stream::Pieces(Some(Box::new(q.open(file).map_err(|e| failure(e.into()))?)))
        } else {
            let gzip = CustomGzipOutputStream::withBufferSize(
                file,
                128 * 1024,
                IOUtil::getCompressionLevel(),
            )
            .map_err(|e| failure(e.into()))?;
            Stream::Gzip(Box::new(gzip))
        };
        let digest = md5.then(|| {
            Md5CalculatingOutputStream::new(
                io::sink(),
                Some(Path::new(&format!("{}.md5", path.display()))),
            )
        });
        Ok(Self {
            path: absolute_path(path),
            out: Some(BufWriter::with_capacity(
                128 * 1024,
                Output {
                    stream,
                    digest,
                    before_plain: queue.cloned(),
                },
            )),
            failed: false,
            scratch: Scratch::default(),
        })
    }
    pub(super) fn write(&mut self, r: &FastqRecord) {
        if let Some(out) = &mut self.out {
            self.failed |= FastqEncoder::write(out, r)
                .and_then(|w| w.write_all(b"\n"))
                .is_err();
        }
    }
    // Main ASCII reads have explicit write boundaries. For tags keep
    // FastqEncoder's formatting calls, even if a buffer fills between
    // the newline and the quality header.
    pub(super) fn fields(&mut self, title: &[u8], seq: &[u8], qual: Option<&[u8]>) {
        if let Some(out) = &mut self.out {
            // A short ASCII tag needs one tilde per byte. Only bypass the
            // formatter when none of its writes can reach the sink.
            const TILDES: [u8; 128] = [b'~'; 128];
            let qual = qual.or_else(|| {
                (seq.len() <= TILDES.len()
                    && seq.is_ascii()
                    && title.len() + 2 * seq.len() + 6 <= out.capacity() - out.buffer().len())
                .then(|| &TILDES[..seq.len()])
            });
            self.failed |= write_projected(out, title, seq, qual).is_err();
        }
    }
    // Equivalence: EQP-ASCII-FASTQ
    fn write_ascii(
        &mut self,
        read: &SAMRecord,
        mate: Option<i32>,
        reverse: bool,
        trim: i32,
        max_bases: Option<i32>,
        quality: Option<i32>,
    ) -> NativeResult<bool> {
        self.scratch.format_ascii(
            read,
            mate,
            reverse,
            trim,
            max_bases,
            quality,
            |title, seq, qual| {
                if let Some(out) = &mut self.out {
                    self.failed |= write_fields(out, title, seq, qual).is_err();
                }
            },
        )
    }
    // Equivalence: EQP-FASTQ-PIECES
    fn prepare_close(&mut self) {
        let Some(out) = self.out.take() else { return };
        if !matches!(out.get_ref().stream, Stream::Pieces(Some(_))) {
            self.out = Some(out);
            return;
        }
        // A flush could issue physical writes before preceding files close.
        // Pass the final buffer to the compressor and digest without flushing.
        let (mut output, buffer) = out.into_parts();
        let buffer = buffer.expect("writer did not panic");
        if let Stream::Pieces(Some(gzip)) = &mut output.stream {
            self.failed |= gzip.prepare_close(&buffer).is_err();
            if let Some(digest) = &mut output.digest {
                self.failed |= digest.write(&buffer).is_err();
            }
        }
        self.out = Some(BufWriter::with_capacity(0, output));
    }
    fn close(&mut self) -> NativeResult<()> {
        let Some(out) = self.out.as_mut() else {
            return Ok(());
        };
        self.failed |= out.flush().is_err();
        if self.failed {
            return Err(exceptions::error(
                "htsjdk.samtools.SAMException",
                format!("Error in writing fastq file {}", self.path.display()),
            )
            .into());
        }
        let output = out.get_mut();
        if let Stream::Gzip(gz) = &mut output.stream {
            gz.close()?;
        } else if let Stream::Pieces(gz) = &mut output.stream {
            gz.take().expect("open member").close()?;
        }
        if let Some(digest) = &mut output.digest {
            digest.close()?;
        }
        self.out = None;
        Ok(())
    }
}
impl Scratch {
    // Equivalence: EQP-ASCII-FASTQ
    // The standard record has an empty quality header. Preserve the
    // encoder's line boundaries and deferred I/O failure handling, without
    // allocating a FastqRecord or copying its four strings.
    #[allow(clippy::too_many_arguments)]
    fn format_ascii(
        &mut self,
        read: &SAMRecord,
        mate: Option<i32>,
        reverse: bool,
        trim: i32,
        max_bases: Option<i32>,
        quality: Option<i32>,
        emit: impl FnOnce(&[u8], &[u8], &[u8]),
    ) -> NativeResult<bool> {
        let Some(bases) = read.tryGetReadBases()? else {
            return Ok(false);
        };
        if bases.is_empty() || !bases.is_ascii() {
            return Ok(false);
        }
        let Some(raw) = read.tryGetBaseQualities()? else {
            return Ok(false);
        };
        // Exceptional qualities use getBaseQualityString to preserve the
        // first invalid score and the Java exception class.
        if raw.iter().copied().max().is_none_or(|q| q > 93) {
            return Ok(false);
        }
        let name = read.tryGetReadName()?.unwrap_or_default();
        let title = match mate {
            None => name,
            Some(n @ (1 | 2)) => {
                self.read_name.clear();
                self.read_name.push_str(name);
                self.read_name.push_str(if n == 1 { "/1" } else { "/2" });
                self.read_name.as_str()
            }
            _ => return Ok(false),
        };
        let start = trim as usize;
        if bases.len() != raw.len()
            || start > raw.len()
            || max_bases.is_some_and(|n| n < 0)
            || raw.len() > i32::MAX as usize
        {
            return Ok(false);
        }
        let mut length = raw.len() - start;
        self.qualities.clear();
        if let Some(q) = quality {
            // Work on the original numeric scores, in output order. There
            // is no need to create and then decode an intermediate string.
            let scores = if reverse {
                self.qualities.extend(raw[..length].iter().rev().copied());
                &self.qualities[..]
            } else {
                &raw[start..]
            };
            length = length.min(TrimmingUtil::findQualityTrimPoint(scores, q).max(1) as usize);
        }
        if let Some(max) = max_bases {
            length = length.min(max as usize);
        }
        let seq = if reverse {
            // Clip in the output coordinate system, then reverse just the
            // retained interval. This also handles an empty retained slice.
            let end = raw.len() - start;
            let range = end - length..end;
            self.reversed.clear();
            self.reversed.extend_from_slice(&bases[range.clone()]);
            SequenceUtil::reverseComplementInPlace(&mut self.reversed);
            if quality.is_some() {
                self.qualities.truncate(length);
                for q in &mut self.qualities {
                    *q += 33;
                }
            } else {
                self.qualities
                    .extend(raw[range].iter().rev().map(|&q| q + 33));
            }
            self.reversed.as_slice()
        } else {
            let range = start..start + length;
            self.qualities
                .extend(raw[range.clone()].iter().map(|&q| q + 33));
            &bases[range]
        };
        emit(title.as_bytes(), seq, &self.qualities);
        Ok(true)
    }
}

fn write_projected(
    out: &mut impl Write,
    title: &[u8],
    seq: &[u8],
    qual: Option<&[u8]>,
) -> io::Result<()> {
    if let Some(q) = qual {
        return write_fields(out, title, seq, q);
    }
    let title = std::str::from_utf8(title).expect("copied name");
    let seq = std::str::from_utf8(seq).expect("copied tag");
    let quality = "~".repeat(seq.encode_utf16().count());
    FastqEncoder::write(
        out,
        &FastqRecord::new(Some(title), Some(seq), Some(""), Some(&quality)),
    )?
    .write_all(b"\n")
}

fn write_fields(out: &mut impl Write, title: &[u8], seq: &[u8], qual: &[u8]) -> io::Result<()> {
    out.write_all(b"@")?;
    out.write_all(title)?;
    out.write_all(b"\n")?;
    out.write_all(seq)?;
    out.write_all(b"\n")?;
    out.write_all(b"+")?;
    out.write_all(b"\n")?;
    out.write_all(qual)?;
    out.write_all(b"\n")
}

#[derive(Default)]
pub(super) struct Factory {
    pub(super) input: PathBuf,
    /// With a list no file is opened: it takes the names instead.
    pub(super) names: Option<Vec<PathBuf>>,
    pub(super) md5: bool,
    pub(super) writers: Vec<Writer>,
    files: OutputFiles,
    queue: Option<GzipQueue<File>>,
    asynchronous: bool,
    #[cfg(test)]
    queued: usize,
    #[cfg(test)]
    tag_records: usize,
}
impl Factory {
    pub(super) fn open(&mut self, p: &Path) -> NativeResult<usize> {
        if let Some(names) = &mut self.names {
            names.push(p.to_owned());
            return Ok(0);
        }
        // A file for second reads gets its name when the first pair is met.
        refuse_input([&self.input], p)?;
        self.files.add(p);
        self.drain();
        self.asynchronous = self.asynchronous && (!p.exists() || p.is_file());
        let id = self.writers.len();
        self.writers
            .push(Writer::open(p, self.md5, self.queue.as_ref())?);
        Ok(id)
    }

    fn drain(&self) {
        if let Some(queue) = &self.queue {
            queue.drain();
        }
    }
    fn fields(&mut self, id: usize, title: &[u8], seq: &[u8], qual: Option<&[u8]>) {
        #[cfg(test)]
        {
            self.queued += 1;
        }
        self.writers[id].fields(title, seq, qual);
    }

    // Equivalence: EQP-FASTQ-PIECES
    // Compress several short streams or suffixes concurrently. Only close
    // writes their results, in the original order, stopping on the first error.
    fn close(&mut self, order: &[usize]) -> NativeResult<()> {
        let ahead = if self.queue.is_some() && order.len() > 1 && parallelism::threads() > 1 {
            2 * parallelism::threads()
        } else {
            0
        };
        let mut prepare = order.iter();
        for &id in prepare.by_ref().take(ahead) {
            self.writers[id].prepare_close();
        }
        for &id in order {
            self.writers[id].close()?;
            if ahead != 0
                && let Some(&next) = prepare.next()
            {
                self.writers[next].prepare_close();
            }
        }
        Ok(())
    }
}
enum Second {
    Eager(Option<usize>),
    Lazy(usize),
    Initialized(Option<usize>),
}
struct FastqWriters {
    first: usize,
    second: Second,
    unpaired: usize,
}
impl FastqWriters {
    fn new_lazy(first: usize, second: Second, unpaired: usize) -> Self {
        Self {
            first,
            second,
            unpaired,
        }
    }
    fn new(first: usize, second: Option<usize>, unpaired: usize) -> Self {
        Self::new_lazy(first, Second::Eager(second), unpaired)
    }
    fn getFirstOfPair(&self) -> usize {
        self.first
    }
    fn getSecondOfPair(
        &mut self,
        cmd: &SamToFastq<'_>,
        groups: &[SAMReadGroupRecord],
        factory: &mut Factory,
    ) -> NativeResult<Option<usize>> {
        let id = match self.second {
            Second::Eager(id) | Second::Initialized(id) => id,
            Second::Lazy(_) if cmd.INTERLEAVE => Some(self.first),
            Second::Lazy(i) => Some(factory.open(&cmd.makeReadGroupFile(&groups[i], "_2")?)?),
        };
        self.second = Second::Initialized(id);
        Ok(id)
    }
    fn getUnpaired(&self) -> usize {
        self.unpaired
    }
    fn closeAll(&self, order: &mut Vec<usize>) {
        order.push(self.first);
        if self.unpaired != self.first {
            order.push(self.unpaired);
        }
        if let Second::Initialized(Some(i)) = self.second
            && i != self.first
            && i != self.unpaired
        {
            order.push(i);
        }
    }
}
// Equivalence: EQP-FASTQ-MATES
/// The first unmatched read already owns its checked name. For adjacent
/// pairs the map stays empty, with no second copy of the name or hashing.
#[derive(Default)]
struct PendingMates {
    first: Option<SAMRecord>,
    others: HashMap<String, SAMRecord>,
}

#[expect(
    clippy::disallowed_methods,
    reason = "`tryGetReadName` has read the name of each record before it comes here"
)]
impl PendingMates {
    fn remove(&mut self, name: &str) -> Option<SAMRecord> {
        self.first
            .take_if(|r| r.getReadName().unwrap_or_default() == name)
            .or_else(|| self.others.remove(name))
    }

    /// Only after a miss for this name.
    fn insert(&mut self, record: SAMRecord) {
        if self.first.is_none() {
            self.first = Some(record);
        } else {
            let name = record.getReadName().unwrap_or_default();
            self.others.insert(name.to_owned(), record);
        }
    }

    fn len(&self) -> usize {
        usize::from(self.first.is_some()) + self.others.len()
    }
}

fn missing_writer(get: &str) -> rupicard_jdk::java::lang::throwable::JavaException {
    exceptions::error(
        "java.lang.NullPointerException",
        format!(
            "Cannot invoke \"picard.sam.SamToFastq$FastqWriters.{get}()\" because \"fq\" is null"
        ),
    )
}

struct Options {
    tag: Option<String>,
    include_secondary: bool,
    include_failed: bool,
    groups: Option<HashMap<String, usize>>,
    reverse: bool,
    trim: [i32; 2],
    max: [Option<i32>; 2],
    quality: Option<i32>,
}
// The additional record is used only after both main records. Its
// failure belongs there too, and is never raised for an unmatched mate.
type Tag = Result<usize, rupicard_jdk::java::lang::throwable::ThrowableRef>;
struct Projected {
    tag: Tag,
    flags: i32,
    start: i32,
    keep: bool,
    group: Option<usize>,
    name: Range<usize>,
    chrom: Range<usize>,
    fields: Range<usize>,
    title: usize,
    full: Option<Box<SAMRecord>>,
}
struct Prepared {
    tag: Tag,
    flags: i32,
    title: usize,
    full: Option<Box<SAMRecord>>,
    data: Vec<u8>,
}
impl Prepared {
    fn name(&self) -> &[u8] {
        match &self.full {
            Some(_) => &self.data, // Only the checked name was copied for a full record.
            None => &self.data[..self.title - 2],
        }
    }
}
impl Options {
    // Equivalence: EQP-FASTQ-PIPELINE
    fn project(
        &self,
        r: &SAMRecord,
        bytes: &mut Vec<u8>,
        scratch: &mut Scratch,
    ) -> Result<Projected, ruhtsjdk::htsjdk::samtools::SAMRecordError> {
        let keep = !(r.isSecondaryOrSupplementary() && !self.include_secondary
            || r.getReadFailsVendorQualityCheckFlag() && !self.include_failed);
        let group = if keep {
            let rg = r.getReadGroup()?;
            match &self.groups {
                None => Some(0),
                Some(groups) => rg
                    .and_then(|g| g.getReadGroupId())
                    .and_then(|id| groups.get(id))
                    .copied(),
            }
        } else {
            None
        };
        let chrom = bytes.len();
        bytes.extend_from_slice(r.getReferenceName().as_bytes());
        let begin = bytes.len();
        let flags = r.getFlags();
        // An unpaired record checks its destination, bases and qualities
        // before its name. On a bad name leave all of that to writeRecord.
        let unpaired = keep && flags & 1 == 0;
        let name = if unpaired {
            // An error disables projection. writeRecord will check at the original point.
            r.tryGetReadName().ok().flatten()
        } else {
            r.tryGetReadName()?
        };
        let can_format = !unpaired || (group.is_some() && name.is_some());
        let name = name.unwrap_or_default();
        let mate = if flags & 1 == 0 {
            None
        } else if flags & 64 != 0 {
            Some(1)
        } else {
            Some(2)
        };
        let i = usize::from(mate == Some(2));
        let mut title = 0;
        // A later record can have *both* mate bits. A stored first can
        // then be written as second. Keep the full row if its trimming
        // depends on the end. Otherwise only the suffix can change.
        let interchangeable = self.trim[0] == self.trim[1] && self.max[0] == self.max[1];
        let ordinary = keep
            && can_format
            && (mate != Some(1) || interchangeable)
            && (flags & 1 == 0 || matches!(flags & 192, 64 | 128))
            // Bases and qualities report the same bounds error on each
            // access. Replay that error only when this end is actually
            // emitted. No tag getter belongs in this fallback condition.
            && scratch
                .format_ascii(
                    r,
                    mate,
                    self.reverse && r.getReadNegativeStrandFlag(),
                    self.trim[i],
                    self.max[i],
                    self.quality,
                    |n, b, q| {
                        title = n.len();
                        bytes.extend_from_slice(n);
                        bytes.extend_from_slice(b);
                        bytes.extend_from_slice(q)
                    },
                )
                .unwrap_or(false);
        if !ordinary {
            bytes.extend_from_slice(name.as_bytes())
        }
        let tag = if ordinary && let Some(tag) = &self.tag {
            match SamToFastqWithTags::assertTagExists(r, tag) {
                Ok(value) => {
                    bytes.extend_from_slice(value.as_bytes());
                    Ok(value.len())
                }
                Err(e) => Err(exceptions::of(&*e)),
            }
        } else {
            Ok(0)
        };
        Ok(Projected {
            tag,
            flags,
            start: r.getAlignmentStart(),
            keep,
            group,
            name: begin..begin + name.len(),
            chrom: chrom..begin,
            fields: begin..bytes.len(),
            title,
            full: (keep && !ordinary).then(|| Box::new(r.clone())),
        })
    }
}

struct Routing<'a> {
    groups: &'a [SAMReadGroupRecord],
    by_id: HashMap<String, usize>,
    factory: Factory,
    main: Vec<FastqWriters>,
    extra: Vec<Vec<usize>>,
    mates: PendingMates,
}
pub struct SamToFastq<'a> {
    pub FASTQ: Option<&'a str>,
    pub SECOND_END_FASTQ: Option<&'a str>,
    pub UNPAIRED_FASTQ: Option<&'a str>,
    pub OUTPUT_PER_RG: bool,
    pub COMPRESS_OUTPUTS_PER_RG: Option<bool>,
    pub RG_TAG: Option<&'a str>,
    pub OUTPUT_DIR: Option<&'a str>,
    pub RE_REVERSE: bool,
    pub INTERLEAVE: bool,
    pub INCLUDE_NON_PF_READS: bool,
    pub CLIPPING_ATTRIBUTE: Option<&'a str>,
    pub CLIPPING_ACTION: Option<&'a str>,
    pub CLIPPING_MIN_LENGTH: i32,
    pub READ1_TRIM: i32,
    pub READ2_TRIM: i32,
    pub READ1_MAX_BASES_TO_WRITE: Option<i32>,
    pub READ2_MAX_BASES_TO_WRITE: Option<i32>,
    pub QUALITY: Option<i32>,
    pub INCLUDE_NON_PRIMARY_ALIGNMENTS: bool,
    pub tags: Option<SamToFastqWithTags<'a>>,
}
impl Default for SamToFastq<'_> {
    fn default() -> Self {
        Self {
            FASTQ: None,
            SECOND_END_FASTQ: None,
            UNPAIRED_FASTQ: None,
            OUTPUT_PER_RG: false,
            COMPRESS_OUTPUTS_PER_RG: Some(false),
            RG_TAG: Some("PU"),
            OUTPUT_DIR: None,
            RE_REVERSE: true,
            INTERLEAVE: false,
            INCLUDE_NON_PF_READS: false,
            CLIPPING_ATTRIBUTE: None,
            CLIPPING_ACTION: None,
            CLIPPING_MIN_LENGTH: 0,
            READ1_TRIM: 0,
            READ2_TRIM: 0,
            READ1_MAX_BASES_TO_WRITE: None,
            READ2_MAX_BASES_TO_WRITE: None,
            QUALITY: None,
            INCLUDE_NON_PRIMARY_ALIGNMENTS: false,
            tags: None,
        }
    }
}
impl SamToFastq<'_> {
    pub fn doWork(&mut self, input: &str, io: &AlignmentIo) -> NativeResult<i32> {
        IOUtil::assertFileIsReadable(input)?;
        let mut reader = io.reader(input)?;
        let header = reader.getSharedFileHeader().ok_or("Missing SAM header")?;
        let groups = header.getReadGroups();
        let mut factory = Factory {
            input: input.into(),
            asynchronous: parallelism::threads() > 1 && Path::new(input).is_file(),
            md5: io.md5,
            ..Default::default()
        };
        self.initializeAdditionalWriters();
        // Nothing is written if one of the files is the input. Picard's own errors come below, when
        // it has opened the files before them.
        let mut plan = Factory {
            names: Some(Vec::new()),
            ..Default::default()
        };
        let planned = self
            .generateWriters(groups, &mut plan)
            .and_then(|_| self.generateAdditionalWriters(groups, &mut plan));
        let mut paths = plan.names.expect("planning only");
        for output in &paths {
            refuse_input([input], output)?;
        }
        // The second read-group file is opened lazily. Inspect its name
        // without checking writability or reporting a speculative error.
        if self.OUTPUT_PER_RG && !self.INTERLEAVE && planned.is_ok() {
            for group in groups {
                paths.push(self.group_path(group, "_2")?);
            }
        }
        if planned.is_ok()
            && paths.iter().any(IOUtil::hasGzipFileExtension)
            && paths.iter().all(|p| !p.exists() || p.is_file())
            && !OutputFiles::would_share(&paths)
        {
            factory.queue = Some(GzipQueue::new(IOUtil::getCompressionLevel())?);
        }
        let main = self.generateWriters(groups, &mut factory)?;
        let extra = self.generateAdditionalWriters(groups, &mut factory)?;
        if main.is_empty() {
            let hint = if self.OUTPUT_PER_RG {
                ", consider not using the OUTPUT_PER_RG option"
            } else {
                ""
            };
            return Err(exceptions::error(
                "picard.PicardException",
                format!("{input} does not contain Read Groups{hint}"),
            )
            .into());
        }
        let by_id = groups
            .iter()
            .enumerate()
            .filter_map(|(i, g)| g.getReadGroupId().map(|v| (v.to_owned(), i)))
            .collect();
        let mut routes = Routing {
            groups,
            by_id,
            factory,
            main,
            extra,
            mates: PendingMates::default(),
        };
        let mut progress = progress_logger("SamToFastq", 1_000_000, "Processed", "records");
        let mut iter = reader.iterator()?;
        let batched = routes.factory.asynchronous
            && iter.is_bam()
            && io.policy != "LENIENT"
            && self.CLIPPING_ATTRIBUTE.is_none()
            && self
                .tags
                .as_ref()
                .is_none_or(|t| t.single_sequence().is_some());
        let pending = if batched {
            let result = self.convert(iter, &mut routes, &mut progress);
            // Also on an input error, issue every call that preceded it,
            // without flushing or closing the files.
            routes.factory.drain();
            result?
        } else {
            let result = iter.try_for_each(|row| -> NativeResult<()> {
                progress.addAndRecord(row?, |record| self.handleRecord(record, &mut routes))?;
                Ok(())
            });
            drop(iter);
            routes.factory.drain();
            result?;
            routes.mates.len()
        };
        reader.close()?;
        let mut order = Vec::with_capacity(routes.factory.writers.len());
        for w in &routes.main {
            w.closeAll(&mut order);
        }
        order.extend(routes.extra.iter().flatten().copied());
        routes.factory.close(&order)?;
        if pending != 0 {
            let msg = format!(
                "SAM validation error: ERROR::MATE_NOT_FOUND:Found {pending} unpaired mates"
            );
            match io.policy.as_str() {
                "STRICT" => {
                    return Err(exceptions::error(
                        "htsjdk.samtools.SAMFormatException",
                        msg.to_string(),
                    )
                    .into());
                }
                "LENIENT" => err_println!("Ignoring {msg}"),
                _ => {}
            }
        }
        Ok(0)
    }
    // Equivalence: EQP-FASTQ-PIPELINE
    fn convert(
        &self,
        iter: ruhtsjdk::htsjdk::samtools::SamReadIterator<'_>,
        routes: &mut Routing<'_>,
        progress: &mut ruhtsjdk::htsjdk::samtools::util::ProgressLogger,
    ) -> NativeResult<usize> {
        let options = Options {
            tag: self
                .tags
                .as_ref()
                .and_then(|t| t.single_sequence())
                .map(str::to_owned),
            include_secondary: self.INCLUDE_NON_PRIMARY_ALIGNMENTS,
            include_failed: self.INCLUDE_NON_PF_READS,
            groups: self.OUTPUT_PER_RG.then(|| routes.by_id.clone()),
            reverse: self.RE_REVERSE,
            trim: [self.READ1_TRIM, self.READ2_TRIM],
            max: [self.READ1_MAX_BASES_TO_WRITE, self.READ2_MAX_BASES_TO_WRITE],
            quality: self.QUALITY,
        };
        let mut scan = Scan::with_scratch(iter, move |r, bytes, scratch| {
            options.project(r, bytes, scratch)
        });
        let mut pending = HashMap::<String, Prepared>::new();
        let mut first = None::<Prepared>;
        let mut spare = Vec::new();
        while let Some((row, bytes)) = scan.next()? {
            let row = row?;
            let text =
                |range: Range<usize>| std::str::from_utf8(&bytes[range]).expect("copied str");
            let name = text(row.name);
            if row.keep {
                let data = &bytes[row.fields];
                let read = Prepared {
                    tag: row.tag,
                    flags: row.flags,
                    title: row.title,
                    full: row.full,
                    data: Vec::new(),
                };

                if read.flags & 1 == 0 {
                    let id = routes.main[row.group.ok_or_else(|| missing_writer("getUnpaired"))?]
                        .getUnpaired();
                    self.emit(&read, data, None, id, &mut routes.factory)?;
                    self.emit_tag(&read, data, None, row.group, routes)?;
                } else if let Some(mut prev) = first
                    .take_if(|p| p.name() == name.as_bytes())
                    .or_else(|| pending.remove(name))
                {
                    if !(prev.flags & 64 != 0 && read.flags & 128 != 0
                        || read.flags & 64 != 0 && prev.flags & 128 != 0)
                    {
                        return Err(exceptions::picard_error(format!(
                            "Illegal mate state: {name}"
                        ))
                        .into());
                    }
                    if read.flags & 64 != 0 && prev.flags & 64 != 0 && prev.full.is_none() {
                        prev.data[prev.title - 1] = b'2';
                    }
                    let (a, b) = if read.flags & 64 != 0 {
                        ((&read, data), (&prev, prev.data.as_slice()))
                    } else {
                        ((&prev, prev.data.as_slice()), (&read, data))
                    };
                    let w = &mut routes.main
                        [row.group.ok_or_else(|| missing_writer("getFirstOfPair"))?];
                    self.emit(a.0, a.1, Some(1), w.getFirstOfPair(), &mut routes.factory)?;
                    let id = w
                        .getSecondOfPair(self, routes.groups, &mut routes.factory)?
                        .ok_or_else(|| {
                            exceptions::picard_error(
                                "Input contains paired reads but no SECOND_END_FASTQ specified.",
                            )
                        })?;
                    self.emit(b.0, b.1, Some(2), id, &mut routes.factory)?;
                    self.emit_tag(a.0, a.1, Some(1), row.group, routes)?;
                    self.emit_tag(b.0, b.1, Some(2), row.group, routes)?;
                    spare = prev.data;
                    spare.clear();
                } else {
                    spare.extend_from_slice(data);
                    let read = Prepared {
                        data: std::mem::take(&mut spare),
                        ..read
                    };
                    if first.is_none() {
                        first = Some(read)
                    } else {
                        pending.insert(name.to_owned(), read);
                    }
                }
            }
            let chrom = text(row.chrom);
            let mapped = chrom != "*";
            progress.recordNamed(
                mapped.then_some(chrom),
                if mapped { row.start } else { 0 },
                Some(name),
            );
        }
        Ok(pending.len() + usize::from(first.is_some()))
    }

    fn emit(
        &self,
        read: &Prepared,
        bytes: &[u8],
        mate: Option<i32>,
        id: usize,
        factory: &mut Factory,
    ) -> NativeResult<()> {
        if let Some(r) = &read.full {
            let (trim, max) = if mate == Some(2) {
                (self.READ2_TRIM, self.READ2_MAX_BASES_TO_WRITE)
            } else {
                (self.READ1_TRIM, self.READ1_MAX_BASES_TO_WRITE)
            };
            self.writeRecord(r, mate, &mut factory.writers[id], trim, max)?;
        } else {
            let main = bytes.len() - read.tag.as_ref().copied().unwrap_or_default();
            let (name, body) = bytes[..main].split_at(read.title);
            let (seq, qual) = body.split_at(body.len() / 2);
            factory.fields(id, name, seq, Some(qual));
        }
        Ok(())
    }
    fn emit_tag(
        &self,
        read: &Prepared,
        bytes: &[u8],
        mate: Option<i32>,
        group: Option<usize>,
        routes: &mut Routing<'_>,
    ) -> NativeResult<()> {
        let Some(tags) = &self.tags else {
            return Ok(());
        };
        let writers = group.and_then(|i| routes.extra.get(i)).map(Vec::as_slice);
        if let Some(r) = &read.full {
            return tags.writeTagRecords(r, mate, writers, &mut routes.factory);
        }
        #[cfg(test)]
        {
            routes.factory.tag_records += 1;
        }
        let len = *read.tag.as_ref().map_err(Clone::clone)?;
        let seq = &bytes[bytes.len() - len..];
        let id = writers.ok_or_else(|| exceptions::null("missing tagWriters"))?[0];
        routes.factory.fields(id, &bytes[..read.title], seq, None);
        Ok(())
    }
    fn generateWriters(
        &self,
        groups: &[SAMReadGroupRecord],
        factory: &mut Factory,
    ) -> NativeResult<Vec<FastqWriters>> {
        if !self.OUTPUT_PER_RG {
            let path = Path::new(self.FASTQ.ok_or_else(|| {
                exceptions::error(
                    "java.lang.IllegalArgumentException",
                    "Cannot check readability of null file.",
                )
            })?);
            writable(path)?;
            let first = factory.open(path)?;
            let second = if self.INTERLEAVE {
                Some(first)
            } else if let Some(file) = self.SECOND_END_FASTQ {
                writable(Path::new(file))?;
                Some(factory.open(Path::new(file))?)
            } else {
                None
            };
            let unpaired = if let Some(file) = self.UNPAIRED_FASTQ {
                factory.open(Path::new(file))?
            } else {
                first
            };
            return Ok(vec![FastqWriters::new(first, second, unpaired)]);
        }
        groups
            .iter()
            .enumerate()
            .map(|(i, g)| {
                let first = factory.open(&self.makeReadGroupFile(g, "_1")?)?;
                Ok(FastqWriters::new_lazy(first, Second::Lazy(i), first))
            })
            .collect()
    }
    fn initializeAdditionalWriters(&mut self) {
        if let Some(t) = &mut self.tags {
            t.initializeAdditionalWriters();
        }
    }
    fn generateAdditionalWriters(
        &self,
        groups: &[SAMReadGroupRecord],
        factory: &mut Factory,
    ) -> NativeResult<Vec<Vec<usize>>> {
        match &self.tags {
            Some(t) => t.generateAdditionalWriters(self, groups, factory),
            None => Ok(Vec::new()),
        }
    }
    // Equivalence: EQP-FASTQ-MATES
    fn handleRecord(&self, r: SAMRecord, route: &mut Routing<'_>) -> NativeResult<()> {
        if (r.isSecondaryOrSupplementary() && !self.INCLUDE_NON_PRIMARY_ALIGNMENTS)
            || (r.getReadFailsVendorQualityCheckFlag() && !self.INCLUDE_NON_PF_READS)
        {
            return Ok(());
        }
        let rg = r.getReadGroup()?;
        let idx = if self.OUTPUT_PER_RG {
            rg.and_then(|g| g.getReadGroupId())
                .and_then(|id| route.by_id.get(id))
                .copied()
        } else {
            Some(0)
        };
        if r.getReadPairedFlag() {
            let name = r.tryGetReadName()?.unwrap_or_default();
            let Some(prev) = route.mates.remove(name) else {
                self.handleAdditionalRecords(&r, route, idx, None)?;
                route.mates.insert(r);
                return Ok(());
            };
            Self::assertPairedMates(&prev, &r)?;
            let (a, b) = if r.getFirstOfPairFlag()? {
                (&r, &prev)
            } else {
                (&prev, &r)
            };
            let w = &mut route.main[idx.ok_or_else(|| missing_writer("getFirstOfPair"))?];
            self.writeRecord(
                a,
                Some(1),
                &mut route.factory.writers[w.getFirstOfPair()],
                self.READ1_TRIM,
                self.READ1_MAX_BASES_TO_WRITE,
            )?;
            let second = w
                .getSecondOfPair(self, route.groups, &mut route.factory)?
                .ok_or_else(|| {
                    exceptions::error(
                        "picard.PicardException",
                        "Input contains paired reads but no SECOND_END_FASTQ specified.",
                    )
                })?;
            self.writeRecord(
                b,
                Some(2),
                &mut route.factory.writers[second],
                self.READ2_TRIM,
                self.READ2_MAX_BASES_TO_WRITE,
            )?;
            self.handleAdditionalRecords(&r, route, idx, Some((a, b)))?;
        } else {
            let w = route.main[idx.ok_or_else(|| missing_writer("getUnpaired"))?].getUnpaired();
            self.writeRecord(
                &r,
                None,
                &mut route.factory.writers[w],
                self.READ1_TRIM,
                self.READ1_MAX_BASES_TO_WRITE,
            )?;
            self.handleAdditionalRecords(&r, route, idx, None)?;
        }
        Ok(())
    }
    fn handleAdditionalRecords(
        &self,
        r: &SAMRecord,
        route: &mut Routing<'_>,
        idx: Option<usize>,
        pair: Option<(&SAMRecord, &SAMRecord)>,
    ) -> NativeResult<()> {
        if let Some(t) = &self.tags {
            t.handleAdditionalRecords(
                r,
                idx.and_then(|i| route.extra.get(i)).map(Vec::as_slice),
                pair,
                &mut route.factory,
            )?;
        }
        Ok(())
    }
    fn makeReadGroupFile(&self, g: &SAMReadGroupRecord, suffix: &str) -> NativeResult<PathBuf> {
        let p = self.group_path(g, suffix)?;
        writable(&p)?;
        Ok(p)
    }
    fn group_path(&self, g: &SAMReadGroupRecord, suffix: &str) -> NativeResult<PathBuf> {
        let tag = self.RG_TAG.unwrap_or("null");
        let name = if tag.eq_ignore_ascii_case("PU") {
            g.getPlatformUnit()
        } else if tag.eq_ignore_ascii_case("ID") {
            g.getReadGroupId()
        } else {
            None
        }
        .ok_or_else(|| {
            exceptions::error(
                "picard.PicardException",
                format!("The selected RG_TAG: {tag} is not present in the header."),
            )
        })?;
        let gzip=self.COMPRESS_OUTPUTS_PER_RG.ok_or_else(|| exceptions::error("java.lang.NullPointerException", r#"Cannot invoke "java.lang.Boolean.booleanValue()" because "this.COMPRESS_OUTPUTS_PER_RG" is null"#))?;
        let ext = if gzip { ".fastq.gz" } else { ".fastq" };
        let name = format!("{}{suffix}{ext}", IOUtil::makeFileNameSafe(name));
        let p = match self.OUTPUT_DIR {
            // The parent of a java.io.File. The empty one is the root, not the
            // working directory.
            Some("") => Path::new("/").join(name),
            Some(dir) => Path::new(dir).join(name),
            None => name.into(),
        };
        Ok(p)
    }
    fn writeRecord(
        &self,
        read: &SAMRecord,
        mateNumber: Option<i32>,
        writer: &mut Writer,
        basesToTrim: i32,
        maxBasesToWrite: Option<i32>,
    ) -> NativeResult<()> {
        if self.CLIPPING_ATTRIBUTE.is_none()
            && writer.write_ascii(
                read,
                mateNumber,
                self.RE_REVERSE && read.getReadNegativeStrandFlag(),
                basesToTrim,
                maxBasesToWrite,
                self.QUALITY,
            )?
        {
            return Ok(());
        }
        let name = header(read, mateNumber)?;
        // One byte for each unit of Java's strings. As text a base beyond ASCII would take two.
        let mut seq = StringUtil::stringToBytes(&read.getReadString()?);
        let mut qual = read
            .getBaseQualityString()?
            .unwrap_or_default()
            .into_bytes();
        let negative = read.getReadNegativeStrandFlag();
        if let (Some(tag), Some(action)) = (self.CLIPPING_ATTRIBUTE, self.CLIPPING_ACTION)
            && let Some(attr) = read.getAttribute(tag)?
        {
            let SAMTagValue::Integer(mut point) = *attr else {
                let ty = attr.className();
                return Err(exceptions::error("java.lang.ClassCastException", format!("class {ty} cannot be cast to class java.lang.Integer ({ty} and java.lang.Integer are in module java.base of loader 'bootstrap')")).into());
            };
            if point < self.CLIPPING_MIN_LENGTH {
                point = self.CLIPPING_MIN_LENGTH.min(seq.len() as i32);
            }
            if action.eq_ignore_ascii_case("X") {
                seq = Self::clip(&seq, point, None, !negative)?;
                qual = Self::clip(&qual, point, None, !negative)?;
            } else if action.eq_ignore_ascii_case("N") {
                seq = Self::clip(&seq, point, Some(b'N'), !negative)?;
            } else {
                let score = action.parse::<i32>()? as u8;
                let new = SAMUtils::phredToFastqScore(i32::from(score))?;
                qual = Self::clip(&qual, point, Some(new as u8), !negative)?;
            }
        }
        if self.RE_REVERSE && negative {
            SequenceUtil::reverseComplementInPlace(&mut seq);
            qual.reverse();
        }
        if basesToTrim > 0 {
            seq = substring(&seq, basesToTrim, seq.len() as i32)?.to_vec();
            qual = substring(&qual, basesToTrim, qual.len() as i32)?.to_vec();
        }
        if let Some(q) = self.QUALITY {
            let scores = SAMUtils::fastqToPhred(std::str::from_utf8(&qual)?)?.unwrap_or_default();
            let end = TrimmingUtil::findQualityTrimPoint(&scores, q).max(1);
            if end < scores.len() as i32 {
                seq = substring(&seq, 0, end)?.to_vec();
                qual = substring(&qual, 0, end)?.to_vec();
            }
        }
        if let Some(end) = maxBasesToWrite
            && end < seq.len() as i32
        {
            seq = substring(&seq, 0, end)?.to_vec();
            qual = substring(&qual, 0, end)?.to_vec();
        }
        writer.write(&FastqRecord::new(
            Some(&name),
            Some(&StringUtil::bytesToString(&seq)),
            Some(""),
            Some(&StringUtil::bytesToString(&qual)),
        ));
        Ok(())
    }
    fn clip(
        src: &[u8],
        point: i32,
        replacement: Option<u8>,
        posStrand: bool,
    ) -> NativeResult<Vec<u8>> {
        let len = src.len() as i32;
        let keep = point.wrapping_sub(1);
        let part = if posStrand {
            substring(src, 0, keep)?
        } else {
            substring(src, len.wrapping_sub(keep), len)?
        };
        let Some(c) = replacement else {
            return Ok(part.to_vec());
        };
        let fill = vec![c; src.len() - part.len()];
        Ok(if posStrand {
            [part, &fill].concat()
        } else {
            [&fill, part].concat()
        })
    }
    fn assertPairedMates(a: &SAMRecord, b: &SAMRecord) -> NativeResult<()> {
        if !(a.getFirstOfPairFlag()? && b.getSecondOfPairFlag()?
            || b.getFirstOfPairFlag()? && a.getSecondOfPairFlag()?)
        {
            return Err(exceptions::error(
                "picard.PicardException",
                format!(
                    "Illegal mate state: {}",
                    a.tryGetReadName()?.unwrap_or("null")
                ),
            )
            .into());
        }
        Ok(())
    }
    pub fn customCommandLineValidation(&self) -> Option<Vec<String>> {
        let mut errors = vec![];
        if self.INTERLEAVE && self.SECOND_END_FASTQ.is_some() {
            errors.push("Cannot set INTERLEAVE to true and pass in a SECOND_END_FASTQ");
        }
        if self.UNPAIRED_FASTQ.is_some() && self.SECOND_END_FASTQ.is_none() {
            errors.push("UNPAIRED_FASTQ may only be set when also emitting read1 and read2 fastqs (so SECOND_END_FASTQ must also be set).");
        }
        if self.CLIPPING_ATTRIBUTE.is_some() != self.CLIPPING_ACTION.is_some() {
            errors.push("Both or neither of CLIPPING_ATTRIBUTE and CLIPPING_ACTION should be set.");
        }
        if let Some(action) = self.CLIPPING_ACTION
            && action != "N"
            && action != "X"
            && action.parse::<i32>().is_err()
        {
            errors.push("CLIPPING ACTION must be one of: N, X, or an integer");
        }
        if self.OUTPUT_PER_RG != self.OUTPUT_DIR.is_some() {
            errors.push("If OUTPUT_PER_RG is true, then OUTPUT_DIR should be set. If ");
        }
        if self.OUTPUT_PER_RG {
            match self.RG_TAG {
                None => errors.push("If OUTPUT_PER_RG is true, then RG_TAG should be set."),
                Some(t) if !(t.eq_ignore_ascii_case("PU") || t.eq_ignore_ascii_case("ID")) => {
                    errors.push("RG_TAG must be: PU or ID")
                }
                _ => {}
            }
        }
        (!errors.is_empty()).then(|| errors.into_iter().map(str::to_owned).collect())
    }
}
pub(super) fn header(r: &SAMRecord, mate: Option<i32>) -> NativeResult<String> {
    let name = r.tryGetReadName()?.unwrap_or_default();
    Ok(match mate {
        Some(i) => format!("{name}/{i}"),
        None => name.to_owned(),
    })
}
// Bases and qualities with one byte for each unit. The exception reports Java substring bounds.
fn substring(s: &[u8], start: i32, end: i32) -> NativeResult<&[u8]> {
    s.get(start as usize..end as usize).ok_or_else(|| {
        exceptions::error(
            "java.lang.StringIndexOutOfBoundsException",
            format!("begin {start}, end {end}, length {}", s.len()),
        )
        .into()
    })
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn a_file_that_cannot_be_opened_names_the_cause() {
        let failure = |path: &Path, cause: &str| {
            let error = Writer::open(path, false, None).err().unwrap();
            let text = format!(
                "Error opening file for writing: {}",
                path_uri(path).unwrap()
            );
            let expected = format!("htsjdk.samtools.SAMException: {text}\nCaused by: {cause}");
            assert_eq!(crate::helpers::uncaught::describe(&*error), expected);
        };
        failure(
            Path::new("/none/a b.fq"),
            "java.nio.file.NoSuchFileException: /none/a b.fq",
        );
        // Here the file opens, and the header of the compressed stream does not fit.
        let name = format!("rupicard-full-{}.fq.gz", std::process::id());
        let path = std::env::temp_dir().join(name);
        std::os::unix::fs::symlink("/dev/full", &path).unwrap();
        failure(&path, "java.io.IOException: No space left on device");
        std::fs::remove_file(path).unwrap();
    }
    #[test]
    fn pending_mates_match_the_name_map() {
        let mut mates = PendingMates::default();
        let mut expected = HashMap::new();
        for (i, name) in ["a", "a", "b", "c", "d", "c", "b", "", "d", "", "b"]
            .into_iter()
            .enumerate()
        {
            let previous = mates.remove(name);
            assert_eq!(
                previous.as_ref().map(SAMRecord::getFlags),
                expected.remove(name)
            );
            if previous.is_none() {
                let mut read = SAMRecord::new(None);
                read.setReadName(name);
                read.setFlags(i as i32);
                mates.insert(read);
                expected.insert(name, i as i32);
            }
            assert_eq!(mates.len(), expected.len());
        }
    }

    #[test]
    fn clip_is_one_based_on_both_strands() {
        for (positive, expected) in [(true, b"ACNN"), (false, b"NNGT")] {
            assert_eq!(
                SamToFastq::clip(b"ACGT", 3, Some(b'N'), positive).unwrap(),
                expected
            );
        }
        assert_eq!(SamToFastq::clip(b"ACT", 1, None, false).unwrap(), b"");
        assert_eq!(
            SamToFastq::clip(b"ACT", 0, None, false)
                .unwrap_err()
                .to_string(),
            "java.lang.StringIndexOutOfBoundsException: begin 4, end 3, length 3"
        );
    }
    #[test]
    fn a_base_beyond_ascii_counts_as_one() -> NativeResult<()> {
        let path = std::env::temp_dir().join(format!("rupicard-latin-{}.fq", std::process::id()));
        // Maximum, bases to trim, quality and clipping action, and what Picard writes for a read
        // on the forward and on the reverse strand
        type Case = (Option<i32>, i32, Option<i32>, Option<&'static str>);
        let cases: [(Case, [&str; 2]); 6] = [
            (
                (Some(8), 0, None, None),
                ["ACGT\u{e9}CGT\n+\nABCDEFGH", "GTACGTAC\n+\n####JIHG"],
            ),
            (
                (None, 6, None, None),
                ["GTACGTAC\n+\nGHIJ####", "ACG\u{e9}ACGT\n+\nHGFEDCBA"],
            ),
            (
                (None, 0, Some(10), None),
                [
                    "ACGT\u{e9}CGTAC\n+\nABCDEFGHIJ",
                    "GTACGTACG\u{e9}ACGT\n+\n####JIHGFEDCBA",
                ],
            ),
            (
                (None, 0, None, Some("X")),
                ["ACGT\u{e9}C\n+\nABCDEF", "GTACGT\n+\n####JI"],
            ),
            (
                (None, 0, None, Some("N")),
                [
                    "ACGT\u{e9}CNNNNNNNN\n+\nABCDEFGHIJ####",
                    "GTACGTNNNNNNNN\n+\n####JIHGFEDCBA",
                ],
            ),
            (
                (None, 0, None, Some("2")),
                [
                    "ACGT\u{e9}CGTACGTAC\n+\nABCDEF########",
                    "GTACGTACG\u{e9}ACGT\n+\n####JI########",
                ],
            ),
        ];
        for ((most, trim, quality, action), expected) in cases {
            for (flags, expected) in [0, 16].into_iter().zip(expected) {
                let mut rec = SAMRecord::new(None);
                rec.setReadName("q");
                rec.setFlags(flags);
                rec.setReadBases(b"ACGT\xe9CGTACGTAC".to_vec());
                rec.setBaseQualities(b"ABCDEFGHIJ####".map(|c| c - 33).to_vec());
                rec.setAttribute("XT", SAMTagValue::Integer(7))?;
                let command = SamToFastq {
                    QUALITY: quality,
                    CLIPPING_ATTRIBUTE: action.map(|_| "XT"),
                    CLIPPING_ACTION: action,
                    ..Default::default()
                };
                let mut out = Writer::open(&path, false, None)?;
                command.writeRecord(&rec, None, &mut out, trim, most)?;
                out.close()?;
                let text = std::fs::read_to_string(&path)?;
                let case = (most, trim, quality, action, flags);
                assert_eq!(text, format!("@q\n{expected}\n"), "{case:?}");
            }
        }
        std::fs::remove_file(path)?;
        Ok(())
    }
    #[test]
    fn clipping_action_validation_is_case_sensitive() {
        let config = SamToFastq {
            CLIPPING_ATTRIBUTE: Some("XT"),
            CLIPPING_ACTION: Some("x"),
            ..Default::default()
        };
        assert!(config.customCommandLineValidation().is_some());
    }
    #[test]
    fn bytes_and_strings_give_the_same_fastq_record() -> NativeResult<()> {
        let root = std::env::temp_dir().join(format!("rupicard-fastq-{}", std::process::id()));
        std::fs::create_dir(&root)?;
        let paths = [root.join("bytes.fastq"), root.join("strings.fastq")];
        let mut bytes = Writer::open(&paths[0], false, None)?;
        let mut strings = Writer::open(&paths[1], false, None)?;
        let mut state = 5u32;
        let mut random = |n: u32| {
            state = state.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
            (state >> 8) % n
        };
        let mut errors = 0;
        for round in 0..30_000 {
            let mut rec = SAMRecord::new(None);
            rec.setReadName(format!("q{round}").as_str());
            rec.setFlags(if random(2) == 0 { 0 } else { 0x10 });
            let len = if round < 20_000 {
                random(12)
            } else {
                32 + random(120)
            };
            let bases = (0..len).map(|_| b"ACGTNacgtn.=RYK"[random(15) as usize]);
            rec.setReadBases(bases.collect::<Vec<_>>());
            // Now and then a quality that has no character, or another number of qualities.
            let limit = if random(50) == 0 { 97 } else { 94 };
            let count = if random(50) == 0 { random(12) } else { len };
            rec.setBaseQualities((0..count).map(|_| random(limit) as u8).collect::<Vec<_>>());
            let quality = (random(2) == 0).then(|| random(60) as i32);
            let mate = [None, Some(1), Some(2)][random(3) as usize];
            let trim = if random(2) == 0 { 0 } else { random(13) as i32 };
            let most = (random(2) == 0).then(|| random(13) as i32);
            let fast = SamToFastq {
                RE_REVERSE: random(4) != 0,
                QUALITY: quality,
                ..Default::default()
            };
            // No record has this tag, so the strings are not clipped.
            let general = SamToFastq {
                RE_REVERSE: fast.RE_REVERSE,
                QUALITY: quality,
                CLIPPING_ATTRIBUTE: Some("XT"),
                CLIPPING_ACTION: Some("X"),
                ..Default::default()
            };
            let a = fast.writeRecord(&rec, mate, &mut bytes, trim, most);
            let b = general.writeRecord(&rec, mate, &mut strings, trim, most);
            errors += usize::from(a.is_err());
            assert_eq!(a.map_err(|e| e.to_string()), b.map_err(|e| e.to_string()));
        }
        bytes.close()?;
        strings.close()?;
        assert!(errors > 0);
        assert!(std::fs::read(&paths[0])? == std::fs::read(&paths[1])?);
        std::fs::remove_dir_all(root)?;
        Ok(())
    }

    /// SAM text and plain files take the sequential way.
    #[test]
    fn the_first_failure_in_the_order_of_closing_counts() -> NativeResult<()> {
        let directory = std::env::temp_dir().join(format!("rupicard-close-{}", std::process::id()));
        std::fs::create_dir_all(&directory)?;
        let mut factory = Factory {
            queue: Some(GzipQueue::new(5)?),
            ..Default::default()
        };
        let text = b"ACGT".repeat(100_000);
        for id in 0..4 {
            factory.open(&directory.join(format!("{id}.fastq.gz")))?;
            factory.writers[id].fields(b"read", &text, Some(&text));
        }
        factory.writers[3].failed = true;
        factory.writers[0].failed = true;
        let error = factory.close(&[1, 3, 0, 2]).unwrap_err();
        assert!(error.to_string().ends_with("3.fastq.gz"), "{error}");
        let open: Vec<_> = factory.writers.iter().map(|w| w.out.is_some()).collect();
        assert_eq!(open, [true, false, true, true]);
        drop(factory);
        std::fs::remove_dir_all(directory)?;
        Ok(())
    }

    #[test]
    fn batches_and_pieces_give_the_same_text() -> NativeResult<()> {
        use crate::helpers::bam_projection::tests::{directory, reads, write};
        use std::io::Read;
        let directory = directory("fastq-ways");
        let path = |name: &str| directory.join(name).to_string_lossy().into_owned();
        let mut borders = 0;
        for (round, order) in ["queryname", "coordinate"].into_iter().enumerate() {
            let (header, reads) = reads(order, 5_000, 21);
            for form in ["bam", "sam"] {
                write(path(&format!("reads.{form}")).as_ref(), &header, &reads);
            }
            for layout in 0..4 {
                let run = |form: &str, end: &str| -> NativeResult<Vec<[Vec<u8>; 2]>> {
                    let output = directory.join("out");
                    std::fs::create_dir(&output)?;
                    let name = |i: u32| output.join(format!("{i}{end}"));
                    let [first, second, single] =
                        [0, 1, 2].map(|i| name(i).to_string_lossy().into_owned());
                    let groups = output.to_string_lossy().into_owned();
                    let mut command = SamToFastq {
                        FASTQ: (layout != 3).then_some(first.as_str()),
                        SECOND_END_FASTQ: (layout == 0 || layout == 2).then_some(second.as_str()),
                        UNPAIRED_FASTQ: (layout == 2).then_some(single.as_str()),
                        INTERLEAVE: layout == 1,
                        OUTPUT_PER_RG: layout == 3,
                        OUTPUT_DIR: (layout == 3).then_some(groups.as_str()),
                        COMPRESS_OUTPUTS_PER_RG: Some(end.ends_with(".gz")),
                        INCLUDE_NON_PF_READS: round == 1,
                        ..Default::default()
                    };
                    let io = AlignmentIo {
                        policy: "SILENT".to_owned(),
                        ..AlignmentIo::default()
                    };
                    command.doWork(&path(&format!("reads.{form}")), &io)?;
                    let mut files = std::fs::read_dir(&output)?
                        .map(|entry| entry.map(|e| e.path()))
                        .collect::<io::Result<Vec<_>>>()?;
                    files.sort();
                    let mut contents = Vec::new();
                    for file in files {
                        let mut text = Vec::new();
                        IOUtil::openFileForReading(&file)?.read_to_end(&mut text)?;
                        contents.push([std::fs::read(file)?, text]);
                    }
                    std::fs::remove_dir_all(&output)?;
                    Ok(contents)
                };
                let expected = run("sam", ".fastq")?;
                assert!(!expected.is_empty());
                for form in ["bam", "sam"] {
                    let compressed = run(form, ".fastq.gz")?;
                    assert_eq!(compressed.len(), expected.len());
                    for ([file, decoded], [text, _]) in compressed.iter().zip(&expected) {
                        assert!(decoded == text, "{order} {layout} {form}");
                        assert!(file.starts_with(&[31, 139]));
                        // An empty stored block ends each full piece.
                        let marks = file.windows(4).filter(|w| *w == [0, 0, 255, 255]).count();
                        let pieces = text.len() / (256 * 1024);
                        assert!(pieces < 2 || marks >= pieces, "{marks} {pieces}");
                        borders += usize::from(pieces >= 2);
                    }
                }
                assert!(run("bam", ".fastq")? == expected, "{order} {layout}");
            }
        }
        // Two writers of one file overwrite each other in the order of a single thread. Pieces would
        // come at other times.
        let output = path("shared.fastq.gz");
        let mut command = SamToFastq {
            FASTQ: Some(&output),
            SECOND_END_FASTQ: Some(&output),
            ..Default::default()
        };
        let io = AlignmentIo {
            policy: "SILENT".to_owned(),
            ..AlignmentIo::default()
        };
        command.doWork(&path("reads.sam"), &io)?;
        let file = std::fs::read(&output)?;
        assert!(file.len() > 300_000 && !file.windows(4).any(|w| *w == [0, 0, 255, 255]));
        std::fs::remove_dir_all(directory)?;
        assert!(borders > 12, "{borders}");
        Ok(())
    }
}
