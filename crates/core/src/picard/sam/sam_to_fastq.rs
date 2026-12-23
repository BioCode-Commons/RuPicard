//! Port of picard/sam/SamToFastq.java (owner: T04).
#![allow(non_snake_case)]
use super::sam_to_fastq_with_tags::SamToFastqWithTags;
use crate::{
    helpers::hts_records::AlignmentIo, picard::cmdline::command_line_program::NativeResult,
};
use ruhtsjdk::htsjdk::samtools::{
    SAMReadGroupRecord, SAMRecord, SAMRecordError, SAMTagValue, SAMUtils, SamReader,
    SamReaderError, SamReaderFactoryError,
    fastq::{FastqEncoder, FastqRecord},
    util::{
        CustomGzipOutputStream, IOUtil, Md5CalculatingOutputStream, SequenceUtil, TrimmingUtil,
    },
};
use std::{
    cell::Cell,
    collections::HashMap,
    fs::File,
    io::{self, BufWriter, Write},
    path::{Path, PathBuf},
    rc::Rc,
};

pub(super) fn record_error(e: SAMRecordError) -> Box<dyn std::error::Error> {
    match e.getMessageOrNull() {
        Some(m) => format!("{}: {m}", e.className()).into(),
        None => e.className().into(),
    }
}
fn read_error(e: Box<dyn std::error::Error>) -> Box<dyn std::error::Error> {
    let (c, m) = if let Some(x) = e.downcast_ref::<SamReaderError>() {
        (x.className(), x.getMessage())
    } else if let Some(x) = e.downcast_ref::<SamReaderFactoryError>() {
        (x.className(), x.getMessage())
    } else {
        return e;
    };
    match m {
        Some(s) => format!("{c}: {s}").into(),
        None => c.into(),
    }
}
pub(super) fn writable(path: &Path) -> NativeResult<()> {
    IOUtil::assertFileIsWritable(path)
        .map_err(|e| format!("{}: {}", e.className(), e.getMessage()).into())
}

// Picard has no finally around this loop. Dropping a buffered writer after an
// exception must release its descriptor without emitting its pending bytes or
// finishing a gzip member that the JVM would leave incomplete.
struct OutputFile {
    file: File,
    enabled: Rc<Cell<bool>>,
}
impl Write for OutputFile {
    fn write(&mut self, b: &[u8]) -> io::Result<usize> {
        if self.enabled.get() {
            self.file.write(b)
        } else {
            Ok(b.len())
        }
    }
    fn flush(&mut self) -> io::Result<()> {
        self.file.flush()
    }
}
enum Stream {
    Plain(OutputFile),
    Gzip(Box<CustomGzipOutputStream<OutputFile>>),
}
struct Output {
    stream: Stream,
    digest: Option<Md5CalculatingOutputStream<io::Sink>>,
}
impl Write for Output {
    fn write(&mut self, b: &[u8]) -> io::Result<usize> {
        let n = match &mut self.stream {
            Stream::Plain(x) => x.write(b)?,
            Stream::Gzip(x) => Write::write(x, b)?,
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
        }
    }
}
pub(super) struct Writer {
    path: PathBuf,
    out: Option<BufWriter<Output>>,
    enabled: Rc<Cell<bool>>,
    failed: bool,
    read_name: String,
    reversed: Vec<u8>,
    qualities: Vec<u8>,
}
impl Drop for Writer {
    fn drop(&mut self) {
        self.enabled.set(false);
    }
}
impl Writer {
    fn open(path: &Path, md5: bool) -> NativeResult<Self> {
        let enabled = Rc::new(Cell::new(true));
        let abs = std::env::current_dir()?.join(path);
        let file = File::create(path).map_err(|_| {
            format!(
                "htsjdk.samtools.SAMException: Error opening file for writing: file://{}",
                abs.display()
            )
        })?;
        let sink = OutputFile {
            file,
            enabled: enabled.clone(),
        };
        let stream = if IOUtil::hasGzipFileExtension(path) {
            Stream::Gzip(Box::new(CustomGzipOutputStream::withBufferSize(
                sink,
                128 * 1024,
                IOUtil::getCompressionLevel(),
            )?))
        } else {
            Stream::Plain(sink)
        };
        let digest = md5.then(|| {
            Md5CalculatingOutputStream::new(
                io::sink(),
                Some(Path::new(&format!("{}.md5", path.display()))),
            )
        });
        Ok(Self {
            path: abs,
            out: Some(BufWriter::with_capacity(
                128 * 1024,
                Output { stream, digest },
            )),
            enabled,
            failed: false,
            read_name: String::new(),
            reversed: Vec::new(),
            qualities: Vec::new(),
        })
    }
    pub(super) fn write(&mut self, r: &FastqRecord) {
        if let Some(out) = &mut self.out {
            self.failed |= FastqEncoder::write(out, r)
                .and_then(|w| w.write_all(b"\n"))
                .is_err();
        }
    }
    // The standard record has an empty quality header. Preserve the
    // encoder's line boundaries and deferred I/O failure handling, without
    // allocating a FastqRecord or copying its four strings.
    fn write_ascii(
        &mut self,
        read: &SAMRecord,
        mate: Option<i32>,
        reverse: bool,
        trim: i32,
        max_bases: Option<i32>,
        quality: Option<i32>,
    ) -> NativeResult<bool> {
        let Some(bases) = read.tryGetReadBases().map_err(record_error)? else {
            return Ok(false);
        };
        if bases.is_empty() || !bases.is_ascii() {
            return Ok(false);
        }
        let Some(raw) = read.tryGetBaseQualities().map_err(record_error)? else {
            return Ok(false);
        };
        // Exceptional qualities use getBaseQualityString to preserve the
        // first invalid score and the Java exception class.
        if raw.is_empty() || raw.iter().any(|&q| q > 93) {
            return Ok(false);
        }
        let name = read.getReadName().unwrap_or_default();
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
        if let Some(out) = &mut self.out {
            self.failed |= (|| -> io::Result<()> {
                out.write_all(b"@")?;
                out.write_all(title.as_bytes())?;
                out.write_all(
                    b"
",
                )?;
                out.write_all(seq)?;
                out.write_all(
                    b"
",
                )?;
                out.write_all(b"+")?;
                out.write_all(
                    b"
",
                )?;
                out.write_all(&self.qualities)?;
                out.write_all(
                    b"
",
                )
            })()
            .is_err();
        }
        Ok(true)
    }
    fn close(&mut self) -> NativeResult<()> {
        let Some(out) = self.out.as_mut() else {
            return Ok(());
        };
        self.failed |= out.flush().is_err();
        if self.failed {
            return Err(format!(
                "htsjdk.samtools.SAMException: Error in writing fastq file {}",
                self.path.display()
            )
            .into());
        }
        let output = out.get_mut();
        if let Stream::Gzip(gz) = &mut output.stream {
            gz.close()?;
        }
        if let Some(digest) = &mut output.digest {
            digest.close()?;
        }
        self.out = None;
        Ok(())
    }
}
#[derive(Default)]
pub(super) struct Factory {
    pub(super) md5: bool,
    pub(super) writers: Vec<Writer>,
}
impl Factory {
    pub(super) fn open(&mut self, p: &Path) -> NativeResult<usize> {
        let id = self.writers.len();
        self.writers.push(Writer::open(p, self.md5)?);
        Ok(id)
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
    fn closeAll(&self, factory: &mut Factory) -> NativeResult<()> {
        factory.writers[self.first].close()?;
        if self.unpaired != self.first {
            factory.writers[self.unpaired].close()?;
        }
        if let Second::Initialized(Some(i)) = self.second
            && i != self.first
            && i != self.unpaired
        {
            factory.writers[i].close()?;
        }
        Ok(())
    }
}
struct Routing<'a> {
    groups: &'a [SAMReadGroupRecord],
    by_id: HashMap<String, usize>,
    factory: Factory,
    main: Vec<FastqWriters>,
    extra: Vec<Vec<usize>>,
    mates: HashMap<String, SAMRecord>,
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
        if let Some(tags) = &self.tags {
            tags.customCommandLineValidation()?;
        }
        self.customCommandLineValidation()?;
        IOUtil::assertFileIsReadable(input)
            .map_err(|e| format!("{}: {}", e.className(), e.getMessage()))?;
        let mut reader = io.reader(input).map_err(read_error)?;
        let header = reader.getSharedFileHeader().ok_or("Missing SAM header")?;
        let groups = header.getReadGroups();
        let mut factory = Factory {
            md5: io.md5,
            ..Default::default()
        };
        self.initializeAdditionalWriters();
        let main = self.generateWriters(groups, &mut factory)?;
        let extra = self.generateAdditionalWriters(groups, &mut factory)?;
        if main.is_empty() {
            let hint = if self.OUTPUT_PER_RG {
                ", consider not using the OUTPUT_PER_RG option"
            } else {
                ""
            };
            return Err(format!(
                "picard.PicardException: {input} does not contain Read Groups{hint}"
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
            mates: HashMap::new(),
        };
        for row in reader.iterator().map_err(|e| read_error(e.into()))? {
            self.handleRecord(row.map_err(|e| read_error(e.into()))?, &mut routes)?;
        }
        reader.close().map_err(|e| read_error(e.into()))?;
        for w in &routes.main {
            w.closeAll(&mut routes.factory)?;
        }
        for i in routes.extra.iter().flatten() {
            routes.factory.writers[*i].close()?;
        }
        let n = routes.mates.len();
        if n != 0 {
            let msg =
                format!("SAM validation error: ERROR::MATE_NOT_FOUND:Found {n} unpaired mates");
            match io.policy.as_str() {
                "STRICT" => return Err(format!("htsjdk.samtools.SAMFormatException: {msg}").into()),
                "LENIENT" => eprintln!("Ignoring {msg}"),
                _ => {}
            }
        }
        Ok(0)
    }
    fn generateWriters(
        &self,
        groups: &[SAMReadGroupRecord],
        factory: &mut Factory,
    ) -> NativeResult<Vec<FastqWriters>> {
        if !self.OUTPUT_PER_RG {
            let path = Path::new(self.FASTQ.ok_or(
                "java.lang.IllegalArgumentException: Cannot check readability of null file.",
            )?);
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
    fn handleRecord(&self, r: SAMRecord, route: &mut Routing<'_>) -> NativeResult<()> {
        if (r.isSecondaryOrSupplementary() && !self.INCLUDE_NON_PRIMARY_ALIGNMENTS)
            || (r.getReadFailsVendorQualityCheckFlag() && !self.INCLUDE_NON_PF_READS)
        {
            return Ok(());
        }
        let rg = r.getReadGroup().map_err(record_error)?;
        let idx = if self.OUTPUT_PER_RG {
            rg.and_then(|g| g.getReadGroupId())
                .and_then(|id| route.by_id.get(id))
                .copied()
        } else {
            Some(0)
        };
        let missing = |get: &str| {
            format!(
                "java.lang.NullPointerException: Cannot invoke \"picard.sam.SamToFastq$FastqWriters.{get}()\" because \"fq\" is null"
            )
        };
        if r.getReadPairedFlag() {
            let name = r.getReadName().unwrap_or_default();
            let Some(prev) = route.mates.remove(name) else {
                self.handleAdditionalRecords(&r, route, idx, None)?;
                route.mates.insert(name.to_owned(), r);
                return Ok(());
            };
            Self::assertPairedMates(&prev, &r)?;
            let (a, b) = if r.getFirstOfPairFlag().map_err(record_error)? {
                (&r, &prev)
            } else {
                (&prev, &r)
            };
            let w = &mut route.main[idx.ok_or_else(|| missing("getFirstOfPair"))?];
            self.writeRecord(
                a,
                Some(1),
                &mut route.factory.writers[w.getFirstOfPair()],
                self.READ1_TRIM,
                self.READ1_MAX_BASES_TO_WRITE,
            )?;
            let second=w.getSecondOfPair(self,route.groups,&mut route.factory)?.ok_or("picard.PicardException: Input contains paired reads but no SECOND_END_FASTQ specified.")?;
            self.writeRecord(
                b,
                Some(2),
                &mut route.factory.writers[second],
                self.READ2_TRIM,
                self.READ2_MAX_BASES_TO_WRITE,
            )?;
            self.handleAdditionalRecords(&r, route, idx, Some((a, b)))?;
        } else {
            let w = route.main[idx.ok_or_else(|| missing("getUnpaired"))?].getUnpaired();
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
        let tag = self.RG_TAG.unwrap_or("null");
        let name = if tag.eq_ignore_ascii_case("PU") {
            g.getPlatformUnit()
        } else if tag.eq_ignore_ascii_case("ID") {
            g.getReadGroupId()
        } else {
            None
        }
        .ok_or_else(|| {
            format!(
                "picard.PicardException: The selected RG_TAG: {tag} is not present in the header."
            )
        })?;
        let gzip=self.COMPRESS_OUTPUTS_PER_RG.ok_or(r#"java.lang.NullPointerException: Cannot invoke "java.lang.Boolean.booleanValue()" because "this.COMPRESS_OUTPUTS_PER_RG" is null"#)?;
        let ext = if gzip { ".fastq.gz" } else { ".fastq" };
        let p = Path::new(self.OUTPUT_DIR.unwrap_or(""))
            .join(format!("{}{suffix}{ext}", IOUtil::makeFileNameSafe(name)));
        writable(&p)?;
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
        let name = header(read, mateNumber);
        let mut seq = read.getReadString().map_err(record_error)?;
        let mut qual = read
            .getBaseQualityString()
            .map_err(record_error)?
            .unwrap_or_default();
        let negative = read.getReadNegativeStrandFlag();
        if let (Some(tag), Some(action)) = (self.CLIPPING_ATTRIBUTE, self.CLIPPING_ACTION)
            && let Some(attr) = read.getAttribute(tag).map_err(|e| {
                format!(
                    "{}: {}",
                    e.className(),
                    e.getMessageOrNull().unwrap_or_default()
                )
            })?
        {
            let SAMTagValue::Integer(mut point) = *attr else {
                let ty = attr.className();
                return Err(format!("java.lang.ClassCastException: class {ty} cannot be cast to class java.lang.Integer ({ty} and java.lang.Integer are in module java.base of loader 'bootstrap')").into());
            };
            if point < self.CLIPPING_MIN_LENGTH {
                point = self.CLIPPING_MIN_LENGTH.min(seq.len() as i32);
            }
            if action.eq_ignore_ascii_case("X") {
                seq = Self::clip(&seq, point, None, !negative)?;
                qual = Self::clip(&qual, point, None, !negative)?;
            } else if action.eq_ignore_ascii_case("N") {
                seq = Self::clip(&seq, point, Some('N'), !negative)?;
            } else {
                let score = action.parse::<i32>()? as u8;
                let new = SAMUtils::phredToFastqScore(i32::from(score))
                    .map_err(|e| format!("{}: {}", e.className(), e.getMessage()))?;
                qual = Self::clip(&qual, point, Some(new), !negative)?;
            }
        }
        if self.RE_REVERSE && negative {
            if seq.is_ascii() {
                let mut b = seq.into_bytes();
                SequenceUtil::reverseComplementInPlace(&mut b);
                seq = String::from_utf8(b)?;
            } else {
                seq = SequenceUtil::reverseComplement(&seq);
            }
            qual = qual.chars().rev().collect();
        }
        if basesToTrim > 0 {
            seq = substring(&seq, basesToTrim, seq.len() as i32)?.to_owned();
            qual = substring(&qual, basesToTrim, qual.len() as i32)?.to_owned();
        }
        if let Some(q) = self.QUALITY {
            let scores = SAMUtils::fastqToPhred(qual.as_str())
                .map_err(|e| format!("{}: {}", e.className(), e.getMessage()))?
                .unwrap_or_default();
            let end = TrimmingUtil::findQualityTrimPoint(&scores, q).max(1);
            if end < scores.len() as i32 {
                seq = substring(&seq, 0, end)?.to_owned();
                qual = substring(&qual, 0, end)?.to_owned();
            }
        }
        if let Some(end) = maxBasesToWrite
            && end < seq.len() as i32
        {
            seq = substring(&seq, 0, end)?.to_owned();
            qual = substring(&qual, 0, end)?.to_owned();
        }
        writer.write(&FastqRecord::new(
            Some(&name),
            Some(&seq),
            Some(""),
            Some(&qual),
        ));
        Ok(())
    }
    fn clip(
        src: &str,
        point: i32,
        replacement: Option<char>,
        posStrand: bool,
    ) -> NativeResult<String> {
        let len = src.len() as i32;
        let keep = point.wrapping_sub(1);
        let part = if posStrand {
            substring(src, 0, keep)?
        } else {
            substring(src, len.wrapping_sub(keep), len)?
        };
        let Some(c) = replacement else {
            return Ok(part.to_owned());
        };
        let fill = c.to_string().repeat(src.len() - part.len());
        Ok(if posStrand {
            part.to_owned() + &fill
        } else {
            fill + part
        })
    }
    fn assertPairedMates(a: &SAMRecord, b: &SAMRecord) -> NativeResult<()> {
        if !(a.getFirstOfPairFlag().map_err(record_error)?
            && b.getSecondOfPairFlag().map_err(record_error)?
            || b.getFirstOfPairFlag().map_err(record_error)?
                && a.getSecondOfPairFlag().map_err(record_error)?)
        {
            return Err(format!(
                "picard.PicardException: Illegal mate state: {}",
                a.getReadName().unwrap_or("null")
            )
            .into());
        }
        Ok(())
    }
    pub fn customCommandLineValidation(&self) -> NativeResult<()> {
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
        if errors.is_empty() {
            Ok(())
        } else {
            Err(errors.join("\n").into())
        }
    }
}
pub(super) fn header(r: &SAMRecord, mate: Option<i32>) -> String {
    let name = r.getReadName().unwrap_or_default();
    match mate {
        Some(i) => format!("{name}/{i}"),
        None => name.to_owned(),
    }
}
// SAM bases and qualities are ASCII. The exception reports Java substring bounds.
fn substring(s: &str, start: i32, end: i32) -> NativeResult<&str> {
    s.get(start as usize..end as usize).ok_or_else(|| {
        format!(
            "java.lang.StringIndexOutOfBoundsException: begin {start}, end {end}, length {}",
            s.len()
        )
        .into()
    })
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn clip_is_one_based_on_both_strands() {
        for (positive, expected) in [(true, "ACNN"), (false, "NNGT")] {
            assert_eq!(
                SamToFastq::clip("ACGT", 3, Some('N'), positive).unwrap(),
                expected
            );
        }
        assert_eq!(SamToFastq::clip("ACT", 1, None, false).unwrap(), "");
        assert_eq!(
            SamToFastq::clip("ACT", 0, None, false)
                .unwrap_err()
                .to_string(),
            "java.lang.StringIndexOutOfBoundsException: begin 4, end 3, length 3"
        );
    }
    #[test]
    fn clipping_action_validation_is_case_sensitive() {
        let config = SamToFastq {
            CLIPPING_ATTRIBUTE: Some("XT"),
            CLIPPING_ACTION: Some("x"),
            ..Default::default()
        };
        assert!(config.customCommandLineValidation().is_err());
    }
}
