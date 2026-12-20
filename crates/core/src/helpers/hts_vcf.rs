//! Shared adapters for VCF. Record coding and header
//! ordering are RuHTSJDK's. The JVM formats QUAL in bounded groups.
use crate::picard::cmdline::command_line_program::Clp;
use crate::picard::picard_exception::{throwable, throwable_from};
use ruhtsjdk::htsjdk::tribble::SimpleFeature;
use ruhtsjdk::htsjdk::{
    tribble::TribbleException,
    variant::{
        variantcontext::{
            VariantContext,
            writer::{VCFWriter, VariantContextWriter},
        },
        vcf::{VCFCodecError, VCFHeader},
    },
};
use rupicard_boundary::channel::{Channel, Fault, Transport};
use rupicard_boundary::value::Value;
use rupicard_boundary::wire::JavaString;
use rupicard_spi::arguments::{self, Target};
use rupicard_spi::runtime;
use std::borrow::Cow;
use std::error::Error;
use std::{cell::RefCell, io, rc::Rc};

/// Match RuHTSJDK VCFWriter's VCFEncoder.VCF_CHARSET (ISO-8859-1)
/// for final output written outside VCFWriter. Convert before indexing
/// or BGZF compression. SortingCollection spills still use UTF-8.
pub(crate) fn vcf_bytes(text: &str) -> Cow<'_, [u8]> {
    if text.is_ascii() {
        return Cow::Borrowed(text.as_bytes());
    }
    Cow::Owned(
        text.chars()
            .map(|c| u8::try_from(c).unwrap_or(b'?'))
            .collect(),
    )
}

pub(crate) fn file<T: Transport>(
    clp: &mut Clp<'_, T>,
    class: &str,
    field: &str,
) -> Result<JavaString, Fault> {
    match arguments::field_get(clp.ch, Target::Object(clp.carrier), class, field)? {
        Value::File(path) => Ok(path),
        v => Err(Fault::Internal(format!("{field} is {v:?}"))),
    }
}

// The unindexed Tribble path uses gzip even for a BGZF file. Header
// decoding can wrap the same I/O failure as a VCFCodecError. Match only
// observed decoder diagnostics. Tabix has its own reader and CRC policy.
fn gzip_exception(
    e: &(dyn Error + 'static),
    input: &JavaString,
) -> Option<(&'static str, &'static str)> {
    const TRAILER: &str = "corrupt gzip stream does not have a matching checksum";
    const SHORT: &str = "incomplete deflate stream";
    const DAMAGED: &str = "corrupt deflate stream";
    let diagnostic = if let Some(err) = e.downcast_ref::<io::Error>() {
        match err.kind() {
            io::ErrorKind::InvalidInput => err.to_string(),
            io::ErrorKind::UnexpectedEof if err.to_string() == SHORT => {
                return Some((
                    "java.io.EOFException",
                    "Unexpected end of ZLIB input stream",
                ));
            }
            _ => return None,
        }
    } else {
        let codec = e.downcast_ref::<VCFCodecError>()?;
        if codec.className() != "java.io.IOException" {
            return None;
        }
        codec.getMessage()?.to_owned()
    };
    match diagnostic.as_str() {
        TRAILER => Some(("java.util.zip.ZipException", "Corrupt GZIP trailer")),
        DAMAGED => {
            let mut file = std::fs::File::open(input.to_string_exact()?).ok()?;
            VcfBlocks::reserved_block_type(&mut file)
                .ok()?
                .then_some(("java.util.zip.ZipException", "invalid block type"))
        }
        _ => None,
    }
}

fn header_error<T: Transport>(ch: &mut Channel<T>, input: &JavaString, wrapped: Fault) -> Fault {
    let Fault::Thrown(ref cause) = wrapped else {
        return wrapped;
    };
    let uri = match runtime::hts_path_uri_string(ch, input) {
        Ok(Some(s)) => s,
        Ok(None) => return Fault::Internal("missing input URI".into()),
        Err(f) => return f,
    };
    let mut text = JavaString::of("Unable to parse header with error: ");
    if let Some(message) = cause.message() {
        text.0.extend_from_slice(&message.0);
    }
    text.0.extend(", for input source: ".encode_utf16());
    text.0.extend(uri.0);
    throwable(
        ch,
        "htsjdk.tribble.TribbleException$MalformedFeatureFile",
        Some(&text),
        Some(cause),
    )
}

// The whole-file Tribble iterator sets the input source on a codec exception.
// The library can instead carry it inside an I/O error from advancing the cursor.
pub(crate) fn read_error<T: Transport>(
    ch: &mut Channel<T>,
    input: &JavaString,
    error: io::Error,
) -> Fault {
    if input.to_string_lossy().ends_with(".vcf.gz") {
        let msg = error.to_string();
        if error.kind() == io::ErrorKind::UnexpectedEof
            && msg.starts_with("Premature end of file: ")
        {
            return throwable(
                ch,
                "htsjdk.samtools.FileTruncatedException",
                Some(&JavaString::of(&msg)),
                None,
            );
        }
        if msg.starts_with("GZIP ISIZE mismatch: ") {
            return throwable(
                ch,
                "htsjdk.samtools.SAMFormatException",
                Some(&JavaString::of("Did not inflate expected amount")),
                None,
            );
        }
    }
    const TRIBBLE: &str = "htsjdk.tribble.TribbleException";
    let mut cause: Option<&dyn Error> = Some(&error);
    let mut header = false;
    while let Some(e) = cause {
        if input.to_string_lossy().ends_with(".vcf.gz")
            && let Some((class, message)) = gzip_exception(e, input)
        {
            let zip = throwable(ch, class, Some(&JavaString::of(message)), None);
            let Fault::Thrown(zip) = zip else { return zip };
            let wrapped = throwable_from(ch, "htsjdk.samtools.util.RuntimeIOException", &zip);
            if header {
                return header_error(ch, input, wrapped);
            }
            return wrapped;
        }
        header |= e.downcast_ref::<TribbleException>().is_some_and(|t| {
            t.getClassName() == "htsjdk.tribble.TribbleException$MalformedFeatureFile"
                && t.getMessage()
                    .starts_with("Unable to parse header with error: ")
        });
        // InvalidHeader(String) itself adds the initial description.
        // TribbleIndexedFeatureReader.readHeader wraps this exception.
        if header
            && let Some(codec) = e.downcast_ref::<VCFCodecError>()
            && codec.className() == "htsjdk.tribble.TribbleException$InvalidHeader"
            && let Some(text) = codec
                .getMessage()
                .and_then(|s| s.strip_prefix("Your input file has a malformed header: "))
        {
            let cause = throwable(ch, codec.className(), Some(&JavaString::of(text)), None);
            return header_error(ch, input, cause);
        }
        if let Some(codec) = e.downcast_ref::<VCFCodecError>()
            && codec.className() == TRIBBLE
            && let Some(message) = codec.getMessage()
        {
            let uri = match runtime::hts_path_uri_string(ch, input) {
                Ok(Some(s)) => s,
                Ok(None) => return Fault::Internal("missing input URI".into()),
                Err(f) => return f,
            };
            let mut text = JavaString::of(&format!("{message}, for input source: "));
            text.0.extend(uri.0);
            return throwable(ch, TRIBBLE, Some(&text), None);
        }
        if let Some(t) = e.downcast_ref::<TribbleException>()
            && t.getClassName() == TRIBBLE
            && t.getCause().is_none()
        {
            return throwable(ch, TRIBBLE, Some(&JavaString::of(&t.getMessage())), None);
        }
        cause = match e.downcast_ref::<io::Error>().and_then(io::Error::get_ref) {
            Some(inner) => Some(inner),
            None => e.source(),
        };
    }
    Fault::Internal(format!("unmapped VCF read error: {error:?}"))
}

pub(crate) fn unmapped(e: impl std::fmt::Display) -> Fault {
    Fault::Internal(format!("unmapped VCF error: {e}"))
}

// AbstractProgressLogger.record(String, int). No read name is recorded.
pub(crate) struct Progress {
    class: &'static str,
    frequency: i64,
    count: i64,
    start: i64,
    last: Option<i64>,
}

impl Progress {
    pub(crate) fn new<T: Transport>(
        ch: &mut Channel<T>,
        class: &'static str,
        frequency: i64,
    ) -> Result<Self, Fault> {
        Ok(Self {
            class,
            frequency,
            count: 0,
            start: runtime::now(ch)?.0,
            last: None,
        })
    }

    fn record<T: Transport>(
        &mut self,
        ch: &mut Channel<T>,
        chrom: &str,
        pos: i32,
    ) -> Result<(), Fault> {
        self.count = self.count.wrapping_add(1);
        if self.last.is_none() {
            self.last = Some(runtime::now(ch)?.0);
        }
        if self.count % self.frequency != 0 {
            return Ok(());
        }
        let now = runtime::now(ch)?.0;
        let seconds = now.wrapping_sub(self.start) / 1000;
        let period = now.wrapping_sub(self.last.replace(now).unwrap_or(now)) / 1000;
        let line = runtime::format(
            ch,
            "Processed %,13d records.  Elapsed time: %02d:%02d:%02ds.  Time for last %,d: %,4ds.  Last read position: %s:%,d",
            &[
                Value::Long(self.count),
                Value::Long(seconds / 3600),
                Value::Long(seconds / 60 % 60),
                Value::Long(seconds % 60),
                Value::Long(self.frequency),
                Value::Long(period),
                Value::Str(JavaString::of(chrom)),
                Value::Int(pos),
            ],
        )?;
        runtime::log(
            ch,
            self.class,
            runtime::Level::Info,
            None,
            &[Value::Str(line)],
        )?;
        ch.flush()
    }
}

// The writer owns its sink. Share the buffer only with this output's
// encoder so a SplitVcfs switch never defers writes to the other stream.
#[derive(Clone, Default)]
struct Sink(Rc<RefCell<Vec<u8>>>);

impl io::Write for Sink {
    fn write(&mut self, bytes: &[u8]) -> io::Result<usize> {
        self.0.borrow_mut().extend_from_slice(bytes);
        Ok(bytes.len())
    }

    fn flush(&mut self) -> io::Result<()> {
        Ok(())
    }
}

pub(super) struct Encoder {
    writer: VCFWriter<Sink>,
    sink: Sink,
    rows: Vec<(usize, Option<f64>, SimpleFeature)>,
    last: Option<(u64, String)>,
}

impl Encoder {
    fn new(header: &VCFHeader) -> Result<Self, Fault> {
        let sink = Sink::default();
        let mut writer = VCFWriter::new(None, sink.clone(), None, false, false, true, false)
            .map_err(unmapped)?;
        writer.setHeader(header).map_err(unmapped)?;
        Ok(Self {
            writer,
            sink,
            rows: Vec::new(),
            last: None,
        })
    }
}

// One JVM result per constant batch, also reused across batches for
// the same header. Match the raw bits, including the sign of zero.
pub(crate) fn qualities<T: Transport>(
    ch: &mut Channel<T>,
    args: &[Value],
    last: &mut Option<(u64, String)>,
) -> Result<String, Fault> {
    let Some(first) = args.first() else {
        return Ok(String::new());
    };
    if let Value::Double(bits) = first
        && args
            .iter()
            .all(|v| matches!(v, Value::Double(x) if x == bits))
    {
        if let Some((key, text)) = last
            && key == bits
        {
            return Ok(text.repeat(args.len()));
        }
        let text = runtime::format_us(ch, "%.2f\t", &args[..1])?.to_string_lossy();
        let batch = text.repeat(args.len());
        *last = Some((*bits, text));
        return Ok(batch);
    }
    Ok(runtime::format_us(ch, &"%.2f\t".repeat(args.len()), args)?.to_string_lossy())
}

// Plain text VCF keeps INFO and extended FORMAT values as text (HTSJDK
// AbstractVCFCodec). For QUAL use VCFEncoder.java's %.2f and trim only .00.
// HTSJDK uses Locale.US independently of the default FORMAT locale.
fn emit<T: Transport>(
    ch: &mut Channel<T>,
    out: &mut Output<'_>,
    buf: &[u8],
    rows: &[(usize, Option<f64>, SimpleFeature)],
    progress: &mut Option<Progress>,
    last: &mut Option<(u64, String)>,
) -> Result<(), Fault> {
    let args: Vec<_> = rows
        .iter()
        .filter_map(|r| r.1.map(|x| Value::Double(x.to_bits())))
        .collect();
    let qualities = qualities(ch, &args, last)?;
    let mut fields = qualities.split_terminator('\t');
    let mut start = 0;
    let mut line = Vec::new();
    for (end, qual, feature) in rows {
        let raw = &buf[start..*end];
        start = *end;
        let bytes = if qual.is_some() {
            let text = fields
                .next()
                .ok_or_else(|| Fault::Internal("short QUAL batch".into()))?;
            let mut tabs = raw
                .iter()
                .enumerate()
                .filter_map(|(i, b)| (*b == b'\t').then_some(i));
            let (Some(left), Some(right)) = (tabs.nth(4), tabs.next()) else {
                return Err(Fault::Internal("missing QUAL field".into()));
            };
            line.clear();
            line.extend_from_slice(&raw[..=left]);
            line.extend_from_slice(text.strip_suffix(".00").unwrap_or(text).as_bytes());
            line.extend_from_slice(&raw[right..]);
            &line
        } else {
            raw
        };
        out.record(ch, feature, bytes)?;
        if let Some(p) = progress {
            p.record(
                ch,
                feature.getContig().unwrap_or_default(),
                feature.getStart(),
            )?;
        }
    }
    Ok(())
}

/// A record at a time into RuHTSJDK's in-memory writer, then a batch of
/// formatted qualities. On an error return every successful preceding row
/// to the output buffer before raising the error.
pub(crate) fn records<T: Transport>(
    ch: &mut Channel<T>,
    input: &JavaString,
    it: &mut dyn Iterator<Item = io::Result<VariantContext>>,
    header: &VCFHeader,
    out: &mut Output<'_>,
    progress: Option<Progress>,
    mut transform: impl FnMut(VariantContext) -> Result<VariantContext, Fault>,
) -> Result<(), Fault> {
    let next = |ch: &mut Channel<T>| it.next().transpose().map_err(|e| read_error(ch, input, e));
    encode(ch, next, header, out, progress, |_, vc| {
        transform(vc).map(|v| (v, Ok(())))
    })
}

// MergeVcfs needs the same channel for batched queue order and emission.
pub(crate) fn encode<T: Transport, R>(
    ch: &mut Channel<T>,
    mut next: impl FnMut(&mut Channel<T>) -> Result<Option<R>, Fault>,
    header: &VCFHeader,
    out: &mut Output<'_>,
    mut progress: Option<Progress>,
    mut transform: impl FnMut(&mut Channel<T>, R) -> Result<(VariantContext, Result<(), Fault>), Fault>,
) -> Result<(), Fault> {
    let mut state = match out.encoder.take() {
        Some(state) => state,
        None => Box::new(Encoder::new(header)?),
    };
    let Encoder {
        writer,
        sink,
        rows,
        last,
    } = &mut *state;
    loop {
        let base = writer.getPosition();
        sink.0.borrow_mut().clear();
        rows.clear();
        let mut rejected = None;
        let result = (|| {
            while rows.len() < 512 && writer.getPosition() - base < 1024 * 1024 {
                let Some(raw) = next(ch)? else {
                    return Ok(true);
                };
                let (vc, validation) = transform(ch, raw)?;
                let q = vc.hasLog10PError().then(|| vc.getPhredScaledQual());
                let feature = SimpleFeature::new(vc.getContig(), vc.getStart(), vc.getEnd());
                if let Err(e) = validation {
                    rejected = Some(feature);
                    return Err(e);
                }
                writer.add(vc).map_err(unmapped)?;
                rows.push(((writer.getPosition() - base) as usize, q, feature));
            }
            Ok::<_, Fault>(false)
        })();
        emit(ch, out, &sink.0.borrow(), rows, &mut progress, last)?;
        // VCFWriter.add calls super.add before VCFEncoder checks the header.
        // FilterVcf closes even on failure, so the rejected row can affect the index.
        if let Some(feature) = rejected {
            out.index(ch, &feature)?;
        }
        if result? {
            break;
        }
    }
    out.encoder = Some(state);
    Ok(())
}

pub(crate) fn write_header(out: &mut Output<'_>, header: &VCFHeader) -> Result<(), Fault> {
    out.encoder = None;
    let mut writer =
        VCFWriter::new(None, &mut out.file, None, false, false, true, false).map_err(unmapped)?;
    writer.writeHeader(header).map_err(unmapped)
}

pub(crate) use super::hts_vcfindex::{Output, output};

// VCFFileReader's public iterator has already discarded insertion order.
// Wrap its plain VCFCodec at decodeLine so a failing record can carry its
// original key sequence through Tribble read-ahead. No second file open.
use ruhtsjdk::htsjdk::{
    samtools::util::Locatable,
    tribble::{
        AbstractFeatureReader, AsciiFeatureCodec, Feature, FeatureCodec, FeatureReader,
        readers::LineIterator,
    },
    variant::vcf::{
        VCFCodec, VCFHeaderLineType, VCFHeaderVersion, VCFPercentEncodedTextTransformer,
    },
};
use rupicard_spi::functions::{self, History, Key, Source};
use std::sync::Arc;

use ruhtsjdk::htsjdk::tribble::{
    CodecSource, FeatureCodecHeader,
    readers::{LineIteratorImpl, SynchronousLineReader},
};

// TribbleIndexedFeatureReader.WFIterator and readHeader put a
// PositionalBufferedStream under SynchronousLineReader. Its bulk read
// fills the request unless EOF intervenes. RuHTSJDK's Rust Read instead
// returns a short buffered prefix. Complete the request here so an error
// in the rest of that buffer surfaces before any of its lines are emitted.
struct Fill<R>(R);
impl<R: io::Read> io::Read for Fill<R> {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        let mut n = 0;
        while n < buf.len() {
            match self.0.read(&mut buf[n..])? {
                0 => break,
                count => n += count,
            }
        }
        Ok(n)
    }
}
struct Lines<R: io::Read>(LineIteratorImpl<SynchronousLineReader<Fill<R>>>);
impl<R: io::Read> CodecSource<Codec> for Lines<R> {
    type Input = R;
    fn fromStream(input: R) -> io::Result<Self> {
        Ok(Self(LineIteratorImpl::new(SynchronousLineReader::new(
            Fill(input),
        ))))
    }
    fn decodeRecord(&mut self, codec: &mut Codec) -> io::Result<Option<Row>> {
        codec.decodeIterator(&mut self.0)
    }
    fn readSourceHeader(
        &mut self,
        codec: &mut Codec,
    ) -> io::Result<FeatureCodecHeader<Arc<VCFHeader>>> {
        codec.readLineHeader(&mut self.0)
    }
    fn sourceDone(&mut self) -> io::Result<bool> {
        Ok(!self.0.hasNext()?)
    }
    fn closeSource(&mut self) {
        self.0.close()
    }
}

struct Codec {
    inner: VCFCodec,
    strict: bool,
    rebuild: bool,
    replace_filters: bool,
}

pub(crate) struct Row {
    pub(crate) variant: VariantContext,
    strict: bool,
    missing: Option<Missing>,
}

enum Missing {
    Filters(Vec<String>),
    Info(Vec<String>, bool),
}

impl Locatable for Row {
    fn getContig(&self) -> Option<&str> {
        Some(self.variant.getContig())
    }
    fn getStart(&self) -> i32 {
        self.variant.getStart()
    }
    fn getEnd(&self) -> i32 {
        self.variant.getEnd()
    }
}
impl Feature for Row {}

impl FeatureCodec for Codec {
    type Record = Row;
    type Header = Arc<VCFHeader>;
    type Source<R: io::Read> = Lines<R>;
    type IndexableSource<R: io::Read> = <VCFCodec as FeatureCodec>::IndexableSource<R>;
    fn getFeatureType(&self) -> &'static str {
        self.inner.getFeatureType()
    }
    fn canDecode(&self, path: &str) -> bool {
        self.inner.canDecode(path)
    }
}

impl AsciiFeatureCodec for Codec {
    fn readActualHeader(
        &mut self,
        source: &mut dyn LineIterator,
    ) -> io::Result<Option<Self::Header>> {
        AsciiFeatureCodec::readActualHeader(&mut self.inner, source)
    }
    fn decodeLine(&mut self, line: &str) -> io::Result<Option<Row>> {
        let Some(variant) = self.inner.decodeLine(line)? else {
            return Ok(None);
        };
        let missing = if self.strict {
            self.missing(&variant, line)?
        } else {
            None
        };
        Ok(Some(Row {
            variant,
            strict: self.strict,
            missing,
        }))
    }
}

impl Codec {
    fn missing(&self, vc: &VariantContext, line: &str) -> io::Result<Option<Missing>> {
        let header = self
            .inner
            .getHeader()
            .ok_or_else(|| io::Error::other("missing VCF header"))?;
        // Presence is order-independent. VCFEncoder validates FILTER first.
        if !self.replace_filters && vc.getFilters().iter().any(|k| !header.hasFilterLine(k)) {
            let field = line.split('\t').nth(6).unwrap_or_default();
            let keys = self
                .inner
                .parseFilters(field)
                .map_err(io::Error::other)?
                .unwrap_or_default();
            return Ok(Some(Missing::Filters(keys)));
        }
        if vc.getAttributes().keys().all(|k| header.hasInfoLine(k)) {
            return Ok(None);
        }
        // AbstractVCFCodec.parseInfo skips a Flag with decoded value 0.
        // A subsequent insert of the same name can still be significant.
        let encoded = self
            .inner
            .getVersion()
            .is_some_and(|v| v.isAtLeastAsRecentAs(VCFHeaderVersion::VCF4_3));
        let mut keys = Vec::new();
        for token in line.split('\t').nth(7).unwrap_or_default().split(';') {
            let name = if let Some((k, v)) = token.split_once('=') {
                if header
                    .getInfoHeaderLine(k)
                    .is_some_and(|h| h.getType() == VCFHeaderLineType::Flag)
                    && (v == "0"
                        || (encoded
                            && VCFPercentEncodedTextTransformer::decodePercentEncodedChars(v)
                                == "0"))
                {
                    continue;
                }
                k
            } else {
                token
            };
            keys.push(name.to_owned());
        }
        Ok(Some(Missing::Info(keys, self.rebuild)))
    }
}

use super::hts_precheck::VcfBlocks;
use ruhtsjdk::htsjdk::{
    samtools::util::CloseableIterator,
    tribble::{
        CloseableTribbleIterator,
        readers::{PositionalBufferedStream, TabixReader},
    },
};

// TabixFeatureReader uses a BlockCompressedInputStream for *both* the
// header and the iterator. Its bulk read fills PositionalBufferedStream's
// entire request. RuHTSJDK's Read adapter stops at a single member, and
// BlockGunzipper can publish padding on an overstated ISIZE. Use its
// size-checking GzipCodec with the Tabix CRC policy instead.
struct TabixBlocks {
    file: std::fs::File,
    blocks: VcfBlocks,
    ended: bool,
    offset: usize,
    path: String,
}
impl io::Read for TabixBlocks {
    fn read(&mut self, dst: &mut [u8]) -> io::Result<usize> {
        if self.ended || dst.is_empty() {
            return Ok(0);
        }
        if self.offset == self.blocks.decoded().len() {
            let block = self.blocks.tabix(&mut self.file).map_err(|e| {
                if e.kind() == io::ErrorKind::UnexpectedEof {
                    io::Error::new(e.kind(), format!("Premature end of file: {}", self.path))
                } else {
                    e
                }
            })?;
            if block.is_empty() {
                self.ended = true;
                return Ok(0);
            }
            self.offset = 0;
        }
        let src = &self.blocks.decoded()[self.offset..];
        let n = src.len().min(dst.len());
        dst[..n].copy_from_slice(&src[..n]);
        self.offset += n;
        Ok(n)
    }
}
type TabixStream = PositionalBufferedStream<Fill<TabixBlocks>>;
fn tabix_stream(path: &str) -> io::Result<TabixStream> {
    Ok(PositionalBufferedStream::new(Fill(TabixBlocks {
        file: std::fs::File::open(path)?,
        path: std::path::absolute(path)?.to_string_lossy().into_owned(),
        blocks: VcfBlocks::new(),
        ended: false,
        offset: 0,
    })))
}

struct Tabix {
    index: TabixReader<'static>,
    path: String,
    codec: Codec,
    header: Option<Arc<VCFHeader>>,
}

struct Cursor<'a> {
    codec: &'a mut Codec,
    lines: SynchronousLineReader<Fill<TabixStream>>,
    current: Option<Row>,
}

impl Cursor<'_> {
    // TabixFeatureReader.FeatureIterator prefetches one record. These
    // commands only request the whole-file iterator, starting at zero.
    fn advance(&mut self) -> io::Result<()> {
        while let Some(line) = self.lines.readLine()? {
            if let Some(row) = self.codec.decodeLine(&line)?
                && row.getEnd() > 0
            {
                self.current = Some(row);
                break;
            }
        }
        Ok(())
    }
}
impl Iterator for Cursor<'_> {
    type Item = io::Result<Row>;
    fn next(&mut self) -> Option<Self::Item> {
        let row = self.current.take()?;
        Some(self.advance().map(|()| row))
    }
}
impl CloseableIterator for Cursor<'_> {
    fn hasNext(&mut self) -> bool {
        self.current.is_some()
    }
    fn close(&mut self) {
        self.lines.close();
    }
}

enum SourceReader {
    Standard(Box<dyn FeatureReader<Record = Row, Header = Arc<VCFHeader>>>),
    Indexed(Box<Tabix>),
}
pub(crate) struct Reader(SourceReader);
impl Reader {
    #[allow(non_snake_case)]
    pub(crate) fn getHeader(&self) -> Option<&Arc<VCFHeader>> {
        match &self.0 {
            SourceReader::Standard(r) => r.getHeader(),
            SourceReader::Indexed(r) => r.header.as_ref(),
        }
    }
    pub(crate) fn iterator(&mut self) -> io::Result<Box<dyn CloseableTribbleIterator<Row> + '_>> {
        match &mut self.0 {
            SourceReader::Standard(r) => r.iterator(),
            SourceReader::Indexed(r) => {
                let lines = SynchronousLineReader::new(Fill(tabix_stream(&r.path)?));
                let mut it = Cursor {
                    codec: &mut r.codec,
                    lines,
                    current: None,
                };
                it.advance()?;
                Ok(Box::new(it))
            }
        }
    }
    pub(crate) fn close(&mut self) -> io::Result<()> {
        match &mut self.0 {
            SourceReader::Standard(r) => r.close(),
            SourceReader::Indexed(r) => {
                r.index.close();
                Ok(())
            }
        }
    }
}

pub(crate) fn input<T: Transport>(
    clp: &mut Clp<'_, T>,
    path: &JavaString,
    require: bool,
    rebuild: bool,
) -> Result<Reader, Fault> {
    open(clp, path, require, rebuild, false)
}

/// FilterApplyingVariantIterator discards the original site filters when
/// it rebuilds the variant. Keep the raw INFO history for strict validation.
pub(crate) fn filter_input<T: Transport>(
    clp: &mut Clp<'_, T>,
    path: &JavaString,
) -> Result<Reader, Fault> {
    open(clp, path, false, true, true)
}

fn open<T: Transport>(
    clp: &mut Clp<'_, T>,
    path: &JavaString,
    require: bool,
    rebuild: bool,
    replace_filters: bool,
) -> Result<Reader, Fault> {
    let strict = super::hts_records::common(clp)?.validation_stringency == "STRICT";
    reader(clp.ch, path, require, strict, rebuild, replace_filters)
}

// Commands that do their own validation on write still need the same
// Tribble input buffering and the same lookahead on read errors.
pub(crate) struct Variants(Reader);
impl Variants {
    pub(crate) fn open<T: Transport>(
        ch: &mut Channel<T>,
        path: &JavaString,
    ) -> Result<Self, Fault> {
        let inner = reader(ch, path, false, false, false, false)?;
        if inner.getHeader().is_none() {
            return Err(Fault::Internal("missing VCF header".into()));
        }
        Ok(Self(inner))
    }
    pub(crate) fn header(&self) -> &VCFHeader {
        self.0.getHeader().expect("checked VCF header")
    }
    pub(crate) fn iterator(
        &mut self,
    ) -> io::Result<impl Iterator<Item = io::Result<VariantContext>> + '_> {
        Ok(self.0.iterator()?.map(|row| row.map(|r| r.variant)))
    }
    pub(crate) fn close(&mut self) -> io::Result<()> {
        self.0.close()
    }
}

fn reader<T: Transport>(
    ch: &mut Channel<T>,
    path: &JavaString,
    require: bool,
    strict: bool,
    rebuild: bool,
    replace_filters: bool,
) -> Result<Reader, Fault> {
    let codec = Codec {
        inner: VCFCodec::new(),
        strict,
        rebuild,
        replace_filters,
    };
    let uri = runtime::hts_path_uri_string(ch, path)?
        .ok_or_else(|| Fault::Internal("missing input URI".into()))?;
    let uri = uri.to_string_lossy();
    if AbstractFeatureReader::isTabix(&uri, None).map_err(|e| read_error(ch, path, e))? {
        let mut codec = codec;
        let index = TabixReader::new(&uri).map_err(|e| read_error(ch, path, e))?;
        let name = path.to_string_lossy();
        let mut stream = tabix_stream(&name).map_err(|e| read_error(ch, path, e))?;
        // The first fill is inside readHeader. Preserve its exception
        // before the ASCII codec flattens the error to a string.
        if let Err(e) = stream.peek() {
            let cause = read_error(ch, path, e);
            return Err(header_error(ch, path, cause));
        }
        let header = codec
            .makeSourceFromStream(stream)
            .and_then(|mut lines| codec.readHeader(&mut lines))
            .map_err(|e| {
                let cause = read_error(ch, path, e);
                header_error(ch, path, cause)
            })?;
        return Ok(Reader(SourceReader::Indexed(Box::new(Tabix {
            index,
            path: name,
            codec,
            header: header.getHeaderValue().cloned(),
        }))));
    }
    AbstractFeatureReader::getFeatureReaderWithRequirement(&uri, codec, require)
        .map(|r| Reader(SourceReader::Standard(r)))
        .map_err(|e| read_error(ch, path, e))
}

impl Missing {
    fn first<T: Transport>(
        self,
        ch: &mut Channel<T>,
        header: &VCFHeader,
    ) -> Result<(&'static str, String), Fault> {
        let mut history = History::new();
        let (field, keys) = match &self {
            Self::Filters(keys) => ("FILTER", keys),
            Self::Info(keys, _) => ("INFO", keys),
        };
        let ids: Vec<_> = keys
            .iter()
            .map(|k| history.key(Key::Value(Value::str(k))))
            .collect();
        let container = match self {
            // The builder's LinkedHashSet retains the source set's order.
            Self::Filters(_) => history.copy(Source::List(&ids)),
            Self::Info(_, rebuild) => {
                let mut map = history.map(None);
                for id in ids {
                    history.put(map, id)
                }
                // VariantContextBuilder.attributes uses new HashMap and
                // putAll, once at decode and again when rebuilding a site.
                for _ in 0..=usize::from(rebuild) {
                    let next = history.map(None);
                    history.put_all(next, Source::Container(map));
                    map = next;
                }
                map
            }
        };
        history.ask(container);
        let caps = super::hts_records::order_caps(ch)?;
        let answer = functions::orders(ch, &caps, &[history])?;
        answer[0][0]
            .iter()
            .map(|&i| &keys[i as usize])
            .find(|key| match self {
                Self::Filters(_) => !header.hasFilterLine(key),
                Self::Info(_, _) => !header.hasInfoLine(key),
            })
            .map(|key| (field, key.clone()))
            .ok_or_else(|| Fault::Internal("VCF key history mismatch".into()))
    }
}

/// Validate the transformed record just before encoding. A lazy genotype
/// string passes through unchanged and never triggers FORMAT validation.
pub(crate) fn ordered_records<T: Transport>(
    ch: &mut Channel<T>,
    input: &JavaString,
    it: &mut dyn Iterator<Item = io::Result<Row>>,
    header: &VCFHeader,
    out: &mut Output<'_>,
    progress: Option<Progress>,
    mut transform: impl FnMut(VariantContext) -> Result<VariantContext, Fault>,
) -> Result<(), Fault> {
    let next = |ch: &mut Channel<T>| it.next().transpose().map_err(|e| read_error(ch, input, e));
    encode(ch, next, header, out, progress, |ch, row| {
        let vc = transform(row.variant)?;
        if row.strict {
            let missing = if let Some(m) = row.missing {
                Some(m.first(ch, header)?)
            } else if !vc.getGenotypes().isLazyWithData() {
                vc.calcVCFGenotypeKeys(header)
                    .map_err(unmapped)?
                    .into_iter()
                    .find(|k| !header.hasFormatLine(k))
                    .map(|k| ("FORMAT", k))
            } else {
                None
            };
            if let Some((field, key)) = missing {
                let position = runtime::to_string(ch, &Value::Int(vc.getStart()))?;
                let message = JavaString::of(&format!(
                    "Key {key} found in VariantContext field {field} at {}:{position} but this key isn't defined in the VCFHeader.  We require all VCFs to have complete VCF headers by default.",
                    vc.getContig()
                ));
                return Ok((
                    vc,
                    Err(throwable(
                        ch,
                        "java.lang.IllegalStateException",
                        Some(&message),
                        None,
                    )),
                ));
            }
        }
        Ok((vc, Ok(())))
    })
}
