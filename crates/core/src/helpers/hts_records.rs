//! Shared SAM/BAM plumbing for the record commands. The launcher's
//! input-cram check has already opened the local input for reading.
//! Only explicitly scoped traversals may overlap compression. The default uses family 8
//! for compression, as do eligible explicit USE_JDK_DEFLATER streams.

use crate::helpers::hts_pipeline2::{Codec as SpillCodec, spill};
use ruhtsjdk::htsjdk::samtools::util::{
    BlockCompressedStreamConstants as Bgzf, BlockGunzipper, Md5CalculatingOutputStream,
    zip::InflaterFactory,
};
use ruhtsjdk::htsjdk::samtools::{
    BAMFileWriter, Defaults, FactorySamReader, SAMRecord, SAMWriterError, SamReader,
    SamReaderError, SamReaderFactory, SamReaderFactoryError, SortOrder, ValidationStringency,
};
use rupicard_boundary::channel::{Channel, Fault, Transport};
use rupicard_boundary::value::Value;
use rupicard_boundary::wire::JavaString;
use rupicard_spi::arguments::{self, Target};
use rupicard_spi::{bytes, runtime};
use std::fs::File;
use std::io::{self, BufWriter, Write};
use std::path::Path;
use std::sync::Mutex;

use crate::picard::cmdline::command_line_program::{Clp, CommonArguments};
use crate::picard::picard_exception::throwable;

/// Clp has no caps field. Use the same environment and max heap as the
/// launcher when batching a command's container histories.
pub(crate) fn order_caps<T: Transport>(
    ch: &mut Channel<T>,
) -> Result<rupicard_boundary::batch::Caps, Fault> {
    use rupicard_boundary::batch;
    let value = std::env::var_os(batch::ENV);
    let requested = batch::requested(&value.as_deref().into_iter().collect::<Vec<_>>())
        .map_err(Fault::Internal)?;
    Ok(batch::caps(
        requested,
        runtime::memory(ch)?.max.max(0) as u64,
    ))
}

pub(crate) fn field<T: Transport>(
    clp: &mut Clp<'_, T>,
    class: &str,
    key: &str,
) -> Result<Value, Fault> {
    arguments::field_get(clp.ch, Target::Object(clp.carrier), class, key)
}

pub(crate) fn file<T: Transport>(
    clp: &mut Clp<'_, T>,
    class: &str,
    key: &str,
) -> Result<String, Fault> {
    if let Value::File(path) = field(clp, class, key)? {
        return path
            .to_string_exact()
            .ok_or_else(|| Fault::Internal(format!("invalid {key} path")));
    }
    Err(Fault::Internal(format!("missing {key} file")))
}

pub(crate) fn common<T: Transport>(clp: &Clp<'_, T>) -> Result<CommonArguments, Fault> {
    clp.common
        .clone()
        .ok_or_else(|| Fault::Internal("missing common arguments".into()))
}

// Members that the decoder refused. A reader stops at the first one, so
// that there is at most one for each open file.
static REFUSED: Mutex<Vec<Vec<u8>>> = Mutex::new(Vec::new());
const REFUSED_MEMBER: &str = "java.util.zip.DataFormatException: rupicard member ";

fn refuse(member: &[u8]) -> String {
    let mut all = REFUSED.lock().unwrap_or_else(|e| e.into_inner());
    all.push(member.to_vec());
    format!("rupicard member {}", all.len() - 1)
}

fn refused_member(message: &str) -> Option<Vec<u8>> {
    let i: usize = message.split_once(REFUSED_MEMBER)?.1.parse().ok()?;
    let all = REFUSED.lock().unwrap_or_else(|e| e.into_inner());
    all.get(i).cloned()
}

/// Stock's default inflater for BGZF is the one of the Intel GKL.
pub(crate) fn use_intel_inflater() -> Result<(), Fault> {
    BlockGunzipper::setDefaultInflaterFactory(InflaterFactory::new().reportingActualLength(refuse))
        .map_err(|e| Fault::Internal(e.into()))
}

pub(crate) fn exception<T: Transport>(
    ch: &mut Channel<T>,
    class: &str,
    message: Option<String>,
) -> Fault {
    // Several cursors only expose class and message here. The installed
    // inflater reads the refused member again and throws its own exception.
    if let Some(member) = message.as_deref().and_then(refused_member) {
        return match runtime::bgzf_member(ch, &member) {
            Err(fault) => fault,
            Ok(_) => Fault::Internal("only the JVM's inflater reads a BGZF member".into()),
        };
    }
    throwable(
        ch,
        class,
        message.as_deref().map(JavaString::of).as_ref(),
        None,
    )
}

// Opening can traverse several BGZF members before the header is complete.
pub(crate) fn factory_error<T: Transport>(ch: &mut Channel<T>, e: SamReaderFactoryError) -> Fault {
    match e {
        SamReaderFactoryError::Reader(e) => read_error(ch, e),
        e => exception(ch, e.className(), e.getMessage()),
    }
}

pub(crate) fn read_error<T: Transport>(ch: &mut Channel<T>, e: SamReaderError) -> Fault {
    read_fault(ch, &e)
}

const RUNTIME_IO: &str = "htsjdk.samtools.util.RuntimeIOException";

pub(crate) fn read_fault<T: Transport>(ch: &mut Channel<T>, e: &SamReaderError) -> Fault {
    use ruhtsjdk::htsjdk::samtools::util::BlockCompressedInputStream as Stream;
    // BinaryCodec wraps the BGZF short block. Java propagates the
    // FileTruncatedException directly (SamFormatConverter/truncated).
    let mut cause: &dyn std::error::Error = e;
    while let Some(inner) = cause.source() {
        if let Some(io) = inner.downcast_ref::<io::Error>()
            && io.kind() == io::ErrorKind::UnexpectedEof
            && io.to_string().starts_with(Stream::PREMATURE_END_MSG)
        {
            return exception(
                ch,
                "htsjdk.samtools.FileTruncatedException",
                Some(io.to_string()),
            );
        }
        // BlockCompressedInputStream.processNextBlock throws IOException
        // for a partial header. BinaryCodec keeps its own outer message.
        // BAMFileReader.advance also wraps a failed BAI seek, using the
        // IOException's message verbatim in that case.
        if let Some(io) = inner.downcast_ref::<io::Error>()
            && matches!(
                e.className(),
                RUNTIME_IO | "htsjdk.samtools.util.RuntimeEOFException"
            )
        {
            // The partial header is no end of file for BinaryCodec.
            let text = io.to_string();
            let outer = match io.kind() {
                io::ErrorKind::UnexpectedEof
                    if text.starts_with(Stream::INCORRECT_HEADER_SIZE_MSG) =>
                {
                    e.getMessage()
                }
                io::ErrorKind::InvalidInput if text.starts_with("Invalid file pointer: ") => {
                    Some(text.clone())
                }
                _ => {
                    cause = inner;
                    continue;
                }
            };
            let message = JavaString::of(&text);
            let token = match runtime::new_throwable(
                ch,
                "java.io.IOException",
                runtime::Arguments::Message(Some(&message)),
            ) {
                Ok(t) => t,
                Err(f) => return f,
            };
            let fault = throwable(
                ch,
                RUNTIME_IO,
                outer.as_deref().map(JavaString::of).as_ref(),
                Some(&token),
            );
            return runtime::token_release(ch, token.id).err().unwrap_or(fault);
        }
        cause = inner;
    }
    exception(ch, e.className(), e.getMessage())
}

pub(crate) fn write_error<T: Transport>(
    ch: &mut Channel<T>,
    e: SAMWriterError,
    output: &str,
) -> Fault {
    if let Some(f) = spill(ch, &e, SpillCodec::Binary) {
        return f;
    }
    let mut message = e.getMessage();
    // HTSJDK's BAMFileWriter is constructed with Path.toUri() as its
    // display name, while the library uses a path (writer census W05).
    if let Some(text) = &mut message
        && text.starts_with("Alignments added out of order in SAMFileWriterImpl.addAlignment for ")
    {
        let Some((_, tail)) = text.split_once(". Sort order is ") else {
            return exception(ch, e.className(), message);
        };
        match runtime::hts_path_uri_string(ch, &JavaString::of(output)) {
            Ok(Some(uri)) => {
                *text = format!(
                    "Alignments added out of order in SAMFileWriterImpl.addAlignment for {uri}. Sort order is {tail}"
                )
            }
            Ok(None) => (),
            Err(f) => return f,
        }
    }
    exception(ch, e.className(), message)
}

// Both addAlignment and a sorting writer's close can fail in BinaryCodec.
// RuHTSJDK now retains the original I/O error under an indexed write and
// discards the unflushed index buffer. Recreate only the JVM throwable chain.
pub(super) fn binary_error<T: Transport>(
    ch: &mut Channel<T>,
    e: SAMWriterError,
    output: &str,
) -> Fault {
    if let Some(f) = spill(ch, &e, SpillCodec::Binary) {
        return f;
    }
    let mut cause: &dyn std::error::Error = &e;
    while let Some(inner) = cause.source() {
        if let Some(io) = inner.downcast_ref::<io::Error>()
            && io.kind() == io::ErrorKind::FileTooLarge
        {
            let token = match runtime::new_throwable(
                ch,
                "java.io.IOException",
                runtime::Arguments::Message(Some(&JavaString::of("File too large"))),
            ) {
                Ok(t) => t,
                Err(f) => return f,
            };
            let msg = JavaString::of(
                "Write error; BinaryCodec in writemode; streamed file (filename not available)",
            );
            let fault = throwable(
                ch,
                "htsjdk.samtools.util.RuntimeIOException",
                Some(&msg),
                Some(&token),
            );
            if let Err(f) = runtime::token_release(ch, token.id) {
                return f;
            }
            if e.className() == "htsjdk.samtools.SAMException"
                && let Some(msg) = e.getMessage()
                && msg.starts_with("Exception when processing alignment for BAM index ")
            {
                return index_failure(ch, &msg, fault);
            }
            return fault;
        }
        cause = inner;
    }
    write_error(ch, e, output)
}

pub(super) fn index_failure<T: Transport>(
    ch: &mut Channel<T>,
    message: &str,
    cause: Fault,
) -> Fault {
    let Fault::Thrown(token) = cause else {
        return cause;
    };
    let fault = throwable(
        ch,
        "htsjdk.samtools.SAMException",
        Some(&JavaString::of(message)),
        Some(&token),
    );
    runtime::token_release(ch, token.id).err().unwrap_or(fault)
}

/// The caller owns the foreground thread. Reserve one more for RuHTSJDK's
/// two-block BAM reader and at most two for the pinned compressor.
pub(crate) fn threads() -> u8 {
    std::thread::available_parallelism().map_or(1, |n| n.get().min(4) as u8)
}

pub(crate) fn pipeline_reader<T: Transport>(
    ch: &mut Channel<T>,
    input: &str,
    policy: &str,
) -> Result<FactorySamReader<'static>, Fault> {
    let policy = ValidationStringency::valueOf(policy).map_err(Fault::Internal)?;
    super::hts_pipeline2::open_file(
        ch,
        super::hts_pipeline2::factory().setValidationStringency(policy),
        input,
    )
}

pub(crate) fn open<T: Transport>(
    ch: &mut Channel<T>,
    input: &str,
    policy: &str,
) -> Result<FactorySamReader<'static>, Fault> {
    let policy = ValidationStringency::valueOf(policy).map_err(Fault::Internal)?;
    SamReaderFactory::makeDefault()
        .setValidationStringency(policy)
        .open(input)
        .map_err(|e| factory_error(ch, e))
}

/// HTSJDK's DeflaterFactory logs once on the first use in the JVM.
/// The native writer uses the same libdeflate on the pinned platform.
pub(crate) fn log_deflater<T: Transport>(ch: &mut Channel<T>) -> Result<(), Fault> {
    runtime::log(
        ch,
        "htsjdk.samtools.util.zip.DeflaterFactory",
        runtime::Level::Info,
        None,
        &[Value::Str(JavaString::of(
            "libdeflate is available; using libdeflate for DEFLATE compression.",
        ))],
    )?;
    ch.flush()
}

/// Replay HTSJDK BlockCompressedOutputStream.writeGzipBlock's BinaryCodec
/// calls into the file buffer. An abandoned BAM or VCF can end between any
/// two calls (see CMD-partial's stock sweep). The terminator is separate.
pub(super) fn write_bgzf_member(out: &mut impl Write, block: &[u8]) -> io::Result<()> {
    if block.len() < Bgzf::BLOCK_HEADER_LENGTH + Bgzf::BLOCK_FOOTER_LENGTH {
        return Err(io::Error::other("incomplete BGZF member"));
    }
    let mut start = 0;
    let footer = block.len() - Bgzf::BLOCK_FOOTER_LENGTH;
    for end in [
        1,
        2,
        3,
        4,
        8,
        9,
        10,
        12,
        13,
        14,
        16,
        18,
        footer,
        footer + 4,
        block.len(),
    ] {
        out.write_all(&block[start..end])?;
        start = end;
    }
    Ok(())
}

pub(super) struct Blocks {
    out: BufWriter<File>,
    digest: Option<Md5CalculatingOutputStream<io::Sink>>,
}

impl Blocks {
    fn new(file: File, output: &str, md5: bool) -> Self {
        let out = BufWriter::with_capacity(Defaults::BUFFER_SIZE as usize, file);
        let digest = md5.then(|| {
            Md5CalculatingOutputStream::new(io::sink(), Some(Path::new(&format!("{output}.md5"))))
        });
        Self { out, digest }
    }
}

impl Write for Blocks {
    fn write(&mut self, block: &[u8]) -> io::Result<usize> {
        if block == Bgzf::EMPTY_GZIP_BLOCK {
            self.out.write_all(block)?;
            self.out.flush()?;
            if let Some(md5) = self.digest.as_mut() {
                md5.write(block)?;
                md5.close()?;
            }
        } else {
            write_bgzf_member(&mut self.out, block)?;
            if let Some(md5) = self.digest.as_mut() {
                md5.write(block)?;
            }
        }
        Ok(block.len())
    }

    fn flush(&mut self) -> io::Result<()> {
        self.out.flush()
    }
}

enum Backend {
    Libdeflate(Box<BAMFileWriter<'static>>),
    Factory(Box<super::hts_svc::Bam>),
}

pub(crate) struct Writer {
    bam: Backend,
}

pub(super) fn earlier_write<T: Transport, R>(
    ch: &mut Channel<T>,
    prior: Result<(), Fault>,
    result: Result<R, Fault>,
) -> Result<R, Fault> {
    if let Err(prior) = prior {
        match result {
            Err(Fault::Thrown(token)) => runtime::token_release(ch, token.id)?,
            Err(f @ Fault::Internal(_)) => return Err(f),
            Err(Fault::InvalidInput(_)) | Ok(_) => (),
        }
        return Err(prior);
    }
    result
}

impl Writer {
    pub(crate) fn add_owned<T: Transport>(
        &mut self,
        ch: &mut Channel<T>,
        mut rec: SAMRecord,
        output: &str,
    ) -> Result<(), Fault> {
        match &mut self.bam {
            Backend::Factory(bam) => bam.add_owned(ch, rec, output),
            _ => self.add(ch, &mut rec, output),
        }
    }

    /// Only for a single stream with no interleaved writes or warnings.
    /// The caller fences progress reports with sync. On a later read, sort
    /// or encode failure, an earlier output failure still takes precedence.
    pub(crate) fn pipeline<T: Transport, R>(
        &mut self,
        ch: &mut Channel<T>,
        output: &str,
        opts: &CommonArguments,
        run: impl FnOnce(&mut Channel<T>, &mut Self) -> Result<R, Fault>,
    ) -> Result<R, Fault> {
        self.begin_pipeline(opts);
        let result = run(ch, self);
        self.finish_pipeline(ch, output, result)
    }

    // A splitter changes the active writer within a single iterator. Each
    // shard must finish (including on failure) before opening its successor.
    pub(crate) fn begin_pipeline(&mut self, opts: &CommonArguments) {
        if let Backend::Factory(bam) = &mut self.bam
            && opts.validation_stringency != "LENIENT"
        {
            bam.enable_pipeline(threads().saturating_sub(2));
        }
    }

    pub(crate) fn finish_pipeline<T: Transport, R>(
        &mut self,
        ch: &mut Channel<T>,
        output: &str,
        result: Result<R, Fault>,
    ) -> Result<R, Fault> {
        if let Backend::Factory(bam) = &mut self.bam {
            let prior = bam.end_pipeline(ch, output);
            return earlier_write(ch, prior, result);
        }
        result
    }

    pub(crate) fn sync<T: Transport>(
        &mut self,
        ch: &mut Channel<T>,
        output: &str,
    ) -> Result<(), Fault> {
        if let Backend::Factory(bam) = &mut self.bam {
            bam.sync(ch, output)?;
        }
        Ok(())
    }

    /// Picard skips close after a failed copy. Drop the Java reference,
    /// but leave the unfinished file and index buffers untouched.
    pub(crate) fn abandon<T: Transport>(mut self, ch: &mut Channel<T>) -> Result<(), Fault> {
        let result = match &mut self.bam {
            Backend::Libdeflate(_) => Ok(()),
            Backend::Factory(bam) => bam.release(ch),
        };
        std::mem::forget(self);
        result
    }

    pub(crate) fn close<T: Transport>(
        &mut self,
        ch: &mut Channel<T>,
        output: &str,
    ) -> Result<(), Fault> {
        match &mut self.bam {
            Backend::Libdeflate(bam) => bam.close().map_err(|e| binary_error(ch, e, output)),
            Backend::Factory(bam) => bam.close(ch, output),
        }
    }

    pub(crate) fn shared_header(
        &self,
    ) -> Option<std::sync::Arc<ruhtsjdk::htsjdk::samtools::SAMFileHeader>> {
        match &self.bam {
            Backend::Libdeflate(bam) => bam.getSharedHeader(),
            Backend::Factory(bam) => bam.shared_header(),
        }
    }

    /// For records that a sorter has already put in order.
    pub(crate) fn set_sort_order_checking<T: Transport>(
        &mut self,
        ch: &mut Channel<T>,
        check: bool,
        output: &str,
    ) -> Result<(), Fault> {
        match &mut self.bam {
            Backend::Libdeflate(bam) => bam.setSortOrderChecking(check),
            Backend::Factory(bam) => bam.set_sort_order_checking(check),
        }
        .map_err(|e| write_error(ch, e, output))
    }

    pub(crate) fn add<T: Transport>(
        &mut self,
        ch: &mut Channel<T>,
        rec: &mut SAMRecord,
        output: &str,
    ) -> Result<(), Fault> {
        match &mut self.bam {
            Backend::Libdeflate(bam) => bam
                .addAlignmentMut(rec)
                .map_err(|e| binary_error(ch, e, output)),
            Backend::Factory(bam) => bam.add(ch, rec, output),
        }
    }
}

/// Only after a failed native create. On pinned Temurin 17 the BufferedWriter
/// operation calls Files.newOutputStream(path) (observed on both a directory
/// and a denied file). This supplies the original FileSystemException token
/// without reopening an output on any successful path.
pub(crate) fn open_error<T: Transport>(ch: &mut Channel<T>, output: &str) -> Fault {
    let path = JavaString::of(output);
    match bytes::write_text(ch, bytes::Write::BufferedWriter, &path, &[]) {
        Err(Fault::Thrown(cause)) => {
            let uri = match runtime::hts_path_uri_string(ch, &path) {
                Ok(Some(uri)) => uri,
                Ok(None) => return Fault::Internal("missing output URI".into()),
                Err(f) => return f,
            };
            let message = JavaString::of(&format!("Error opening file: {uri}"));
            let fault = throwable(
                ch,
                "htsjdk.samtools.util.RuntimeIOException",
                Some(&message),
                Some(&cause),
            );
            if let Err(f) = runtime::token_release(ch, cause.id) {
                return f;
            }
            fault
        }
        Err(f) => f,
        Ok(()) => Fault::Internal("failed output open succeeded on retry".into()),
    }
}

pub(crate) fn writer<T: Transport>(
    ch: &mut Channel<T>,
    reader: &FactorySamReader<'_>,
    output: &str,
    opts: &CommonArguments,
) -> Result<Writer, Fault> {
    let header = reader
        .getSharedFileHeader()
        .ok_or_else(|| Fault::Internal("missing SAM header".into()))?;
    writer_with_header(ch, header, output, opts)
}

/// The splitter keeps a shared header while the iterator borrows its reader.
pub(crate) fn writer_with_header<T: Transport>(
    ch: &mut Channel<T>,
    header: std::sync::Arc<ruhtsjdk::htsjdk::samtools::SAMFileHeader>,
    output: &str,
    opts: &CommonArguments,
) -> Result<Writer, Fault> {
    configured_writer(ch, header, output, opts, true, true, None)
}

/// Use the same file, digest and error handling for presorted and sorting
/// writers. Only the first libdeflate stream in a command logs its selection.
pub(crate) fn configured_writer<T: Transport>(
    ch: &mut Channel<T>,
    header: std::sync::Arc<ruhtsjdk::htsjdk::samtools::SAMFileHeader>,
    output: &str,
    opts: &CommonArguments,
    presorted: bool,
    first: bool,
    directory: Option<&Path>,
) -> Result<Writer, Fault> {
    let file = File::create(output).map_err(|_| open_error(ch, output))?;
    let blocks = Blocks::new(file, output, opts.create_md5_file);
    // Family 8 uses the factory installed by the command template,
    // including HTSJDK's default for explicit USE_JDK_DEFLATER. Leave
    // non-default levels and subsequent writers on the original path.
    if !opts.use_jdk_deflater
        || (presorted
            && first
            && !opts.create_index
            && opts.compression_level == 5
            && opts.validation_stringency != "LENIENT"
            && threads() >= 3)
    {
        let bam =
            super::hts_svc::Bam::open(ch, header, output, opts, blocks, presorted, directory)?;
        return Ok(Writer {
            bam: Backend::Factory(Box::new(bam)),
        });
    }
    if first {
        log_deflater(ch)?;
    }
    let fail = |e| write_error(ch, e, output);
    let mut writer = BAMFileWriter::withCompressionLevel(
        blocks,
        Some(Path::new(output)),
        opts.compression_level,
    )
    .map_err(fail)?;
    let init = (|| {
        if let Some(limit) = opts.max_records_in_ram {
            writer.setMaxRecordsInRam(limit)?;
        }
        writer.setTempDirectory(directory);
        writer.setSortOrder(header.getSortOrder(), presorted)?;
        writer.setSharedHeader(header)?;
        if opts.create_index && writer.getSortOrder() == Some(SortOrder::coordinate) {
            writer.enableBamIndexConstruction()?;
        }
        Ok(())
    })();
    if let Err(e) = init {
        std::mem::forget(writer);
        return Err(write_error(ch, e, output));
    }
    Ok(Writer {
        bam: Backend::Libdeflate(Box::new(writer)),
    })
}

/// Mirror the two checks preceding the reader factory. INPUT readability
/// is enforced at launch. IOUtil checks OUTPUT even on a bad input header.
pub(crate) fn paths<T: Transport>(
    clp: &mut Clp<'_, T>,
    class: &str,
) -> Result<(String, String), Fault> {
    let input = file(clp, class, "INPUT")?;
    let output = file(clp, class, "OUTPUT")?;
    bytes::assert_file_is_writable(clp.ch, &JavaString::of(&output))?;
    Ok((input, output))
}

/// AbstractProgressLogger counts backwards steps on one contig, cumulatively.
/// Save just the location and the name needed at the reporting boundary.
/// All JVM formatting and logging takes place once per million records.
pub(crate) struct Progress {
    start: i64,
    last: Option<i64>,
    pub(crate) count: i64,
    backwards: i64,
    chrom: String,
    pos: i32,
}

impl Progress {
    pub(crate) fn new<T: Transport>(ch: &mut Channel<T>) -> Result<Self, Fault> {
        Ok(Self {
            start: runtime::now(ch)?.0,
            last: None,
            count: 0,
            backwards: 0,
            chrom: String::new(),
            pos: 0,
        })
    }

    pub(crate) fn add<T: Transport>(
        &mut self,
        ch: &mut Channel<T>,
        class: &str,
        writer: &mut Writer,
        output: &str,
        rec: SAMRecord,
    ) -> Result<(), Fault> {
        let name = self.observe(&rec);
        writer.add_owned(ch, rec, output)?;
        self.sync_before_record(ch, writer, output)?;
        self.advance(ch, class, "Processed", name)
    }

    pub(crate) fn sync_before_record<T: Transport>(
        &self,
        ch: &mut Channel<T>,
        writer: &mut Writer,
        output: &str,
    ) -> Result<(), Fault> {
        if self.last.is_none() || self.count % 1_000_000 == 999_999 {
            writer.sync(ch, output)?;
        }
        Ok(())
    }

    pub(crate) fn record<T: Transport>(
        &mut self,
        ch: &mut Channel<T>,
        class: &str,
        verb: &str,
        rec: &SAMRecord,
    ) -> Result<(), Fault> {
        let name = self.observe(rec);
        self.advance(ch, class, verb, name)
    }

    /// Keep just the progress fields when the sorter takes ownership.
    /// Call advance only after a successful add, in the original log order.
    pub(crate) fn observe(&mut self, rec: &SAMRecord) -> Option<String> {
        let chrom = rec.getReferenceName();
        let pos = rec.getAlignmentStart();
        if chrom != self.chrom {
            self.chrom.clear();
            self.chrom.push_str(chrom);
        } else if chrom != "*" && pos < self.pos {
            self.backwards += 1;
        }
        self.pos = pos;
        if self.count % 1_000_000 == 999_999 && self.backwards > 1000 {
            rec.getReadName().map(str::to_owned)
        } else {
            None
        }
    }

    pub(crate) fn advance<T: Transport>(
        &mut self,
        ch: &mut Channel<T>,
        class: &str,
        verb: &str,
        name: Option<String>,
    ) -> Result<(), Fault> {
        const N: i64 = 1_000_000;
        let report = self.count % N == N - 1;
        if self.last.is_none() {
            self.last = Some(runtime::now(ch)?.0);
        }
        self.count = self.count.wrapping_add(1);
        if report {
            let now = runtime::now(ch)?.0;
            let period = (now - self.last.replace(now).unwrap_or(now)) / 1000;
            let sec = (now - self.start) / 1000;
            let elapsed = runtime::format(
                ch,
                "%02d:%02d:%02d",
                &[
                    Value::Long(sec / 3600),
                    Value::Long(sec / 60 % 60),
                    Value::Long(sec % 60),
                ],
            )?;
            let mut number = |v| runtime::decimal_format(ch, "#,###", v as f64);
            let mut location = if self.chrom == "*" {
                "*/*".to_string()
            } else {
                format!("{}:{}", self.chrom, number(i64::from(self.pos))?)
            };
            if let Some(name) = name {
                location.push_str(".  Last read name: ");
                location.push_str(&name);
            }
            let msg = format!(
                "{verb} {:>13} records.  Elapsed time: {elapsed}s.  Time for last {}: {:>4}s.  Last read position: {location}",
                number(self.count)?.to_string_lossy(),
                number(N)?,
                number(period)?.to_string_lossy()
            );
            runtime::log(
                ch,
                class,
                runtime::Level::Info,
                None,
                &[Value::Str(JavaString::of(&msg))],
            )?;
            ch.flush()?;
        }
        Ok(())
    }
}
// Shared file options for standalone tools. A writer owns its stream and any
// sorting runs. Request the index on this writer so offsets refer to the output.
use crate::picard::cmdline::command_line_program::{NativeResult, check_files};
use ruhtsjdk::htsjdk::samtools::{
    SAMFileHeader, SAMFileWriter, SAMFileWriterFactory, SamReaderType,
};

#[derive(Clone, Debug)]
pub struct AlignmentIo {
    pub reference: Option<std::path::PathBuf>,
    pub policy: String,
    pub index: bool,
    pub md5: bool,
    pub compression: i32,
    pub max_records: Option<i32>,
    pub tmp: Option<std::path::PathBuf>,
}
impl Default for AlignmentIo {
    fn default() -> Self {
        Self {
            reference: None,
            policy: "STRICT".to_owned(),
            index: false,
            md5: false,
            compression: 5,
            max_records: Some(500_000),
            tmp: None,
        }
    }
}
impl AlignmentIo {
    pub(crate) fn from_clp<T: Transport>(clp: &mut Clp<'_, T>) -> Result<Self, Fault> {
        let opts = common(clp)?;
        Ok(Self {
            reference: clp
                .reference_sequence
                .as_ref()
                .map(|x| x.to_string_lossy().into()),
            policy: opts.validation_stringency,
            index: opts.create_index,
            md5: opts.create_md5_file,
            compression: opts.compression_level,
            max_records: opts.max_records_in_ram,
            tmp: clp.tmp_dir.last().map(|x| x.to_string_lossy().into()),
        })
    }
    pub fn check(&self, input: &str, output: &str) -> NativeResult<()> {
        let mut inputs = vec![input];
        inputs.extend(self.reference.as_deref().and_then(Path::to_str));
        check_files(&inputs, Some(output))?;
        if self.md5 {
            check_files(&inputs, Some(&format!("{output}.md5")))?;
        }
        if self.index && !output.ends_with(".sam") {
            let side = if let Some(base) = output.strip_suffix(".bam") {
                format!("{base}.bai")
            } else {
                format!("{output}.bai")
            };
            check_files(&inputs, Some(&side))?;
        }
        if let Some(dir) = &self.tmp {
            let _ = std::fs::create_dir_all(dir);
        }
        Ok(())
    }
    pub fn reader(&self, input: &str) -> NativeResult<FactorySamReader<'static>> {
        let mut factory = SamReaderFactory::makeDefault();
        factory.setValidationStringency(ValidationStringency::valueOf(&self.policy)?);
        factory.referenceSequenceNullable(self.reference.as_deref())?;
        Ok(factory.open(input)?)
    }
    pub fn writer(
        &self,
        header: impl Into<std::sync::Arc<SAMFileHeader>>,
        presorted: bool,
        output: &str,
    ) -> NativeResult<Box<dyn SAMFileWriter>> {
        self.choose_writer(header.into(), presorted, output, true)
    }
    pub(crate) fn sam_or_bam_writer(
        &self,
        header: std::sync::Arc<SAMFileHeader>,
        presorted: bool,
        output: &str,
    ) -> NativeResult<Box<dyn SAMFileWriter>> {
        self.choose_writer(header, presorted, output, false)
    }
    fn choose_writer(
        &self,
        header: std::sync::Arc<SAMFileHeader>,
        presorted: bool,
        output: &str,
        allow_cram: bool,
    ) -> NativeResult<Box<dyn SAMFileWriter>> {
        let path = Path::new(output);
        let name = path.file_name().and_then(|s| s.to_str());
        if !SamReaderType::SAM_TYPE.hasValidFileExtension(name)
            && !(allow_cram && SamReaderType::CRAM_TYPE.hasValidFileExtension(name))
        {
            // The factory selects BAM for unrecognized file names too.
            let file = File::create(path)?;
            let index = self.index
                && file.metadata()?.is_file()
                && header.getSortOrder() == SortOrder::coordinate;
            let blocks = Blocks::new(file, output, self.md5);
            let mut w = BAMFileWriter::withCompressionLevel(
                PendingBam(Some(blocks)),
                Some(path),
                self.compression,
            )?;
            w.setSortOrder(header.getSortOrder(), presorted)?;
            if let Some(n) = self.max_records {
                w.setMaxRecordsInRam(n)?;
            }
            if let Some(tmp) = self.tmp.as_deref() {
                w.setTempDirectory(Some(tmp));
            }
            w.setSharedHeader(header)?;
            if index {
                w.enableBamIndexConstruction()?;
            }
            return Ok(Box::new(w));
        }
        let mut factory = SAMFileWriterFactory::new();
        factory
            .setCreateIndex(self.index)
            .setCreateMd5File(self.md5)
            .setCompressionLevel(self.compression)
            .setTempDirectory(self.tmp.as_deref());
        if let Some(n) = self.max_records {
            factory.setMaxRecordsInRam(n);
        }
        if SamReaderType::SAM_TYPE.hasValidFileExtension(name) {
            let file = File::create(output)?;
            let digest = self.md5.then(|| {
                Md5CalculatingOutputStream::new(
                    io::sink(),
                    Some(Path::new(&format!("{output}.md5"))),
                )
            });
            let stream = SamStream(Rc::new(RefCell::new(Some(SamSink { file, digest }))));
            let writer = factory.makeSAMWriterBorrowed(header, presorted, stream.clone())?;
            return Ok(Box::new(TextWriter { writer, stream }));
        }
        Ok(Box::new(factory.makeWriter(
            header,
            presorted,
            output,
            self.reference.as_deref(),
        )?))
    }
}

// HTSJDK leaves buffered bytes unwritten when parsing aborts before close.
// A normal close explicitly flushes the BGZF terminator in Blocks::write.
// See BioCode-Commons/RuHTSJDK#14.
struct PendingBam(Option<Blocks>);

impl Write for PendingBam {
    fn write(&mut self, b: &[u8]) -> io::Result<usize> {
        self.0.as_mut().expect("active BAM stream").write(b)
    }
    fn flush(&mut self) -> io::Result<()> {
        self.0.as_mut().expect("active BAM stream").flush()
    }
}

impl Drop for PendingBam {
    fn drop(&mut self) {
        if let Some(blocks) = self.0.take() {
            // Close the file without BufWriter's implicit flush on drop.
            drop(blocks.out.into_parts());
        }
    }
}
#[cfg(test)]
#[test]
fn failed_bam_copy_discards_only_pending_bytes() -> NativeResult<()> {
    use crate::picard::sam::sam_format_converter::SamFormatConverter;
    use std::fs;
    let root = std::env::temp_dir().join(format!(
        "rupicard-writer-{}-{}",
        std::process::id(),
        std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)?
            .as_nanos()
    ));
    fs::create_dir(&root)?;
    let input = root.join("in.sam");
    let out = root.join("out.bam");
    let copy = || {
        SamFormatConverter::doWork(
            input.to_str().unwrap(),
            out.to_str().unwrap(),
            &AlignmentIo::default(),
        )
    };
    let mut file = File::create_new(&input)?;
    writeln!(file, "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:t\tLN:5000")?;
    let (seq, qual) = ("A".repeat(100), "I".repeat(100));
    for n in 0..1000 {
        writeln!(
            file,
            "q{n}\t0\tt\t{}\t60\t100M\t*\t0\t0\t{seq}\t{qual}",
            n + 1
        )?;
    }
    file.flush()?;
    copy()?;
    let good = fs::read(&out)?;
    assert!(good.len() > Bgzf::EMPTY_GZIP_BLOCK.len() && good.ends_with(&Bgzf::EMPTY_GZIP_BLOCK));
    writeln!(file, "bad\t4\t*\t0\t20\t*\t*\t0\t0\tG\tI")?;
    drop(file);
    assert!(copy().is_err());
    assert_eq!(fs::metadata(&out)?.len(), 0);
    let mut stream = PendingBam(Some(Blocks::new(
        File::create(&out)?,
        out.to_str().unwrap(),
        false,
    )));
    let len = usize::from(u16::from_le_bytes([good[16], good[17]])) + 1;
    let member = &good[..len];
    stream.write_all(member)?;
    stream.flush()?;
    stream.write_all(member)?;
    drop(stream);
    assert_eq!(fs::read(&out)?, member);
    fs::remove_file(input)?;
    fs::remove_file(out)?;
    fs::remove_dir(root)?;
    Ok(())
}

// A failed command must not flush pending records during destruction.
// RuHTSJDK 8ff85f6 drains AsciiWriter on drop even without close(). Keep
// completed buffer writes and the explicit header flush, then disable the
// stream before a failed writer is dropped. Only close finalizes the MD5.
use ruhtsjdk::htsjdk::samtools::{FactorySAMFileWriter, util::ProgressLoggerInterface};
use std::{cell::RefCell, rc::Rc};

struct SamSink {
    file: File,
    digest: Option<Md5CalculatingOutputStream<io::Sink>>,
}
#[derive(Clone)]
struct SamStream(Rc<RefCell<Option<SamSink>>>);
impl Write for SamStream {
    fn write(&mut self, bytes: &[u8]) -> io::Result<usize> {
        let mut slot = self.0.borrow_mut();
        let sink = slot.as_mut().ok_or(io::ErrorKind::BrokenPipe)?;
        sink.file.write_all(bytes)?;
        if let Some(digest) = &mut sink.digest {
            digest.write(bytes)?;
        }
        Ok(bytes.len())
    }
    fn flush(&mut self) -> io::Result<()> {
        self.0
            .borrow_mut()
            .as_mut()
            .ok_or(io::ErrorKind::BrokenPipe)?
            .file
            .flush()
    }
}
struct TextWriter {
    writer: FactorySAMFileWriter<'static>,
    stream: SamStream,
}
impl Drop for TextWriter {
    fn drop(&mut self) {
        self.stream.0.borrow_mut().take();
    }
}
#[allow(non_snake_case)]
impl SAMFileWriter for TextWriter {
    fn getFileHeader(&self) -> Option<&SAMFileHeader> {
        self.writer.getFileHeader()
    }
    fn addAlignment(&mut self, record: SAMRecord) -> Result<(), SAMWriterError> {
        self.writer.addAlignment(record)
    }
    fn setProgressLogger(&mut self, logger: Option<Box<dyn ProgressLoggerInterface + Send>>) {
        self.writer.setProgressLogger(logger);
    }
    fn setSortOrderChecking(&mut self, check: bool) -> Result<(), SAMWriterError> {
        self.writer.setSortOrderChecking(check)
    }
    fn close(&mut self) -> Result<(), SAMWriterError> {
        self.writer.close()?;
        if let Some(mut digest) = self.stream.0.borrow_mut().take().and_then(|s| s.digest) {
            digest.close()?;
        }
        Ok(())
    }
}

#[test]
fn failed_sam_gather_keeps_flushed_header_only() -> NativeResult<()> {
    use crate::picard::sam::gather_bam_files::GatherBamFiles;
    let dir = std::env::temp_dir().join(format!(
        "rupicard-text-{}-{}",
        std::process::id(),
        std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)?
            .as_nanos()
    ));
    std::fs::create_dir(&dir)?;
    let input = dir.join("part.sam");
    let output = dir.join("out.sam");
    let header = "@HD\tVN:1.6\tSO:queryname\n";
    std::fs::write(
        &input,
        format!("{header}A\t4\t*\t0\t0\t*\t*\t0\t0\tA\tI\nB\t4\t*\t0\t0\t*\t*\t0\t0\tT\tI\n"),
    )?;
    let src = input.to_str().unwrap().to_owned();
    let config = AlignmentIo {
        md5: true,
        ..Default::default()
    };
    let gather =
        |parts: &[String]| GatherBamFiles::doWork(parts, output.to_str().unwrap(), &config);
    let err = gather(&[src.clone(), src.clone()]).unwrap_err();
    assert!(err.to_string().contains("out of order"));
    assert_eq!(std::fs::read_to_string(&output)?, header);
    assert!(!dir.join("out.sam.md5").exists());
    gather(&[src])?;
    assert_eq!(std::fs::read(&input)?, std::fs::read(&output)?);
    assert_eq!(std::fs::metadata(dir.join("out.sam.md5"))?.len(), 32);
    std::fs::remove_dir_all(&dir)?;
    Ok(())
}
