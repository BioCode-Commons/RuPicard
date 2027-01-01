//! Shared SAM/BAM plumbing for the record commands. The launcher's
//! input-cram check has already opened the local input for reading.
//! Only explicitly scoped traversals may overlap compression. The default uses family 8
//! for compression, as do eligible explicit USE_JDK_DEFLATER streams.

use ruhtsjdk::htsjdk::samtools::util::{
    BlockCompressedOutputStream, BlockCompressedStreamConstants as Bgzf, BlockGunzipper, IOUtil,
    Log, Md5CalculatingOutputStream, zip::InflaterFactory,
};
use ruhtsjdk::htsjdk::samtools::{
    BAMFileWriter, Defaults, FactorySamReader, SAMRecord, SAMWriterError, SamInputResource,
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

/// Set the process-wide BGZF inflater for a single native CLI invocation.
/// Picard installs Intel's factory unless USE_JDK_INFLATER is set. Keep
/// HTSJDK's standalone default and restore any prior embedding configuration.
pub fn native_inflater(use_jdk: bool) -> NativeResult<impl Drop> {
    struct Restore(InflaterFactory);
    impl Drop for Restore {
        fn drop(&mut self) {
            let _ = BlockGunzipper::setDefaultInflaterFactory(self.0);
        }
    }
    let previous = Restore(BlockGunzipper::getDefaultInflaterFactory());
    let factory = if use_jdk {
        InflaterFactory::new()
    } else {
        InflaterFactory::forIntelCompatibility()
    };
    BlockGunzipper::setDefaultInflaterFactory(factory)?;
    Ok(previous)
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

/// The caller owns the foreground thread. Reserve one more for RuHTSJDK's
/// two-block BAM reader and at most two for the pinned compressor.
pub(crate) fn threads() -> u8 {
    std::thread::available_parallelism().map_or(1, |n| n.get().min(4) as u8)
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
#[derive(Clone, Copy)]
enum OutputCheck {
    All,
    DeferDirectories,
    AliasesOnly,
}

// These native commands surface the exception class as well as its detail.
// Keep unrelated errors and previously wrapped Java exceptions unchanged.
pub(crate) fn alignment_error(
    e: Box<dyn std::error::Error>,
    md5_output: Option<&str>,
) -> Box<dyn std::error::Error> {
    use ruhtsjdk::htsjdk::samtools::{SAMException, util::IOUtilError};
    use rupicard_jdk::java::lang::throwable::JavaException;

    let (class, detail) = if let Some(v) = e.downcast_ref::<IOUtilError>() {
        (v.className(), Some(v.getMessage().to_owned()))
    } else if let Some(v) = e.downcast_ref::<SamReaderFactoryError>() {
        let detail = v.getMessage();
        let class = if matches!(
            v,
            SamReaderFactoryError::Reader(SamReaderError::Indexing(_))
        ) && detail
            .as_deref()
            .is_some_and(|text| text.starts_with("File is not a supported reference file type: "))
        {
            "java.lang.IllegalArgumentException"
        } else {
            v.className()
        };
        (class, detail)
    } else if let Some(v) = e.downcast_ref::<SamReaderError>() {
        (v.className(), v.getMessage())
    } else if let Some(v) = e.downcast_ref::<SAMWriterError>() {
        let mut message = v.getMessage();
        // The native text writer owns a separate MD5 stream. Java's
        // SAMTextWriter.finish includes the NIO class when closing it.
        // BAM wraps the same cause with its detail alone.
        if let SAMWriterError::Io(error) = v
            && error.get_ref().is_some_and(|cause| {
                cause.is::<ruhtsjdk::htsjdk::samtools::util::RuntimeIOException>()
            })
            && md5_output.is_some_and(|path| {
                SamReaderType::SAM_TYPE
                    .hasValidFileExtension(Path::new(path).file_name().and_then(|p| p.to_str()))
            })
        {
            let cause = match error.kind() {
                io::ErrorKind::PermissionDenied => "java.nio.file.AccessDeniedException",
                io::ErrorKind::NotFound => "java.nio.file.NoSuchFileException",
                _ => "java.nio.file.FileSystemException",
            };
            message = message.map(|text| format!("{cause}: {text}"));
        }
        (v.className(), message)
    } else if let Some(v) = e.downcast_ref::<SAMException>() {
        (v.getClassName(), v.getMessage().map(str::to_owned))
    } else {
        return e;
    };
    JavaException {
        class,
        message: detail.map(Into::into),
    }
    .into()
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
        self.check_paths(input, output, OutputCheck::All)
    }
    pub(crate) fn check_conversion(&self, input: &str, output: &str) -> NativeResult<()> {
        let mode = if output.ends_with(".bam") {
            OutputCheck::DeferDirectories
        } else {
            OutputCheck::All
        };
        self.check_paths(input, output, mode)
    }
    pub(crate) fn check_writer_aliases(&self, input: &str, output: &str) -> NativeResult<()> {
        self.check_paths(input, output, OutputCheck::AliasesOnly)
    }
    fn check_paths(&self, input: &str, output: &str, mode: OutputCheck) -> NativeResult<()> {
        let mut inputs = vec![input];
        inputs.extend(self.reference.as_deref().and_then(Path::to_str));
        let aliases_only = matches!(mode, OutputCheck::AliasesOnly);
        if aliases_only {
            crate::picard::cmdline::command_line_program::check_output_alias(&inputs, output)?;
        } else {
            check_files(&inputs, Some(output))?;
        }
        let sidecar = |path: &str| {
            // SamFormatConverter opens a BAM before its index and writes
            // the MD5 on close. An existing sidecar directory must fail at
            // that step. Retain input and reference alias protection.
            if aliases_only
                || matches!(mode, OutputCheck::DeferDirectories) && Path::new(path).is_dir()
            {
                crate::picard::cmdline::command_line_program::check_output_alias(&inputs, path)
            } else {
                check_files(&inputs, Some(path))
            }
        };
        if self.md5 {
            sidecar(&format!("{output}.md5"))?;
        }
        if self.index && !output.ends_with(".sam") {
            let side = if let Some(base) = output.strip_suffix(".bam") {
                format!("{base}.bai")
            } else {
                format!("{output}.bai")
            };
            sidecar(&side)?;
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
    /// Opt in only for SortSam on a fresh regular BAM. Other tools,
    /// streams and overwrites keep the synchronous writer.
    pub(crate) fn sort_writer(
        &self,
        header: SAMFileHeader,
        output: &str,
        workers: usize,
    ) -> NativeResult<Box<dyn SAMFileWriter>> {
        if workers < 2
            || !(header.getSortOrder() == SortOrder::queryname
                || header.getSortOrder() == SortOrder::coordinate)
            || !output.ends_with(".bam")
            || !std::fs::symlink_metadata(output)
                .is_err_and(|e| e.kind() == io::ErrorKind::NotFound)
        {
            return self.writer(header, false, output);
        }
        let mut writer = self
            .open_bam(header.into(), false, output)
            .map_err(|e| e as Box<dyn std::error::Error>)?;
        if std::fs::symlink_metadata(output).is_ok_and(|m| m.is_file()) {
            writer.parallel_sorted_output(workers);
        }
        Ok(Box::new(writer))
    }
    /// A coordinate re-sort after fixing mates uses a private BAM spill
    /// codec. Keep ordinary sort settings, including the user RAM limit.
    pub(crate) fn mate_sort_writer(
        &self,
        header: SAMFileHeader,
        output: &str,
        workers: usize,
    ) -> NativeResult<Box<dyn SAMFileWriter>> {
        if header.getSortOrder() != SortOrder::coordinate
            || !output.ends_with(".bam")
            || !std::fs::symlink_metadata(output)
                .is_err_and(|e| e.kind() == io::ErrorKind::NotFound)
        {
            return self.writer(header, false, output);
        }
        let mut writer = self
            .open_bam(header.into(), false, output)
            .map_err(|e| e as Box<dyn std::error::Error>)?;
        if std::fs::symlink_metadata(output).is_ok_and(|m| m.is_file()) {
            writer.prepare_mate_spills();
            if workers >= 2 {
                writer.parallel_sorted_output(workers);
            }
        }
        Ok(Box::new(writer))
    }
    fn open_bam(
        &self,
        header: std::sync::Arc<SAMFileHeader>,
        presorted: bool,
        output: &str,
    ) -> Result<BAMFileWriter<'static>, Box<dyn std::error::Error + Send + Sync>> {
        let path = Path::new(output);
        // Match SAMFileWriterFactory's Path overload. The raw File overload
        // would parse spaces and literal percent signs as URI syntax.
        let uri = SamInputResource::ofPath(path)
            .data()
            .asUrl()
            .map(|url| url.replacen("file:", "file://", 1))
            .ok_or_else(|| io::Error::other("Could not resolve BAM output URI"))?;
        // SAMFileWriterFactory checks MD5 before opening the output, and
        // index eligibility after opening it. Streams have no sidecar files.
        let md5 = self.md5 && IOUtil::isRegularPath(path);
        if self.md5 && !md5 {
            Log::getInstance("htsjdk.samtools.SAMFileWriterFactory").warn([format!(
                "Cannot create MD5 file for BAM because output file is not a regular file: {uri}"
            )]);
        }
        let file = File::create(path)?;
        let regular_index = self.index && file.metadata()?.is_file();
        if self.index && !regular_index {
            Log::getInstance("htsjdk.samtools.SAMFileWriterFactory").warn([format!(
                "Cannot create index for BAM because output file is not a regular file: {uri}"
            )]);
        }
        let index = regular_index && header.getSortOrder() == SortOrder::coordinate;
        let blocks = Blocks::new(file, output, md5);
        let mut w = BAMFileWriter::withFilename(
            PendingBam(Some(blocks)),
            Some(&uri),
            self.compression,
            BlockCompressedOutputStream::getDefaultDeflaterFactory(),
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
        Ok(w)
    }
    /// Scope the pipeline to duplicate marking on a single regular BAM.
    /// Retain synchronous I/O for streams, small inputs and overwrites.
    pub(crate) fn marked_output(
        &self,
        inputs: &[String],
        output: &str,
        header: SAMFileHeader,
    ) -> MarkedOutput {
        let threaded = match inputs {
            [path] if path.ends_with(".bam") && output.ends_with(".bam") => {
                std::fs::metadata(path).is_ok_and(|m| m.is_file() && m.len() >= 128 * 1024)
                    && std::fs::symlink_metadata(output)
                        .is_err_and(|e| e.kind() == io::ErrorKind::NotFound)
                    && threads() >= 2
            }
            _ => false,
        };
        MarkedOutput {
            io: self.clone(),
            output: output.to_owned(),
            header: std::sync::Arc::new(header),
            threaded,
        }
    }
    /// Stream a single presorted BAM to a fresh file. Keep the original
    /// shared header and regular writer semantics for every other format.
    pub(crate) fn stream_output(
        &self,
        input: &str,
        output: &str,
        header: std::sync::Arc<SAMFileHeader>,
    ) -> MarkedOutput {
        let threaded = input.ends_with(".bam")
            && output.ends_with(".bam")
            && threads() >= 2
            && std::fs::metadata(input).is_ok_and(|m| m.is_file() && m.len() >= 128 * 1024)
            && std::fs::symlink_metadata(output)
                .is_err_and(|e| e.kind() == io::ErrorKind::NotFound);
        MarkedOutput {
            io: self.clone(),
            output: output.to_owned(),
            header,
            threaded,
        }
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
            return Ok(Box::new(
                self.open_bam(header, presorted, output)
                    .map_err(|e| e as Box<dyn std::error::Error>)?,
            ));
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

pub(crate) struct MarkedOutput {
    io: AlignmentIo,
    output: String,
    header: std::sync::Arc<SAMFileHeader>,
    threaded: bool,
}

pub(crate) enum OnInputError {
    Close,
    Abandon,
    PipelineAbandon,
}
type EmitMarked<'a> = dyn FnMut(SAMRecord) -> NativeResult<()> + 'a;

impl MarkedOutput {
    fn direct<T>(
        &self,
        close_on_error: bool,
        produce: impl FnOnce(&mut EmitMarked<'_>) -> NativeResult<T>,
    ) -> NativeResult<T> {
        let mut writer = self.io.writer(self.header.clone(), true, &self.output)?;
        let body = produce(&mut |row| Ok(writer.addAlignment(row)?));
        let close = if close_on_error || body.is_ok() {
            writer.close()
        } else {
            Ok(())
        };
        let value = body?;
        close?;
        Ok(value)
    }

    /// One writer owns the codec, index and MD5. Only owned records cross
    /// threads, in input order. Do not flush BGZF at a batch boundary.
    pub(crate) fn write<T>(
        &self,
        on_error: OnInputError,
        produce: impl FnOnce(&mut EmitMarked<'_>) -> NativeResult<T>,
    ) -> NativeResult<T> {
        use std::{sync::mpsc, thread};
        let parallel = !matches!(on_error, OnInputError::Abandon);
        let indexed = self.io.index && parallel;
        let cores = std::thread::available_parallelism().map_or(1, usize::from);
        let width = cores.saturating_sub(2).min(6);
        let deep_queue = indexed && matches!(on_error, OnInputError::Close) && width >= 2;
        let batch = if deep_queue && cores == 4 {
            // Feed the indexed writer across more than one block window
            // without increasing the number of in-flight BGZF members.
            cores * 448
        } else if deep_queue {
            // Supply roughly 170 ordinary records for each of the writer's
            // two blocks per core. Also cap rows independently of bytes.
            cores.saturating_mul(340).min(65536)
        } else if indexed {
            (width * 224).clamp(256, 1344)
        } else {
            256
        };
        let bases_limit = batch * 1024;
        enum Message {
            Rows(Vec<SAMRecord>),
            Close,
        }
        let close_on_error = matches!(on_error, OnInputError::Close);
        if !self.threaded {
            return self.direct(close_on_error, produce);
        }
        thread::scope(|scope| {
            let ahead = if deep_queue { 2 } else { 1 };
            let (send, recv) = mpsc::sync_channel(ahead);
            let (recycle, pool) = mpsc::sync_channel(ahead + 2);
            let (opened, ready) = mpsc::sync_channel(0);
            let worker = thread::Builder::new()
                .name("picard-bam".into())
                .spawn_scoped(scope, move || {
                    let mut writer = match self.io.open_bam(self.header.clone(), true, &self.output)
                    {
                        Ok(w) => w,
                        Err(e) => {
                            let _ = opened.send(Err(e));
                            return Ok(Ok(()));
                        }
                    };
                    if opened.send(Ok(())).is_err() {
                        return Ok(Ok(()));
                    }
                    let regular = parallel
                        && std::fs::symlink_metadata(&self.output).is_ok_and(|m| m.is_file());
                    let pump =
                        |submit: &mut dyn FnMut(&mut [SAMRecord]) -> Result<(), SAMWriterError>| {
                            while let Ok(message) = recv.recv() {
                                let Message::Rows(mut rows) = message else {
                                    return Ok(true);
                                };
                                submit(&mut rows)?;
                                let _ = recycle.try_send(rows);
                            }
                            Ok(false)
                        };
                    let result = if indexed && regular && width >= 2 {
                        // The writer mostly waits for ordered BGZF members here.
                        // Share its core with a third compressor without increasing
                        // the number of blocks allowed in flight.
                        let encoders = if deep_queue && cores == 4 && self.io.policy == "SILENT" {
                            3
                        } else {
                            width
                        };
                        writer.write_indexed_batches(encoders, pump)
                    } else {
                        let workers = if regular && !self.io.index {
                            std::thread::available_parallelism()
                                .map_or(1, usize::from)
                                .saturating_sub(2)
                        } else {
                            0
                        };
                        // With one ordered producer, every additional unindexed
                        // compressor keeps input, output and a deflater alive.
                        // Bound this pool only on the single-pass streaming path.
                        let workers = if close_on_error {
                            workers
                        } else {
                            workers.min(6)
                        };
                        writer.write_recycled_batches(workers, |submit| {
                            pump(&mut |rows| {
                                for row in rows {
                                    submit(row)?;
                                }
                                Ok(())
                            })
                        })
                    };
                    match result {
                        Ok(true) => Ok(writer.close()),
                        Ok(false) => Ok(Ok(())),
                        Err(e) => {
                            if close_on_error {
                                let _ = writer.close();
                            }
                            Err(e)
                        }
                    }
                });
            let Ok(worker) = worker else {
                return self.direct(close_on_error, produce);
            };
            ready.recv()?.map_err(|e| e as Box<dyn std::error::Error>)?;
            let mut rows = Vec::with_capacity(batch);
            let mut bases = 0usize;
            let body = produce(&mut |row| {
                Self::prepare(&row);
                bases = bases.saturating_add(row.getReadLength() as usize);
                rows.push(row);
                if rows.len() == batch || bases >= bases_limit {
                    send.send(Message::Rows(std::mem::take(&mut rows)))
                        .map_err(|_| "BAM writer stopped")?;
                    rows = pool
                        .try_recv()
                        .unwrap_or_else(|_| Vec::with_capacity(batch));
                    rows.clear();
                    bases = 0;
                }
                Ok(())
            });
            // Drain the prefix even on input failure. A failed write takes
            // precedence over a later input error, which in turn beats close.
            if !rows.is_empty() {
                let _ = send.send(Message::Rows(rows));
            }
            if body.is_ok() || close_on_error {
                let _ = send.send(Message::Close);
            }
            drop(send);
            let close = worker
                .join()
                .unwrap_or_else(|p| std::panic::resume_unwind(p))?;
            let value = body?;
            close?;
            Ok(value)
        })
    }

    fn prepare(row: &SAMRecord) {
        // Fill lazy caches on the thread that will release them. Leave
        // validation, one-shot CG expansion errors (two wire operators)
        // and all diagnostic construction to the original writer.
        if row.getValidationStringency() == ValidationStringency::SILENT
            && matches!(row.getCigarLength(), Ok(1))
        {
            let _ = row.getCigar();
        }
        if row.getVariableBinaryRepresentation().is_none() && row.pending_bam_ascii_name().is_none()
        {
            // Leave unexposed sequence and quality arrays packed. The BAM
            // writer checks their original encoding before reusing them.
            row.getReadName();
        }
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

#[cfg(test)]
#[test]
fn marked_batches_preserve_errors_and_output_prefixes() -> NativeResult<()> {
    use ruhtsjdk::htsjdk::samtools::SAMSequenceRecord;
    use std::{fs, sync::Arc};
    let root = std::env::temp_dir().join(format!(
        "rupicard-batches-{}-{}",
        std::process::id(),
        std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)?
            .as_nanos()
    ));
    fs::create_dir(&root)?;
    let out = root.join("out.bam");
    let mut header = SAMFileHeader::new();
    header.setSortOrder(SortOrder::coordinate);
    header.addSequence(SAMSequenceRecord::new("t", 10000)?)?;
    let header = Arc::new(header);
    let io = AlignmentIo {
        index: true,
        md5: true,
        ..Default::default()
    };
    let output = out.to_str().unwrap();
    let mut writer = io.marked_output(&[], output, header.tryClone()?);
    assert!(!writer.threaded);
    let record = |i: i32| -> NativeResult<SAMRecord> {
        let mut row = SAMRecord::new(header.clone());
        row.setReadName(format!("q{i}").as_str());
        row.setReferenceIndex(0)?;
        row.setReadString("A");
        row.setCigarString("1M");
        row.setAlignmentStart(i + 1);
        Ok(row)
    };
    for close in [true, false] {
        for (count, bad, fail_input, fail_close) in [
            (0, None, false, false),
            (255, None, false, false),
            (256, None, false, false),
            (257, None, false, false),
            (255, None, true, false),
            (256, None, true, false),
            (257, None, true, false),
            (4096, Some(255), true, false),
            (513, Some(256), true, false),
            (258, Some(257), false, false),
            (257, None, false, true),
            (257, None, true, true),
            (257, Some(256), true, true),
        ] {
            let mut run = |threaded| {
                writer.threaded = threaded;
                if fail_close {
                    fs::create_dir(root.join("out.bam.md5")).unwrap();
                }
                let mode = if close {
                    OnInputError::Close
                } else {
                    OnInputError::Abandon
                };
                let result = writer.write(mode, |emit| {
                    for i in 0..count {
                        emit(record(if bad == Some(i) { 0 } else { i })?)?;
                    }
                    if fail_input {
                        return Err("producer failed".into());
                    }
                    Ok(())
                });
                assert_eq!(result.is_err(), bad.is_some() || fail_input || fail_close);
                let error = result.err().map(|e| e.to_string());
                if fail_input && bad.is_none() {
                    assert_eq!(error.as_deref(), Some("producer failed"));
                }
                if bad.is_some() {
                    assert!(
                        error.as_ref().unwrap().contains("out of order"),
                        "{error:?}"
                    );
                }
                let files = ["out.bam", "out.bai", "out.bam.md5"].map(|name| {
                    let p = root.join(name);
                    if p.is_dir() {
                        fs::remove_dir(p).unwrap();
                        return None;
                    }
                    if !p.exists() {
                        return None;
                    }
                    let bytes = fs::read(&p).unwrap();
                    fs::remove_file(p).unwrap();
                    Some(bytes)
                });
                (error, files)
            };
            let direct = run(false);
            let threaded = run(true);
            assert_eq!(direct.0, threaded.0);
            assert!(
                direct.1 == threaded.1,
                "count={count}, bad={bad:?}, close={close}"
            );
        }
    }
    fs::create_dir(&out)?;
    writer.threaded = true;
    assert!(
        writer
            .write(OnInputError::Close, |_| -> NativeResult<()> {
                panic!("producer ran after open failed")
            })
            .is_err()
    );
    fs::remove_dir(out)?;
    fs::remove_dir(root)?;
    Ok(())
}
