//! Shared SAM/BAM plumbing for the record commands. The launcher's
//! input-cram check has already opened the local input for reading.
//! Only explicitly scoped traversals may overlap compression. The default uses family 8
//! for compression, as do eligible explicit USE_JDK_DEFLATER streams.

use ruhtsjdk::htsjdk::samtools::util::{
    BlockCompressedStreamConstants as Bgzf, BlockGunzipper, Md5CalculatingOutputStream,
    zip::InflaterFactory,
};
use ruhtsjdk::htsjdk::samtools::{
    BAMFileWriter, Defaults, FactorySamReader, SAMRecord, SAMWriterError, SamReaderError,
    SamReaderFactory, SamReaderFactoryError, SortOrder, ValidationStringency,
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
