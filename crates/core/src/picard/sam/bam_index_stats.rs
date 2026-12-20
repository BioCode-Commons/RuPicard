//! Port of `picard/sam/BamIndexStats.java` (owner: T01).

use std::path::Path;
use std::sync::Arc;
use std::time::UNIX_EPOCH;

use ruhtsjdk::htsjdk::samtools::seekablestream::SeekableFileStream;
use ruhtsjdk::htsjdk::samtools::util::{
    BlockCompressedInputStream, BlockGunzipper, FileExtensions, IOUtil, RuntimeIOException,
};
use ruhtsjdk::htsjdk::samtools::{
    BAMFileReader, BAMFileReaderError, BAMIndexMetaData, DefaultSAMRecordFactory, SamFiles,
    ValidationStringency,
};
use rupicard_boundary::channel::{Channel, Fault, Transport};
use rupicard_boundary::value::Value;
use rupicard_boundary::wire::JavaString;
use rupicard_spi::arguments::{self, Target};
use rupicard_spi::runtime::{self, Level, Stream};

use crate::picard::cmdline::command_line_program::{Clp, Program};
use crate::picard::picard_exception::throwable;

const CLASS: &str = "picard.sam.BamIndexStats";
const SAM_EXCEPTION: &str = "htsjdk.samtools.SAMException";

#[derive(Default)]
pub struct BamIndexStats;

impl<T: Transport> Program<T> for BamIndexStats {
    fn do_work(&mut self, clp: &mut Clp<'_, T>) -> Result<i32, Fault> {
        let ch = &mut *clp.ch;
        let Value::File(input) =
            arguments::field_get(ch, Target::Object(clp.carrier), CLASS, "INPUT")?
        else {
            return Err(Fault::Internal("expected File INPUT".into()));
        };
        let path = input
            .to_string_exact()
            .ok_or_else(|| Fault::Internal("invalid INPUT encoding".into()))?;
        if path.ends_with(FileExtensions::BAI_INDEX) {
            runtime::log(
                ch,
                CLASS,
                Level::Warning,
                None,
                &[Value::str(
                    "INPUT should be the BAM file name, not its index file",
                )],
            )?;
            ch.flush()?;
        }
        IOUtil::assertFileIsReadable(&path).map_err(|e| {
            throwable(
                ch,
                e.className(),
                Some(&JavaString::of(e.getMessage())),
                None,
            )
        })?;
        print_index_stats(ch, &path)?;
        Ok(0)
    }
}

// Use the seekable overload so index discovery can send SamFiles warnings
// through the configured JVM logger, after opening the BAM and before its header.
fn print_index_stats<T: Transport>(ch: &mut Channel<T>, path: &str) -> Result<(), Fault> {
    let stream = SeekableFileStream::new(path)
        .map_err(|e| Fault::Internal(format!("preflighted BAM could not be opened: {e}")))?;
    let mut warning = None;
    let index = SamFiles::findIndexWithWarning(path, |s| warning = Some(Value::str(s)));
    if let Some(warning) = warning {
        runtime::log(
            ch,
            "htsjdk.samtools.SamFiles",
            Level::Warning,
            None,
            &[warning],
        )?;
        ch.flush()?;
    }
    let mut bam = BAMFileReader::fromSeekable(
        stream,
        index.as_deref(),
        false,
        ValidationStringency::SILENT,
        Arc::new(DefaultSAMRecordFactory::new()),
        BlockGunzipper::getDefaultInflaterFactory(),
    )
    .map_err(|e| reader_fault(ch, e))?;
    if let Some(index) = index.as_deref() {
        warn_if_stale(ch, path, index)?;
    }
    if !bam.hasIndex()
        || bam
            .getIndexType()
            .map_err(|e| reader_fault(ch, e))?
            .is_none()
    {
        return Err(throwable(
            ch,
            SAM_EXCEPTION,
            Some(&JavaString::of(&format!("No index for bam file {path}"))),
            None,
        ));
    }
    let data = BAMIndexMetaData::getIndexStats(&mut bam).map_err(|e| reader_fault(ch, e))?;
    let header = bam
        .getFileHeader()
        .ok_or_else(|| Fault::Internal("missing open BAM header".into()))?;
    // Keep System.out's charset and error handling (including a closed pipe).
    // Integer conversion and prints are queued together in the effect log.
    for (i, seq) in header
        .getSequenceDictionary()
        .getSequences()
        .iter()
        .enumerate()
    {
        runtime::print(
            ch,
            Stream::Out,
            &Value::str(&format!(
                "{} length=\t",
                seq.getSequenceName().unwrap_or("null")
            )),
        )?;
        runtime::print(ch, Stream::Out, &Value::Int(seq.getSequenceLength()))?;
        let Some(row) = data.get(i) else {
            let message = runtime::format(
                ch,
                "Index %d out of bounds for length %d",
                &[Value::Int(i as i32), Value::Int(data.len() as i32)],
            )?;
            return Err(throwable(
                ch,
                "java.lang.ArrayIndexOutOfBoundsException",
                Some(&message),
                None,
            ));
        };
        if let Some(counts) = row {
            runtime::print(ch, Stream::Out, &Value::str("\tAligned= "))?;
            runtime::print(ch, Stream::Out, &Value::Int(counts.getAlignedRecordCount()))?;
            runtime::print(ch, Stream::Out, &Value::str("\tUnaligned= "))?;
            runtime::println(
                ch,
                Stream::Out,
                &Value::Int(counts.getUnalignedRecordCount()),
            )?;
        } else {
            runtime::newline(ch, Stream::Out)?;
        }
    }
    let first = data
        .first()
        .and_then(Option::as_ref)
        .ok_or_else(|| Fault::Internal("missing BAM index metadata slot zero".into()))?;
    runtime::print(ch, Stream::Out, &Value::str("NoCoordinateCount= "))?;
    runtime::println(
        ch,
        Stream::Out,
        &Value::Long(first.getNoCoordinateRecordCount()),
    )
}

// BAMFileReader's File constructor prints directly to stderr, even at VERBOSITY=ERROR.
fn warn_if_stale<T: Transport>(ch: &mut Channel<T>, path: &str, index: &Path) -> Result<(), Fault> {
    let millis = |p: &Path| {
        p.metadata()
            .ok()?
            .modified()
            .ok()?
            .duration_since(UNIX_EPOCH)
            .ok()
            .map(|d| d.as_millis())
    };
    if let (Some(bam_time), Some(index_time)) = (millis(Path::new(path)), millis(index))
        && index_time + 5000 < bam_time
    {
        let index = runtime::file_absolute_path(ch, &JavaString::of(&index.to_string_lossy()))?;
        let input = runtime::file_absolute_path(ch, &JavaString::of(path))?;
        let mut line = JavaString::of("WARNING: BAM index file ");
        line.0.extend(index.0);
        line.0.extend(" is older than BAM ".encode_utf16());
        line.0.extend(input.0);
        runtime::println(ch, Stream::Err, &Value::Str(line))?;
        ch.flush()?;
    }
    Ok(())
}

fn reader_fault<T: Transport>(ch: &mut Channel<T>, error: BAMFileReaderError) -> Fault {
    let message = error.getMessage().as_deref().map(JavaString::of);
    // BinaryCodec wraps a BGZF header read failure. Preserve the checked
    // IOException underneath it (including the source file's absolute path).
    if let BAMFileReaderError::Io(io) = &error
        && let Some(wrapper) = io
            .get_ref()
            .and_then(|e| e.downcast_ref::<RuntimeIOException>())
        && let Some(cause) = wrapper.getCause()
    {
        let text = cause.to_string();
        if text.starts_with(BlockCompressedInputStream::UNEXPECTED_BLOCK_LENGTH_MSG)
            || text.starts_with(BlockCompressedInputStream::INCORRECT_HEADER_SIZE_MSG)
        {
            let inner = throwable(
                ch,
                "java.io.IOException",
                Some(&JavaString::of(&text)),
                None,
            );
            let Fault::Thrown(token) = inner else {
                return inner;
            };
            return throwable(
                ch,
                "htsjdk.samtools.util.RuntimeIOException",
                message.as_ref(),
                Some(&token),
            );
        }
    }
    if error.className() == "java.io.IOException" {
        let inner = throwable(ch, error.className(), message.as_ref(), None);
        let Fault::Thrown(token) = inner else {
            return inner;
        };
        return throwable(
            ch,
            SAM_EXCEPTION,
            Some(&JavaString::of("Exception in getting index statistics")),
            Some(&token),
        );
    }
    crate::helpers::hts_records::exception(ch, error.className(), error.getMessage())
}
#[allow(non_snake_case)]
impl BamIndexStats {
    pub fn doWork(input: &str) -> crate::picard::cmdline::command_line_program::NativeResult<()> {
        if input.ends_with(".bai") {
            eprintln!("INPUT should be the BAM file name, not its index file");
        }
        crate::picard::cmdline::command_line_program::check_files(&[input], None)?;
        if let Err(error) = BAMIndexMetaData::writeIndexStats(input, std::io::stdout().lock()) {
            // RuHTSJDK 8ff85f6 wraps both incomplete headers and short BGZF
            // payloads as UnexpectedEof. The original cause distinguishes them.
            if let BAMFileReaderError::Io(io) = &error
                && let Some(wrapper) = io
                    .get_ref()
                    .and_then(|e| e.downcast_ref::<RuntimeIOException>())
                && let Some(cause) = wrapper.getCause()
            {
                let detail = cause.to_string();
                if detail.starts_with(BlockCompressedInputStream::PREMATURE_END_MSG) {
                    return Err(format!("htsjdk.samtools.FileTruncatedException: {detail}").into());
                }
                if detail.starts_with(BlockCompressedInputStream::INCORRECT_HEADER_SIZE_MSG)
                    || detail.starts_with(BlockCompressedInputStream::UNEXPECTED_BLOCK_LENGTH_MSG)
                {
                    return Err(format!(
                        "htsjdk.samtools.util.RuntimeIOException: {error}: {detail}"
                    )
                    .into());
                }
            }
            return Err(format!("{}: {error}", error.className()).into());
        }
        Ok(())
    }
}
