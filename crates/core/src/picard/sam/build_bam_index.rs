//! Port of `picard/sam/BuildBamIndex.java` (owner: T01).

use std::error::Error;
use std::fs::File;
use std::io::{self, BufWriter};
use std::path::Path;

use ruhtsjdk::htsjdk::samtools::util::{BlockCompressedInputStream, FileExtensions};
use ruhtsjdk::htsjdk::samtools::{
    BAMIndexer, Defaults, SAMException, SamInputResource, SamReader, SamReaderError,
    SamReaderFactory, SamReaderFactoryError, SamReaderFactoryOption, SamReaderType, SortOrder,
    ValidationStringency,
};
use rupicard_boundary::channel::{Channel, Fault, Transport};
use rupicard_boundary::value::Value;
use rupicard_boundary::wire::JavaString;
use rupicard_spi::arguments::{self, Target};
use rupicard_spi::bytes;
use rupicard_spi::runtime::{self, Arguments, Level};

use crate::picard::cmdline::command_line_program::{Clp, Program};
use crate::picard::nio::picard_hts_path::PicardHtsPath;
use crate::picard::picard_exception::throwable;

const CLASS: &str = "picard.sam.BuildBamIndex";
const SAM_EXCEPTION: &str = "htsjdk.samtools.SAMException";

#[derive(Default)]
pub struct BuildBamIndex;

impl<T: Transport> Program<T> for BuildBamIndex {
    fn do_work(&mut self, clp: &mut Clp<'_, T>) -> Result<i32, Fault> {
        let ch = &mut *clp.ch;
        let carrier = Target::Object(clp.carrier);
        let Value::HtsPath { raw, .. } = arguments::field_get(ch, carrier, CLASS, "INPUT")? else {
            return Err(Fault::Internal("expected PicardHtsPath INPUT".into()));
        };
        let input = PicardHtsPath::new(raw).to_file(ch)?;
        let output = match arguments::field_get(ch, carrier, CLASS, "OUTPUT")? {
            Value::File(path) => path,
            Value::Null => {
                // Picard uses just getFileName(), even for an absolute INPUT.
                let name = path_text(&bytes::file_name(ch, &input)?)?;
                let stem = name.strip_suffix(FileExtensions::BAM).unwrap_or(&name);
                JavaString::of(&format!("{stem}{}", FileExtensions::BAI_INDEX))
            }
            _ => return Err(Fault::Internal("expected File OUTPUT".into())),
        };
        bytes::assert_file_is_writable(ch, &output)?;
        let common = clp
            .common
            .as_ref()
            .ok_or_else(|| Fault::Internal("missing common arguments".into()))?;
        let policy = ValidationStringency::valueOf(&common.validation_stringency)
            .map_err(Fault::Internal)?;
        let reference = clp.reference_sequence.as_ref().map(path_text).transpose()?;
        let input_path = path_text(&input)?;
        let mut factory = SamReaderFactory::makeDefault();
        let mut bam = factory
            .setValidationStringency(policy)
            .referenceSequenceNullable(reference.as_deref().map(Path::new))
            .and_then(|f| {
                f.disable([SamReaderFactoryOption::EAGERLY_DECODE])
                    .enable([SamReaderFactoryOption::INCLUDE_SOURCE_IN_RECORDS])
                    .openResource(SamInputResource::ofPath(&input_path))
            })
            .map_err(|e| match e {
                // A short member can also occur during BAM header decoding.
                SamReaderFactoryError::Reader(error) => reader_fault(ch, &error),
                other => throwable(
                    ch,
                    other.className(),
                    other.getMessage().as_deref().map(JavaString::of).as_ref(),
                    None,
                ),
            })?;
        let kind = bam.r#type().map_err(|e| reader_fault(ch, &e))?;
        if !matches!(kind, SamReaderType::BAM_TYPE | SamReaderType::BAM_CSI_TYPE) {
            return Err(throwable(
                ch,
                SAM_EXCEPTION,
                Some(&JavaString::of(
                    "Input file must be bam file, not sam file.",
                )),
                None,
            ));
        }
        create_index(ch, &mut bam, &output)?;
        runtime::log(
            ch,
            CLASS,
            Level::Info,
            None,
            &[
                Value::str("Successfully wrote bam index file "),
                Value::File(output),
            ],
        )?;
        ch.flush()?;
        // CloserUtil.close ignores IOException on the reader.
        let _ = bam.close();
        Ok(0)
    }
}

fn path_text(path: &JavaString) -> Result<String, Fault> {
    path.to_string_exact()
        .ok_or_else(|| Fault::Internal("invalid file path encoding".into()))
}

fn create_index<T: Transport>(
    ch: &mut Channel<T>,
    bam: &mut dyn SamReader<'_>,
    output: &JavaString,
) -> Result<(), Fault> {
    let header = bam
        .getFileHeader()
        .ok_or_else(|| Fault::Internal("missing open BAM header".into()))?;
    if header.getSortOrder() != SortOrder::coordinate {
        return Err(throwable(
            ch,
            SAM_EXCEPTION,
            Some(&JavaString::of(
                "Input bam file must be sorted by coordinate",
            )),
            None,
        ));
    }

    let path = path_text(output)?;
    let file = File::create(&path)
        .map_err(|e| Fault::Internal(format!("checked BAI could not be opened: {e}")))?;
    let mut buffer = BufWriter::with_capacity(Defaults::BUFFER_SIZE as usize, file);
    // BAMIndexer.createIndex(reader, file) passes a null progress logger.
    let result = BAMIndexer::new(&mut buffer, header)
        .map_err(SamReaderError::from)
        .and_then(|mut indexer| {
            for record in bam.iterator()? {
                indexer.processAlignment(&record?)?;
            }
            Ok(indexer.finish()?)
        });
    // finish() flushed on success. HTSJDK does not close the writer on a
    // failed iteration. Discard only its pending bytes, never a flushed reference.
    drop(buffer.into_parts());
    let Err(error) = result else { return Ok(()) };
    // BinaryCodec's stream constructor has no file name. Restore the File
    // constructor's diagnostic and cause for the observed file-size failure.
    if let SamReaderError::Indexing(e) = &error
        && std::iter::successors(e.getCause(), |&cause| cause.source()).any(|cause| {
            cause
                .downcast_ref::<io::Error>()
                .is_some_and(|io| io.kind() == io::ErrorKind::FileTooLarge)
        })
    {
        let io = runtime::new_throwable(
            ch,
            "java.io.IOException",
            Arguments::Message(Some(&JavaString::of("File too large"))),
        )?;
        // BinaryBAMIndexWriter.writeReference flushes the output stream
        // directly. Preserve its reference-specific SAMException when
        // BAMIndexer.processAlignment wraps it. A failed codec write
        // instead has the BinaryCodec diagnostic and file name.
        let cause = if let Some(flush) = e.getCause().and_then(|c| c.downcast_ref::<SAMException>())
            && let Some(message) = flush.getMessage()
            && message.starts_with("IOException in BinaryBAMIndexWriter reference ")
        {
            runtime::new_throwable(
                ch,
                SAM_EXCEPTION,
                Arguments::MessageAndCause(Some(&JavaString::of(message)), io.id),
            )?
        } else {
            let mut detail = JavaString::of("Write error; BinaryCodec in writemode; file: ");
            detail.0.extend(bytes::file_name(ch, output)?.0);
            runtime::new_throwable(
                ch,
                "htsjdk.samtools.util.RuntimeIOException",
                Arguments::MessageAndCause(Some(&detail), io.id),
            )?
        };
        return Err(throwable(
            ch,
            SAM_EXCEPTION,
            e.getMessage().map(JavaString::of).as_ref(),
            Some(&cause),
        ));
    }
    Err(reader_fault(ch, &error))
}

fn reader_fault<T: Transport>(ch: &mut Channel<T>, error: &SamReaderError) -> Fault {
    // HTSJDK throws FileTruncatedException directly for a short BGZF body.
    // RuHTSJDK's BinaryCodec nests the original block failure in an I/O error.
    for cause in std::iter::successors(Some(error as &dyn Error), |&e| e.source()) {
        if let Some(io) = cause.downcast_ref::<io::Error>()
            && io.kind() == io::ErrorKind::UnexpectedEof
            && io
                .to_string()
                .starts_with(BlockCompressedInputStream::PREMATURE_END_MSG)
        {
            return throwable(
                ch,
                "htsjdk.samtools.FileTruncatedException",
                Some(&JavaString::of(&io.to_string())),
                None,
            );
        }
    }
    let message = error.getMessage().as_deref().map(JavaString::of);
    throwable(ch, error.className(), message.as_ref(), None)
}
