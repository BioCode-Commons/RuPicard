//! Port of `picard/sam/BuildBamIndex.java` (owner: T01).

use std::io;
use std::path::Path;

use ruhtsjdk::htsjdk::samtools::util::FileExtensions;
use ruhtsjdk::htsjdk::samtools::{
    BAMIndexer, FactorySamReader, SAMException, SamInputResource, SamReader, SamReaderError,
    SamReaderFactoryError, SamReaderFactoryOption, SamReaderType, SortOrder, ValidationStringency,
};
use rupicard_boundary::channel::{Channel, Fault, Transport};
use rupicard_boundary::value::Value;
use rupicard_boundary::wire::JavaString;
use rupicard_spi::arguments::{self, Target};
use rupicard_spi::bytes;
use rupicard_spi::runtime::{self, Arguments, Level};

use crate::helpers::hts_records;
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
        let mut factory = crate::helpers::hts_pipeline2::factory();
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
                SamReaderFactoryError::Reader(error) => hts_records::read_fault(ch, &error),
                other => throwable(
                    ch,
                    other.className(),
                    other.getMessage().as_deref().map(JavaString::of).as_ref(),
                    None,
                ),
            })?;
        let kind = bam.r#type().map_err(|e| hts_records::read_fault(ch, &e))?;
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
    bam: &mut FactorySamReader<'_>,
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
    // The file writer flushes completed references and discards its pending
    // buffer on early exit. The File overload has no progress logger.
    let result = BuildBamIndex::index_records(bam, &path);
    let Err(error) = result else { return Ok(()) };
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
        runtime::token_release(ch, io.id)?;
        let fault = throwable(
            ch,
            SAM_EXCEPTION,
            e.getMessage().map(JavaString::of).as_ref(),
            Some(&cause),
        );
        runtime::token_release(ch, cause.id)?;
        return Err(fault);
    }
    Err(hts_records::read_fault(ch, &error))
}
#[allow(non_snake_case)]
impl BuildBamIndex {
    pub fn doWork(
        input: &str,
        output: Option<&str>,
        reference: Option<&str>,
        policy: &str,
    ) -> crate::picard::cmdline::command_line_program::NativeResult<()> {
        Self::build(input, output, reference, policy)
            .map_err(|e| hts_records::alignment_error(e, None))
    }
    fn build(
        input: &str,
        output: Option<&str>,
        reference: Option<&str>,
        policy: &str,
    ) -> crate::picard::cmdline::command_line_program::NativeResult<()> {
        use crate::picard::cmdline::command_line_program::{check_output_alias, local_path};
        use ruhtsjdk::htsjdk::samtools::util::IOUtil;
        use rupicard_jdk::java::io::file::absolute;

        // PicardHtsPath resolves the local URI before getFileName. Keep dot
        // components for FileInputStream diagnostics, even for an empty path.
        let local = absolute(&local_path(input)?)?;
        let input = local.as_str();
        let base = input.rsplit('/').next().unwrap_or_default();
        let default_name = format!("{}.bai", base.strip_suffix(".bam").unwrap_or(base));
        let dest = output.unwrap_or(&default_name);
        // Picard checks the destination before opening the reference or input.
        IOUtil::assertFileIsWritable(dest)?;
        if let Some(path) = reference {
            if !Path::new(path).exists() {
                return Err(SAMException::withMessage(format!(
                    "Error opening file: {}",
                    absolute(Path::new(path))?
                ))
                .into());
            }
            check_output_alias(&[path], dest)?;
        }
        let reason = match std::fs::metadata(input) {
            Ok(m) if m.is_dir() => Some("Is a directory"),
            Err(e) if e.kind() == io::ErrorKind::NotFound => Some("No such file or directory"),
            Err(e) if e.kind() == io::ErrorKind::NotADirectory => Some("Not a directory"),
            Err(e) if e.kind() == io::ErrorKind::PermissionDenied => Some("Permission denied"),
            _ => None,
        };
        if let Some(reason) = reason {
            return Err(format!("htsjdk.samtools.util.RuntimeIOException: java.io.FileNotFoundException: {input} ({reason})").into());
        }
        IOUtil::assertFileIsReadable(input)?;
        check_output_alias(&[input], dest)?;
        // The checked BAM index projection consumes buffered BGZF frames
        // from a synchronous reader. Async input materializes every record
        // before indexing, including rows that pass all projection checks.
        let mut bam = ruhtsjdk::htsjdk::samtools::SamReaderFactory::makeDefault()
            .setUseAsyncIo(false)
            .setValidationStringency(ValidationStringency::valueOf(policy)?)
            .referenceSequenceNullable(reference.map(Path::new))?
            .disable([SamReaderFactoryOption::EAGERLY_DECODE])
            .enable([SamReaderFactoryOption::INCLUDE_SOURCE_IN_RECORDS])
            .openResource(SamInputResource::ofPath(input))?;
        if !matches!(
            bam.r#type()?,
            SamReaderType::BAM_TYPE | SamReaderType::BAM_CSI_TYPE
        ) {
            return Err(
                SAMException::withMessage("Input file must be bam file, not sam file.").into(),
            );
        }
        let header = bam.getFileHeader().ok_or("Missing BAM header")?;
        if header.getSortOrder() != SortOrder::coordinate {
            return Err(
                SAMException::withMessage("Input bam file must be sorted by coordinate").into(),
            );
        }
        // Only inflate independent BGZF members ahead. The synchronous
        // iterator still checks records and computes offsets in input order.
        if std::fs::metadata(input).is_ok_and(|m| m.is_file() && m.len() >= 8 * 1024 * 1024) {
            let workers = std::thread::available_parallelism()
                .map_or(0, |n| n.get().saturating_sub(1).min(3));
            bam.prepare_bam_inflate_ahead(workers);
        }
        Self::index_records(&mut bam, dest)?;
        let _ = bam.close();
        Ok(())
    }
    fn index_records(bam: &mut FactorySamReader<'_>, path: &str) -> Result<(), SamReaderError> {
        let header = bam.getFileHeader().expect("checked open BAM header");
        let mut indexer = BAMIndexer::fromFile(path, header)?;
        // The factory supplies compact BAM rows where decoding is provably
        // unnecessary and retains the normal decoder for all other records.
        for row in bam.index_records()? {
            indexer.processInput(&row?)?;
        }
        Ok(indexer.finish()?)
    }
}
