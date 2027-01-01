//! Port of `picard/sam/BuildBamIndex.java` (owner: T01).

use std::io;
use std::path::Path;

use ruhtsjdk::htsjdk::samtools::{
    BAMIndexer, FactorySamReader, SAMException, SamInputResource, SamReader, SamReaderError,
    SamReaderFactoryOption, SamReaderType, SortOrder, ValidationStringency,
};

use crate::helpers::hts_records;

#[derive(Default)]
pub struct BuildBamIndex;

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
