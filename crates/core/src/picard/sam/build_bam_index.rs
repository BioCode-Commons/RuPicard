//! Port of `picard/sam/BuildBamIndex.java` (owner: T01).

use crate::helpers::{exceptions, hts_records::file_name, lifecycle::log};
use std::path::Path;

use ruhtsjdk::htsjdk::samtools::{
    BAMIndexer, FactorySamReader, SamInputResource, SamReader, SamReaderError, SamReaderFactory,
    SamReaderFactoryOption, SamReaderType, SortOrder, ValidationStringency, util::IOUtil,
};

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
        use crate::picard::cmdline::command_line_program::{check_files, refuse_input};
        let default_name = || match file_name(input) {
            "" if input.starts_with('/') => Err(exceptions::null(concat!(
                r#"Cannot invoke "java.nio.file.Path.toString()" because the return value of "#,
                r#""java.nio.file.Path.getFileName()" is null"#
            ))),
            name => Ok(format!("{}.bai", name.strip_suffix(".bam").unwrap_or(name))),
        };
        let dest = &output.map_or_else(default_name, |name| Ok(name.to_owned()))?;
        check_files(&[], Some(dest))?;
        refuse_input([input].into_iter().chain(reference), dest)?;
        let mut factory = SamReaderFactory::makeDefault();
        factory
            .setValidationStringency(ValidationStringency::valueOf(policy)?)
            .referenceSequenceNullable(
                crate::helpers::hts_records::absolute_reference(reference.map(Path::new))?
                    .as_deref(),
            )?;
        let absolute = IOUtil::absolutePath(input)?;
        exceptions::assert_file_opens(absolute.to_str().ok_or("Invalid input name")?, true)?;
        let mut bam = factory
            .disable([SamReaderFactoryOption::EAGERLY_DECODE])
            .enable([SamReaderFactoryOption::INCLUDE_SOURCE_IN_RECORDS])
            .openResource(SamInputResource::ofPath(input))?;
        if !matches!(
            bam.r#type()?,
            SamReaderType::BAM_TYPE | SamReaderType::BAM_CSI_TYPE
        ) {
            return Err(exceptions::error(
                "htsjdk.samtools.SAMException",
                "Input file must be bam file, not sam file.",
            )
            .into());
        }
        let header = bam.getFileHeader().ok_or("Missing BAM header")?;
        if header.getSortOrder() != SortOrder::coordinate {
            return Err(exceptions::error(
                "htsjdk.samtools.SAMException",
                "Input bam file must be sorted by coordinate",
            )
            .into());
        }
        Self::index_records(&mut bam, dest)?;
        log("BuildBamIndex").infoLazy(|| format!("Successfully wrote bam index file {dest}"));
        let _ = bam.close();
        Ok(())
    }
    fn index_records(bam: &mut FactorySamReader<'_>, path: &str) -> Result<(), SamReaderError> {
        let header = bam.getFileHeader().expect("checked open BAM header");
        let mut indexer = BAMIndexer::fromFile(path, header)?;
        for row in bam.index_records()? {
            indexer.processInput(&row?)?;
        }
        Ok(indexer.finish()?)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::helpers::uncaught::describe;

    #[test]
    fn output_and_reference_are_looked_at_before_the_input() {
        let output = std::env::temp_dir().join(format!("index-{}.bai", std::process::id()));
        let first = |output, reference| {
            let done = BuildBamIndex::doWork("/none/x.bam", Some(output), reference, "STRICT");
            describe(&*done.unwrap_err())
        };
        let texts = [
            first("/none/x.bai", Some("/none/r.fa")),
            first(output.to_str().unwrap(), Some("/none/r.fa")),
            first(output.to_str().unwrap(), None),
        ];
        let starts = [
            "htsjdk.samtools.SAMException: Cannot write file: ",
            "htsjdk.samtools.SAMException: Error opening file: /none/r.fa\n",
            "htsjdk.samtools.util.RuntimeIOException: java.io.FileNotFoundException: /none/x.bam (",
        ];
        for (text, start) in texts.iter().zip(starts) {
            assert!(text.starts_with(start), "{text}");
        }
        assert!(!output.exists());
    }
}
