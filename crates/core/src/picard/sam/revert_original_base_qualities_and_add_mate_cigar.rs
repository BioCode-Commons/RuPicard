//! Restore original qualities and add mate CIGAR tags when the preflight calls for it.
use super::abstract_alignment_merger::AbstractAlignmentMerger;
use crate::helpers::{
    hts_records::AlignmentIo,
    hts_records3::{QuerySorter, fix_mates},
    lifecycle::log,
    progress::{RecordForms, progress_logger},
};
use crate::picard::cmdline::command_line_program::NativeResult;
use ruhtsjdk::htsjdk::samtools::{
    FactorySamReader, SAMUtils, SamReader, SamReaderFactory, SamReaderFactoryOption, SortOrder,
    ValidationStringency, util::IOUtil,
};
use std::sync::Arc;

const CLASS: &str = "RevertOriginalBaseQualitiesAndAddMateCigar";

#[derive(Clone, Copy, PartialEq, Eq)]
pub struct CanSkipSamFile {
    message: &'static str,
    skip: bool,
}
#[allow(non_snake_case)]
impl CanSkipSamFile {
    const fn new(message: &'static str, skip: bool) -> Self {
        Self { message, skip }
    }
    const CAN_SKIP: Self = Self::new("Can skip the SAM/BAM/CRAM file", true);
    const CANNOT_SKIP_FOUND_OQ: Self = Self::new(
        "Cannot skip the SAM/BAM/CRAM as we found a record with an OQ",
        false,
    );
    const CANNOT_SKIP_FOUND_NO_MC: Self = Self::new(
        "Cannot skip the SAM/BAM/CRAM as we found a mate with no mate cigar tag",
        false,
    );
    const FOUND_NO_EVIDENCE: Self = Self::new(
        "Found no evidence of OQ or mate with no mate cigar in the first %d records.  Will continue...",
        false,
    );
    pub fn getMessage(&self, limit: i32) -> String {
        self.message.replace("%d", &limit.to_string())
    }
    pub fn canSkip(&self) -> bool {
        self.skip
    }
}

fn eager(input: &str, io: &AlignmentIo) -> NativeResult<FactorySamReader<'static>> {
    let mut factory = SamReaderFactory::makeDefault();
    factory
        .setValidationStringency(ValidationStringency::valueOf(&io.policy)?)
        .enable([SamReaderFactoryOption::EAGERLY_DECODE]);
    factory.referenceSequenceNullable(io.reference.as_deref())?;
    Ok(factory.open(input)?)
}

pub struct RevertOriginalBaseQualitiesAndAddMateCigar {
    pub io: AlignmentIo,
    pub restore: bool,
    pub limit: i32,
}
#[allow(non_snake_case)]
impl RevertOriginalBaseQualitiesAndAddMateCigar {
    pub fn new(mut io: AlignmentIo, index: Option<bool>, md5: Option<bool>) -> Self {
        io.index = index.unwrap_or(true);
        io.md5 = md5.unwrap_or(true);
        Self {
            io,
            restore: true,
            limit: 10000,
        }
    }
    pub fn doWork(&self, input: &str, output: &str, sort_order: Option<&str>) -> NativeResult<()> {
        // OUTPUT is compared below: nothing is written if the file can be skipped.
        IOUtil::assertFileIsReadable(input)?;
        IOUtil::assertFileIsWritable(output)?;
        let order = sort_order.map(SortOrder::valueOf).transpose()?;
        let skip = Self::canSkipSAMFile(input, self.limit, self.restore, &self.io)?;
        let log = log(CLASS);
        log.infoLazy(|| skip.getMessage(self.limit));
        if skip.canSkip() {
            return Ok(());
        }
        self.io.check(input, output)?;
        let mut reader = eager(input, &self.io)?;
        let mut h = reader
            .getFileHeader()
            .ok_or("Missing SAM header")?
            .tryClone()?;
        h.setSortOrder(order.unwrap_or(h.getSortOrder()));
        let header = Arc::new(h);
        let mut writer = self.io.writer(header.clone(), false, output)?;
        let mut names = QuerySorter::new(header, &self.io)?;
        let mut restored = 0i32;
        let mut paired = false;
        let mut reverting = progress_logger(CLASS, 1_000_000, " reverted OQs", "records");
        for item in reader.iterator()? {
            let mut read = item?;
            AbstractAlignmentMerger::createNewCigarsIfMapsOffEndOfReference(&mut read)?;
            if self.restore
                && let Some(oq) = read.getOriginalBaseQualities()?
            {
                read.setBaseQualities(oq);
                read.setOriginalBaseQualities(None)?;
                restored = restored.wrapping_add(1);
            }
            paired |= read.getReadPairedFlag() && !read.getReadUnmappedFlag();
            reverting.record(&read)?;
            names.add(read)?;
        }
        let _ = reader.close();
        log.infoLazy(|| format!("Reverted the original base qualities for {restored} records"));
        let mut progress = progress_logger(CLASS, 1_000_000, " mate cigars added", "records");
        let added = names.consume(|items| {
            fix_mates(items, true, false, |rec| {
                progress.addAndRecord(rec, |rec| writer.addAlignment(rec))?;
                Ok(())
            })
        })?;
        writer.close()?;
        log.infoLazy(|| format!("Updated {added} records with mate cigar"));
        if !paired {
            log.info(["Did not find any paired mapped reads."]);
        }
        Ok(())
    }
    pub fn canSkipSAMFile(
        input: &str,
        limit: i32,
        restore: bool,
        io: &AlignmentIo,
    ) -> NativeResult<CanSkipSamFile> {
        let mut reader = eager(input, io)?;
        let mut result = CanSkipSamFile::FOUND_NO_EVIDENCE;
        let mut iterator = reader.iterator()?;
        let mut examined = 0;
        // Ask first, as in Java: the next container of a CRAM file can be damaged. But take a record
        // only below the limit. It may be invalid.
        while iterator.try_has_next()? && examined < limit {
            let Some(item) = iterator.next() else { break };
            let read = item?;
            if restore && read.getOriginalBaseQualities()?.is_some() {
                result = CanSkipSamFile::CANNOT_SKIP_FOUND_OQ;
                break;
            }
            if read.getReadPairedFlag() && !read.getMateUnmappedFlag()? {
                result = if SAMUtils::getMateCigar(&read)?.is_none() {
                    CanSkipSamFile::CANNOT_SKIP_FOUND_NO_MC
                } else {
                    CanSkipSamFile::CAN_SKIP
                };
                break;
            }
            examined += 1;
        }
        if !iterator.try_has_next()? && result == CanSkipSamFile::FOUND_NO_EVIDENCE {
            result = CanSkipSamFile::CAN_SKIP;
        }
        drop(iterator);
        let _ = reader.close();
        Ok(result)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::fs;

    #[test]
    fn revert_checks_hi_on_empty_merge_insert() {
        let dir = std::env::temp_dir().join(format!("picard-revert-hi-{}", std::process::id()));
        fs::create_dir(&dir).unwrap();
        let input = dir.join("in.sam");
        let output = dir.join("out.bam");
        let header = "@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:r\tLN:500\n";
        for (names, bad, limit, fails) in [
            ("AB", 0, 1, true),
            ("AB", 0, 2, false),
            ("AB", 1, 1, false),
            ("ABCD", 3, 2, true),
            ("ACBD", 3, 2, false),
            ("CDAB", 1, 2, true),
        ] {
            let mut text = header.to_owned();
            for (i, name) in names.chars().enumerate() {
                let hi = if i == bad { "\tHI:Z:x" } else { "" };
                text.push_str(&format!(
                    "{name}\t0\tr\t{}\t60\t4M\t*\t0\t0\tACGT\tIIII{hi}\tOQ:Z:JJJJ\n",
                    i + 2
                ));
            }
            fs::write(&input, text).unwrap();
            let io = AlignmentIo {
                max_records: Some(limit),
                tmp: Some(dir.clone()),
                ..AlignmentIo::default()
            };
            let tool =
                RevertOriginalBaseQualitiesAndAddMateCigar::new(io, Some(false), Some(false));
            let result = tool.doWork(
                input.to_str().unwrap(),
                output.to_str().unwrap(),
                Some("unsorted"),
            );
            if fails {
                let error = result.unwrap_err().to_string();
                assert!(error.contains("Value for tag HI is not Number"), "{error}");
            } else {
                result.unwrap();
            }
            assert_eq!(fs::metadata(&output).unwrap().len() == 0, fails);
            fs::remove_file(&output).unwrap();
        }
        fs::remove_file(input).unwrap();
        fs::remove_dir(dir).unwrap();
    }
}
