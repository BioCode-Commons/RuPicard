//! Port of `picard/analysis/SinglePassSamProgram.java` (owner: U-COLLECT).
//!
//! Native collectors share one pass over an alignment stream.

use ruhtsjdk::htsjdk::samtools::{SAMRecord, SAMRecordError, SamReader, SortOrder};

/// Keep the successful per-record path entirely in Rust.
pub(super) enum ReadError {
    Record(SAMRecordError),
    Bounds(i32, usize),
}

impl From<SAMRecordError> for ReadError {
    fn from(err: SAMRecordError) -> Self {
        Self::Record(err)
    }
}

use crate::picard::util::r_executor::RExecutor;
use ruhtsjdk::htsjdk::samtools::metrics::MetricsFile;
use rupicard_jdk::java::lang::{j_str::JStr, throwable::JavaException};
use std::path::Path;

/// Shared options for the three cycle collectors, including the original chart contract.
pub struct CycleOutput<'a> {
    pub input: &'a str,
    pub output: &'a str,
    pub chart: Option<&'a str>,
    pub aligned_only: bool,
    pub pf_only: bool,
    pub headers: MetricsFile<i32>,
}
impl CycleOutput<'_> {
    pub(super) fn validate(&self) -> NativeResult<Option<Vec<String>>> {
        if self.chart.is_none() {
            return Ok(None);
        }
        let executor = RExecutor::default();
        if executor
            .runningInGatkLiteDocker()
            .map_err(|e| e.as_exception())?
        {
            return Ok(Some(vec!["The histogram file cannot be written because it requires R, which is not available in the GATK Lite Docker image.".into()]));
        }
        if let Err(e) = executor.executeFromClasspath(
            Some(&JStr::from("picard/analysis/checkRInstallation.R")),
            Some(&[]),
        ) {
            if e.class() == "htsjdk.samtools.SAMException" {
                return Ok(Some(vec![
                    "R is not installed on this machine. It is required for creating the chart."
                        .into(),
                ]));
            }
            return Err(e.as_exception().into());
        }
        Ok(None)
    }
    pub(super) fn subtitle(&self, header: &SAMFileHeader) -> NativeResult<String> {
        if let Some(chart) = self.chart {
            IOUtil::assertFileIsWritable(chart)?;
        }
        Ok(match header.getReadGroups() {
            [group] => group.getLibrary().unwrap_or_default().to_owned(),
            _ => String::new(),
        })
    }
    pub(super) fn skip(&self, rec: &SAMRecord) -> bool {
        (self.pf_only && rec.getReadFailsVendorQualityCheckFlag())
            || (self.aligned_only && rec.getReadUnmappedFlag())
            || rec.isSecondaryOrSupplementary()
    }
    pub(super) fn plot(
        &self,
        subtitle: &str,
        script: &str,
        failure_name: &str,
    ) -> NativeResult<()> {
        let Some(chart) = self.chart else {
            return Ok(());
        };
        let output = std::path::absolute(self.output)?;
        let chart = std::path::absolute(chart)?;
        let name = Path::new(self.input).file_name().unwrap_or_default();
        let args = [
            Some(JStr::from(output.to_string_lossy().as_ref())),
            Some(JStr::from(chart.to_string_lossy().replace('%', "%%"))),
            Some(JStr::from(name.to_string_lossy().as_ref())),
            Some(JStr::from(subtitle)),
        ];
        let status = RExecutor::default()
            .executeFromClasspath(
                Some(&JStr::from(format!("picard/analysis/{script}"))),
                Some(&args),
            )
            .map_err(|e| e.as_exception())?;
        if status != 0 {
            return Err(JavaException {
                class: "picard.PicardException",
                message: Some(
                    format!("R script {failure_name} failed with return code {status}").into(),
                ),
            }
            .into());
        }
        Ok(())
    }
}

use crate::helpers::hts_records::AlignmentIo;
use crate::picard::cmdline::{
    argumentcollections::required_output_argument_collection::RequiredOutputArgumentCollection,
    command_line_program::NativeResult,
};
use crate::picard::util::sequence_dictionary_utils::SequenceDictionaryUtils;
use ruhtsjdk::htsjdk::samtools::{
    SAMFileHeader,
    reference::{ReferenceSequence, ReferenceSequenceFileWalker},
    util::IOUtil,
};

/// Each collector receives the same alignment and reference before any early stop.
#[allow(non_snake_case)]
pub trait SinglePassCollector {
    fn usesNoRefReads(&self) -> bool {
        true
    }
    fn setup(&mut self, header: &SAMFileHeader, input: &str) -> NativeResult<()>;
    fn acceptRead(
        &mut self,
        record: &SAMRecord,
        reference: Option<&ReferenceSequence>,
    ) -> NativeResult<()>;
    fn finish(&mut self) -> NativeResult<()>;
}

pub struct SinglePassSamProgram<'a> {
    pub input: &'a str,
    pub io: AlignmentIo,
    pub assume_sorted: bool,
    pub stop_after: i64,
}
#[allow(non_snake_case)]
impl SinglePassSamProgram<'_> {
    pub fn getOutputArgumentCollection<'a>() -> RequiredOutputArgumentCollection<'a> {
        RequiredOutputArgumentCollection::new()
    }
    pub fn setReferenceSequence(&mut self, path: Option<&str>) {
        self.io.reference = path.map(Into::into);
    }
    pub fn doWork(&self, collector: &mut dyn SinglePassCollector) -> NativeResult<()> {
        self.makeItSo(&mut [collector])
    }
    pub fn makeItSo(&self, collectors: &mut [&mut dyn SinglePassCollector]) -> NativeResult<()> {
        IOUtil::assertFileIsReadable(self.input)?;
        let mut reader = self.io.reader(self.input)?;
        let header = reader.getSharedFileHeader().ok_or("Missing SAM header")?;
        let mut walker = if let Some(path) = self.io.reference.as_deref() {
            IOUtil::assertFileIsReadable(path)?;
            let ref_reader = ReferenceSequenceFileWalker::fromPath(path)?;
            let dict = header.getSequenceDictionary();
            if !dict.isEmpty() {
                SequenceDictionaryUtils::assertSequenceDictionariesEqual(
                    Some(dict),
                    self.input,
                    ref_reader.getSequenceDictionary(),
                    &path.to_string_lossy(),
                )?;
            }
            Some(ref_reader)
        } else {
            None
        };
        let order = header.getSortOrder();
        if order != SortOrder::coordinate && !self.assume_sorted {
            let input = std::path::absolute(self.input)?;
            return Err(JavaException{
                class:"picard.PicardException",
                message:Some(format!("File {} should be coordinate sorted but the header says the sort order is {order:?}. If you believe the file to be coordinate sorted you may pass ASSUME_SORTED=true",input.display()).into())
            }.into());
        }
        let mut all_records = false;
        for collector in collectors.iter_mut() {
            collector.setup(&header, self.input)?;
            all_records |= collector.usesNoRefReads();
        }
        for (index, item) in reader.iterator()?.enumerate() {
            let record = item?;
            let reference = if let Some(w) = walker.as_mut() {
                let i = record.getReferenceIndex()?;
                if i == SAMRecord::NO_ALIGNMENT_REFERENCE_INDEX {
                    None
                } else {
                    Some(w.get(i)?)
                }
            } else {
                None
            };
            for collector in collectors.iter_mut() {
                collector.acceptRead(&record, reference)?;
            }
            if self.stop_after > 0 && (index as i64) + 1 >= self.stop_after {
                break;
            }
            if !all_records
                && record.getReferenceIndex()? == SAMRecord::NO_ALIGNMENT_REFERENCE_INDEX
            {
                break;
            }
        }
        drop(reader);
        for collector in collectors {
            collector.finish()?;
        }
        Ok(())
    }
}
