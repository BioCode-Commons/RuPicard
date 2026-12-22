/*
 * The MIT License
 *
 * Copyright (c) 2013 The Broad Institute
 *
 * Permission is hereby granted, free of charge, to any person obtaining a copy
 * of this software and associated documentation files (the "Software"), to deal
 * in the Software without restriction, including without limitation the rights
 * to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
 * copies of the Software, and to permit persons to whom the Software is
 * furnished to do so, subject to the following conditions:
 *
 * The above copyright notice and this permission notice shall be included in
 * all copies or substantial portions of the Software.
 *
 * THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
 * IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
 * FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
 * AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
 * LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
 * OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN
 * THE SOFTWARE.
 */

#![allow(non_snake_case)]
use super::{
    metric_accumulation_level::MetricAccumulationLevel,
    rrbs_metrics_collector::RrbsMetricsCollector,
};
use crate::{
    helpers::hts_records::AlignmentIo,
    picard::{
        cmdline::{
            argumentcollections::reference_argument_collection::ReferenceArgumentCollection,
            command_line_program::NativeResult,
        },
        metrics::{multilevel_metrics::MetricBean, sam_record_and_reference::ReferenceRef},
        util::r_executor::RExecutor,
    },
};
use ruhtsjdk::htsjdk::samtools::{
    SamReader, SortOrder,
    metrics::MetricsFile,
    reference::{ReferenceSequence, ReferenceSequenceFileWalker},
    util::IOUtil,
};
use rupicard_jdk::java::{
    lang::{
        j_str::JStr,
        throwable::{JResult, JavaException},
    },
    util::hash_set::HashSet,
};
use std::{cell::RefCell, path::PathBuf, rc::Rc};

const R_SCRIPT: &str = "picard/analysis/rrbsQc.R";
#[derive(Default)]
pub struct CollectRrbsMetricsReferenceArgumentCollection {
    pub REFERENCE: Option<PathBuf>,
}
impl ReferenceArgumentCollection for CollectRrbsMetricsReferenceArgumentCollection {
    fn getReferenceFile(&self) -> JResult<Option<PathBuf>> {
        Ok(self.REFERENCE.clone())
    }
}
pub struct CollectRrbsMetrics<'a> {
    pub INPUT: &'a str,
    pub METRICS_FILE_PREFIX: String,
    pub REFERENCE_SEQUENCE: PathBuf,
    pub MINIMUM_READ_LENGTH: i32,
    pub C_QUALITY_THRESHOLD: i32,
    pub NEXT_BASE_QUALITY_THRESHOLD: i32,
    pub MAX_MISMATCH_RATE: f64,
    pub SEQUENCE_NAMES: &'a [String],
    pub ASSUME_SORTED: bool,
    pub METRIC_ACCUMULATION_LEVEL: Vec<MetricAccumulationLevel>,
    pub DO_NOT_CREATE_PLOTS: bool,
    pub policy: &'a str,
    pub summary: MetricsFile<i32>,
    pub details: MetricsFile<i32>,
}
impl CollectRrbsMetrics<'_> {
    pub const DETAIL_FILE_EXTENSION: &'static str = "rrbs_detail_metrics";
    pub const SUMMARY_FILE_EXTENSION: &'static str = "rrbs_summary_metrics";
    pub const PDF_FILE_EXTENSION: &'static str = "rrbs_qc.pdf";
    pub fn makeReferenceArgumentCollection() -> CollectRrbsMetricsReferenceArgumentCollection {
        CollectRrbsMetricsReferenceArgumentCollection::default()
    }
    pub fn orderedSequenceNames(names: &[String]) -> NativeResult<Vec<String>> {
        let mut set = HashSet::<String>::new();
        for value in names {
            set.add(value.clone()).map_err(|e| format!("{e:?}"))?;
        }
        Ok(set.iter().map_err(|e| format!("{e:?}"))?.cloned().collect())
    }
    pub fn doWork(&mut self) -> NativeResult<i32> {
        if !self.METRICS_FILE_PREFIX.ends_with('.') {
            self.METRICS_FILE_PREFIX.push('.')
        }
        let path = |suffix: &str| format!("{}{suffix}", self.METRICS_FILE_PREFIX);
        let summary = path(Self::SUMMARY_FILE_EXTENSION);
        let details = path(Self::DETAIL_FILE_EXTENSION);
        let plot = path(Self::PDF_FILE_EXTENSION);
        self.assertIoFiles(&summary, &details, &plot)?;
        let io = AlignmentIo {
            reference: Some(self.REFERENCE_SEQUENCE.clone()),
            policy: self.policy.into(),
            ..Default::default()
        };
        let mut reader = io.reader(self.INPUT)?;
        let header = reader.getSharedFileHeader().ok_or("Missing SAM header")?;
        if !self.ASSUME_SORTED && header.getSortOrder() != SortOrder::coordinate {
            return Err(JavaException {
                class: "picard.PicardException",
                message: Some(
                    format!(
                        "The input file {} does not appear to be coordinate sorted",
                        std::path::absolute(self.INPUT)?.display()
                    )
                    .into(),
                ),
            }
            .into());
        }
        let mut walker = ReferenceSequenceFileWalker::fromPath(&self.REFERENCE_SEQUENCE)?;
        let mut collector = RrbsMetricsCollector::new(
            &self.METRIC_ACCUMULATION_LEVEL,
            header.getReadGroups(),
            self.C_QUALITY_THRESHOLD,
            self.NEXT_BASE_QUALITY_THRESHOLD,
            self.MINIMUM_READ_LENGTH,
            self.MAX_MISMATCH_RATE,
        )?;
        let mut reference: Option<ReferenceRef> = None;
        for record in reader.iterator()? {
            let rec = record?;
            if rec.getReadUnmappedFlag() || self.isSequenceFiltered(rec.getReferenceName()) {
                continue;
            }
            let index = rec.getReferenceIndex()?;
            if reference
                .as_ref()
                .is_none_or(|r| r.borrow().getContigIndex() != index)
            {
                let seq = walker.get(index)?;
                reference = Some(Rc::new(RefCell::new(ReferenceSequence::new(
                    seq.getName(),
                    seq.getContigIndex(),
                    seq.getBases(),
                ))));
            }
            // Transfer ownership once and share this record across active levels.
            collector
                .levels
                .acceptRecord(Some(Rc::new(RefCell::new(rec))), reference.clone())?;
        }
        collector.levels.finish()?;
        let mut file = Vec::new();
        collector.levels.addAllLevelsToFile(Some(&mut file))?;
        for row in file {
            self.summary.addMetric(
                row.getSummaryMetrics()
                    .ok_or("Missing RRBS summary")?
                    .borrow()
                    .to_metric_base(),
            );
            let list = row.getDetailMetrics().ok_or("Missing RRBS details")?;
            for metric in list.borrow().iter() {
                self.details.addMetric(
                    metric
                        .as_ref()
                        .ok_or("Missing RRBS row")?
                        .borrow()
                        .to_metric_base(),
                );
            }
        }
        self.summary.writeFile(&summary)?;
        self.details.writeFile(&details)?;
        if !self.DO_NOT_CREATE_PLOTS {
            let args = [
                Some(JStr::from(
                    std::path::absolute(details)?.to_string_lossy().as_ref(),
                )),
                Some(JStr::from(
                    std::path::absolute(summary)?.to_string_lossy().as_ref(),
                )),
                Some(JStr::from(
                    std::path::absolute(plot)?
                        .to_string_lossy()
                        .replace('%', "%%"),
                )),
            ];
            // The stock command does not inspect R's return code.
            RExecutor::default()
                .executeFromClasspath(Some(&JStr::from(R_SCRIPT)), Some(&args))
                .map_err(|e| e.as_exception())?;
        }
        drop(reader);
        Ok(0)
    }
    fn isSequenceFiltered(&self, sequenceName: &str) -> bool {
        !self.SEQUENCE_NAMES.is_empty() && !self.SEQUENCE_NAMES.iter().any(|s| s == sequenceName)
    }
    fn assertIoFiles(
        &self,
        summaryFile: &str,
        detailsFile: &str,
        plotsFile: &str,
    ) -> NativeResult<()> {
        IOUtil::assertFileIsReadable(self.INPUT)?;
        IOUtil::assertFileIsReadable(&self.REFERENCE_SEQUENCE)?;
        IOUtil::assertFileIsWritable(summaryFile)?;
        IOUtil::assertFileIsWritable(detailsFile)?;
        if !self.DO_NOT_CREATE_PLOTS {
            IOUtil::assertFileIsWritable(plotsFile)?
        }
        Ok(())
    }
    pub fn customCommandLineValidation(&self) -> NativeResult<Option<Vec<String>>> {
        let mut errors = Vec::new();
        if self.MAX_MISMATCH_RATE < 0.0 || self.MAX_MISMATCH_RATE > 1.0 {
            errors.push("MAX_MISMATCH_RATE must be in the range of 0-1".into())
        }
        if self.C_QUALITY_THRESHOLD < 0 {
            errors.push("C_QUALITY_THRESHOLD must be >= 0".into())
        }
        if self.NEXT_BASE_QUALITY_THRESHOLD < 0 {
            errors.push("NEXT_BASE_QUALITY_THRESHOLD must be >= 0".into())
        }
        if self.MINIMUM_READ_LENGTH <= 0 {
            errors.push("MINIMUM_READ_LENGTH must be > 0".into())
        }
        if !self.DO_NOT_CREATE_PLOTS {
            let r = RExecutor::default();
            if r.runningInGatkLiteDocker().map_err(|e| e.as_exception())? {
                errors.push("The histogram file cannot be written because it requires R, which is not available in the GATK Lite Docker image.".into());
            }
            if let Err(e) = r.executeFromClasspath(
                Some(&JStr::from("picard/analysis/checkRInstallation.R")),
                Some(&[]),
            ) {
                if e.class() != "htsjdk.samtools.SAMException" {
                    return Err(e.as_exception().into());
                }
                errors.push(
                    "R is not installed on this machine. It is required for creating the chart."
                        .into(),
                );
            }
        }
        Ok((!errors.is_empty()).then_some(errors))
    }
}
