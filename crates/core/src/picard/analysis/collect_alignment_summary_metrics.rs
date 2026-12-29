/*
 * The MIT License
 *
 * Copyright (c) 2020 The Broad Institute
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
    alignment_summary_metrics_collector::{
        AlignmentSummaryMetricsCollector, IndividualAlignmentSummaryMetricsCollector,
    },
    chimera_util::OrientationSet,
    metric_accumulation_level::MetricAccumulationLevel,
    single_pass_sam_program::{
        SinglePassCollector, assert_writable, input_name, write_metrics_file,
    },
};
use crate::helpers::paths::absolute_path;
use crate::helpers::{
    exceptions::{self, null},
    lifecycle,
};
use crate::picard::{
    cmdline::{
        argumentcollections::reference_argument_collection::ReferenceArgumentCollection,
        command_line_program::NativeResult,
    },
    util::r_executor::RExecutor,
};
pub use ruhtsjdk::htsjdk::samtools::PairOrientation;
use ruhtsjdk::htsjdk::samtools::{
    SAMFileHeader, SAMRecord,
    metrics::MetricsFile,
    reference::ReferenceSequence,
    util::{Histogram, IOUtil},
};
use rupicard_jdk::java::lang::{j_str::JStr, throwable::JResult};
use std::path::PathBuf;

const CLASS: &str = "CollectAlignmentSummaryMetrics";
const HISTOGRAM_R_SCRIPT: &str = "picard/analysis/readLengthDistribution.R";

#[derive(Default)]
pub struct CollectAlignmentRefArgCollection {
    pub REFERENCE_SEQUENCE: Option<PathBuf>,
}
impl ReferenceArgumentCollection for CollectAlignmentRefArgCollection {
    fn getReferenceFile(&self) -> JResult<Option<PathBuf>> {
        Ok(self.REFERENCE_SEQUENCE.clone())
    }
}
pub struct CollectAlignmentSummaryMetrics<'a> {
    pub INPUT: Option<&'a str>,
    pub REFERENCE_SEQUENCE: Option<&'a str>,
    pub OUTPUT: Option<&'a str>,
    pub HISTOGRAM_FILE: Option<&'a str>,
    pub MAX_INSERT_SIZE: i32,
    pub EXPECTED_PAIR_ORIENTATIONS: OrientationSet,
    pub ADAPTER_SEQUENCE: &'a [String],
    pub METRIC_ACCUMULATION_LEVEL: Vec<MetricAccumulationLevel>,
    pub IS_BISULFITE_SEQUENCED: bool,
    pub COLLECT_ALIGNMENT_INFORMATION: bool,
    pub collector: Option<AlignmentSummaryMetricsCollector>,
    pub headers: MetricsFile<i32>,
}
impl CollectAlignmentSummaryMetrics<'_> {
    pub fn makeReferenceArgumentCollection() -> CollectAlignmentRefArgCollection {
        CollectAlignmentRefArgCollection::default()
    }
    pub fn customCommandLineValidation(&self) -> NativeResult<Option<Vec<String>>> {
        if self.HISTOGRAM_FILE.is_some() {
            let r = RExecutor::default();
            if r.runningInGatkLiteDocker()? {
                return Ok(Some(vec!["The histogram file cannot be written because it requires R, which is not available in the GATK Lite Docker image.".into()]));
            }
            if let Err(e) = r.executeFromClasspath(
                Some(&JStr::from("picard/analysis/checkRInstallation.R")),
                Some(&[]),
            ) {
                if !exceptions::is_subclass(e.class(), "htsjdk.samtools.SAMException") {
                    return Err(e.into());
                }
                return Ok(Some(vec![
                    "R is not installed on this machine. It is required for creating the chart."
                        .into(),
                ]));
            }
        }
        Ok(None)
    }
    fn addAllHistogramToMetrics(
        file: &mut MetricsFile<i32>,
        label: &str,
        metricsCollector: Option<&mut IndividualAlignmentSummaryMetricsCollector>,
    ) {
        if let Some(collector) = metricsCollector {
            Self::addHistogramToMetrics(file, label, collector.getReadHistogram())
        }
    }
    fn addAlignedHistogramToMetrics(
        file: &mut MetricsFile<i32>,
        label: &str,
        metricsCollector: Option<&mut IndividualAlignmentSummaryMetricsCollector>,
    ) {
        if let Some(collector) = metricsCollector {
            Self::addHistogramToMetrics(file, label, collector.getAlignedReadHistogram())
        }
    }
    fn addHistogramToMetrics(
        file: &mut MetricsFile<i32>,
        label: &str,
        readHistogram: &mut Histogram<i32>,
    ) {
        readHistogram.setBinLabel("READ_LENGTH");
        readHistogram.setValueLabel(label);
        file.addHistogram(Histogram::copyOf(readHistogram));
    }
}
use super::single_pass_sam_program::{BatchProgram, Counts, Plan, Totals};
impl BatchProgram for CollectAlignmentSummaryMetrics<'_> {
    // Equivalence: EQP-METRIC-BATCHES
    fn plan(&mut self, _reference: Option<&std::sync::Arc<ReferenceSequence>>) -> Option<Plan> {
        if self.METRIC_ACCUMULATION_LEVEL.is_empty() {
            return None;
        }
        Some(self.collector.as_ref()?.plan(_reference))
    }
    fn merge(&mut self, counts: Counts) -> NativeResult<()> {
        let Totals::Alignment(rows) = counts.0 else {
            unreachable!("plan and owner agree")
        };
        self.collector.as_mut().expect("set up").merge(rows)
    }
}
impl SinglePassCollector for CollectAlignmentSummaryMetrics<'_> {
    fn batch_program(&mut self) -> Option<&mut dyn BatchProgram> {
        Some(self)
    }
    fn setup(&mut self, header: &SAMFileHeader, _input: &str) -> NativeResult<()> {
        assert_writable(self.OUTPUT)?;
        if let Some(path) = self.HISTOGRAM_FILE {
            if !self
                .METRIC_ACCUMULATION_LEVEL
                .contains(&MetricAccumulationLevel::ALL_READS)
            {
                lifecycle::log(CLASS).error(["ReadLength histogram is calculated on all reads only, but ALL_READS were not included in the Metric Accumulation Levels. Histogram will not be generated."]);
                self.HISTOGRAM_FILE = None;
            } else {
                IOUtil::assertFileIsWritable(path)?
            }
        }
        if header.getSequenceDictionary().isEmpty() {
            let input = self.INPUT.ok_or_else(|| {
                null(
                    r#"Cannot invoke "java.io.File.getAbsoluteFile()" because "this.INPUT" is null"#,
                )
            })?;
            lifecycle::log(CLASS).warn([format!(
                "{} has no sequence dictionary. If any reads in the file are aligned, then alignment summary metrics collection will fail.",
                absolute_path(input.as_ref()).display()
            )]);
        }
        if self.REFERENCE_SEQUENCE.is_none() && self.COLLECT_ALIGNMENT_INFORMATION {
            lifecycle::log(CLASS).warn(["Without a REFERENCE_SEQUENCE, metrics pertaining to mismatch rates will not be collected!"]);
        }
        self.collector = Some(AlignmentSummaryMetricsCollector::new(
            &self.METRIC_ACCUMULATION_LEVEL,
            header.getReadGroups(),
            self.COLLECT_ALIGNMENT_INFORMATION,
            self.ADAPTER_SEQUENCE,
            self.MAX_INSERT_SIZE,
            self.EXPECTED_PAIR_ORIENTATIONS.clone(),
            self.IS_BISULFITE_SEQUENCED,
        )?);
        Ok(())
    }
    fn acceptRead(
        &mut self,
        rec: &SAMRecord,
        reference: Option<&ReferenceSequence>,
    ) -> NativeResult<()> {
        if rec.isSecondaryOrSupplementary() {
            return Ok(());
        }
        let collector = self.collector.as_mut().ok_or("Collector not initialized")?;
        let levels = &mut collector.levels;
        levels.accept_borrowed(rec, |group| group.accept_read(rec, reference))?;
        Ok(())
    }
    fn finish(&mut self) -> NativeResult<()> {
        let levels = &mut self
            .collector
            .as_mut()
            .ok_or("Collector not initialized")?
            .levels;
        levels.finish()?;
        let file = &mut self.headers;
        levels.addAllLevelsToFile(Some(file))?;
        if let Some(group) = levels.getAllReadsCollector() {
            let mut group = group.borrow_mut();
            Self::addAllHistogramToMetrics(
                file,
                "PAIRED_TOTAL_LENGTH_COUNT",
                Some(&mut group.pairCollector),
            );
            Self::addAlignedHistogramToMetrics(
                file,
                "PAIRED_ALIGNED_LENGTH_COUNT",
                Some(&mut group.pairCollector),
            );
            Self::addAllHistogramToMetrics(
                file,
                "UNPAIRED_TOTAL_LENGTH_COUNT",
                Some(&mut group.unpairedCollector),
            );
            Self::addAlignedHistogramToMetrics(
                file,
                "UNPAIRED_ALIGNED_LENGTH_COUNT",
                Some(&mut group.unpairedCollector),
            );
        }
        let output = write_metrics_file(file, self.OUTPUT)?;
        if let Some(path) = self.HISTOGRAM_FILE {
            if file
                .getAllHistograms()
                .iter()
                .flatten()
                .all(|h| h.isEmpty())
            {
                lifecycle::log(CLASS).warn(["No Read length histograms to plot."]);
                return Ok(());
            }
            let output = IOUtil::absolutePath(output)?;
            let chart = IOUtil::absolutePath(path)?;
            let name = input_name(self.INPUT)?;
            let args = [
                Some(JStr::from(output.to_string_lossy().as_ref())),
                Some(JStr::from(chart.to_string_lossy().replace('%', "%%"))),
                Some(name),
            ];
            let status = RExecutor::default()
                .executeFromClasspath(Some(&JStr::from(HISTOGRAM_R_SCRIPT)), Some(&args))?;
            if status != 0 {
                return Err(exceptions::error(
                    "picard.PicardException",
                    format!("R script {HISTOGRAM_R_SCRIPT} failed with return code {status}"),
                )
                .into());
            }
        }
        Ok(())
    }
}
