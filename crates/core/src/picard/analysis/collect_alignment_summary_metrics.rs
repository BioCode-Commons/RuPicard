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
use super::single_pass_sam_program::{
    PackedCollector, PackedQuality, QualityProjection, file_error,
};
use super::{
    alignment_summary_metrics_collector::{
        AlignmentSummaryMetricsCollector, IndividualAlignmentSummaryMetricsCollector,
    },
    chimera_util::OrientationSet,
    metric_accumulation_level::MetricAccumulationLevel,
    single_pass_sam_program::SinglePassCollector,
};
use crate::picard::analysis::single_pass_sam_program::MetricsRead;
use crate::picard::{
    cmdline::{
        argumentcollections::reference_argument_collection::ReferenceArgumentCollection,
        command_line_program::NativeResult,
    },
    metrics::sam_record_and_reference::ReferenceRef,
    util::r_executor::RExecutor,
};
pub use ruhtsjdk::htsjdk::samtools::PairOrientation;
use ruhtsjdk::htsjdk::samtools::{
    SAMFileHeader, SAMRecord,
    metrics::MetricsFile,
    reference::ReferenceSequence,
    util::{Histogram, IOUtil, Log},
};
use rupicard_jdk::java::lang::{
    j_str::JStr,
    throwable::{JResult, JavaException},
};
use std::{
    cell::RefCell,
    path::{Path, PathBuf},
    rc::Rc,
};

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
    pub INPUT: &'a str,
    pub OUTPUT: &'a str,
    pub HISTOGRAM_FILE: Option<&'a str>,
    pub MAX_INSERT_SIZE: i32,
    pub EXPECTED_PAIR_ORIENTATIONS: OrientationSet,
    pub ADAPTER_SEQUENCE: &'a [String],
    pub METRIC_ACCUMULATION_LEVEL: Vec<MetricAccumulationLevel>,
    pub IS_BISULFITE_SEQUENCED: bool,
    pub COLLECT_ALIGNMENT_INFORMATION: bool,
    pub collector: Option<AlignmentSummaryMetricsCollector>,
    pub headers: MetricsFile<i32>,
    pub reference: Option<ReferenceRef>,
}
impl CollectAlignmentSummaryMetrics<'_> {
    pub fn makeReferenceArgumentCollection() -> CollectAlignmentRefArgCollection {
        CollectAlignmentRefArgCollection::default()
    }
    pub fn customCommandLineValidation(&self) -> NativeResult<Option<Vec<String>>> {
        if self.HISTOGRAM_FILE.is_some() {
            let r = RExecutor::default();
            if r.runningInGatkLiteDocker().map_err(|e| e.as_exception())? {
                return Ok(Some(vec!["The histogram file cannot be written because it requires R, which is not available in the GATK Lite Docker image.".into()]));
            }
            if let Err(e) = r.executeFromClasspath(
                Some(&JStr::from("picard/analysis/checkRInstallation.R")),
                Some(&[]),
            ) {
                if e.class() != "htsjdk.samtools.SAMException" {
                    return Err(e.as_exception().into());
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
impl PackedCollector for CollectAlignmentSummaryMetrics<'_> {
    fn needs_alignment(&self) -> bool {
        true
    }
    fn accept_packed(&mut self, read: &PackedQuality<'_>) -> NativeResult<()> {
        let pair = read.alignment.ok_or("Missing projected alignment")?;
        let all = self
            .collector
            .as_ref()
            .and_then(|c| c.levels.only_all_reads())
            .ok_or("Missing all-reads collector")?;
        all.borrow_mut().accept_aligned_pair(read, pair);
        Ok(())
    }
}
impl SinglePassCollector for CollectAlignmentSummaryMetrics<'_> {
    fn quality_projection(&mut self) -> Option<QualityProjection<'_>> {
        if !self.COLLECT_ALIGNMENT_INFORMATION {
            return None;
        }
        self.collector.as_ref()?.levels.only_all_reads()?;
        Some(QualityProjection { collector: self })
    }
    fn warn_if_reference_missing(&self) {
        if self.COLLECT_ALIGNMENT_INFORMATION {
            Log::getInstance("picard.analysis.CollectAlignmentSummaryMetrics").warn([
                "Without a REFERENCE_SEQUENCE, metrics pertaining to mismatch rates will not be collected!",
            ]);
        }
    }
    fn setup(&mut self, header: &SAMFileHeader, _input: &str) -> NativeResult<()> {
        IOUtil::assertFileIsWritable(self.OUTPUT).map_err(file_error)?;
        if let Some(path) = self.HISTOGRAM_FILE {
            if !self
                .METRIC_ACCUMULATION_LEVEL
                .contains(&MetricAccumulationLevel::ALL_READS)
            {
                Log::getInstance("picard.analysis.CollectAlignmentSummaryMetrics").error([
                    "ReadLength histogram is calculated on all reads only, but ALL_READS were not included in the Metric Accumulation Levels. Histogram will not be generated.",
                ]);
                self.HISTOGRAM_FILE = None;
            } else {
                IOUtil::assertFileIsWritable(path).map_err(file_error)?
            }
        }
        if header.getSequenceDictionary().isEmpty() {
            Log::getInstance("picard.analysis.CollectAlignmentSummaryMetrics").warn([format!(
                "{} has no sequence dictionary. If any reads in the file are aligned, then alignment summary metrics collection will fail.",
                std::path::absolute(self.INPUT)?.display()
            )]);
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
        self.reference = None;
        Ok(())
    }
    fn acceptRead(
        &mut self,
        rec: &SAMRecord,
        reference: Option<&ReferenceSequence>,
    ) -> NativeResult<()> {
        self.accept_cached(&MetricsRead::new(rec), reference)
    }
    fn accept_cached(
        &mut self,
        read: &MetricsRead<'_>,
        reference: Option<&ReferenceSequence>,
    ) -> NativeResult<()> {
        let rec = read.record;
        if rec.isSecondaryOrSupplementary() {
            return Ok(());
        }
        // The single-pass walker supplies one immutable sequence per contig. Share it
        // across the record/reference wrappers for that contig and every active level.
        let current = reference.map(|seq| {
            if self.reference.as_ref().is_none_or(|cached| {
                let item = cached.borrow();
                item.getContigIndex() != seq.getContigIndex() || item.getName() != seq.getName()
            }) {
                self.reference = Some(Rc::new(RefCell::new(ReferenceSequence::new(
                    seq.getName(),
                    seq.getContigIndex(),
                    seq.getBases(),
                ))));
            }
            self.reference.as_ref().unwrap().clone()
        });
        let collector = self.collector.as_mut().ok_or("Collector not initialized")?;
        if let Some(all) = collector.levels.only_all_reads() {
            // The built-in alignment collector never retains the SAM record.
            // Keep getReadGroup validation even for the all-reads route.
            all.borrow_mut().accept_borrowed(read, current.as_ref())?;
        } else {
            collector.acceptRecord(Rc::new(RefCell::new(rec.clone())), current)?;
        }
        Ok(())
    }
    fn finish(&mut self) -> NativeResult<()> {
        let levels = &mut self
            .collector
            .as_mut()
            .ok_or("Collector not initialized")?
            .levels;
        levels.finish()?;
        super::single_pass_sam_program::reset_metrics_file(&mut self.headers);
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
        file.writeFile(self.OUTPUT)?;
        if let Some(path) = self.HISTOGRAM_FILE {
            if file
                .getAllHistograms()
                .iter()
                .flatten()
                .all(|h| h.isEmpty())
            {
                Log::getInstance("picard.analysis.CollectAlignmentSummaryMetrics")
                    .warn(["No Read length histograms to plot."]);
                return Ok(());
            }
            let output = std::path::absolute(self.OUTPUT)?;
            let chart = std::path::absolute(path)?;
            let name = Path::new(self.INPUT).file_name().unwrap_or_default();
            let args = [
                Some(JStr::from(output.to_string_lossy().as_ref())),
                Some(JStr::from(chart.to_string_lossy().replace('%', "%%"))),
                Some(JStr::from(name.to_string_lossy().as_ref())),
            ];
            let status = RExecutor::default()
                .executeFromClasspath(Some(&JStr::from(HISTOGRAM_R_SCRIPT)), Some(&args))
                .map_err(|e| e.as_exception())?;
            if status != 0 {
                return Err(JavaException {
                    class: "picard.PicardException",
                    message: Some(
                        format!("R script {HISTOGRAM_R_SCRIPT} failed with return code {status}")
                            .into(),
                    ),
                }
                .into());
            }
        }
        Ok(())
    }
}
