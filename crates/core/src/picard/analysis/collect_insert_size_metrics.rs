/*
 * The MIT License
 *
 * Copyright (c) 2012 The Broad Institute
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
    directed::insert_size_metrics_collector::{InsertSizeMetricsCollector, histogram_error},
    metric_accumulation_level::MetricAccumulationLevel,
    single_pass_sam_program::SinglePassCollector,
};
use crate::picard::analysis::single_pass_sam_program::MetricsRead;
use crate::picard::{cmdline::command_line_program::NativeResult, util::r_executor::RExecutor};
use ruhtsjdk::htsjdk::samtools::{
    SAMFileHeader, SAMRecord,
    metrics::MetricsFile,
    reference::ReferenceSequence,
    util::{IOUtil, Log},
};
use rupicard_jdk::java::lang::{j_str::JStr, throwable::JavaException};
use std::path::Path;

const HISTOGRAM_R_SCRIPT: &str = "picard/analysis/insertSizeHistogram.R";

pub struct CollectInsertSizeMetrics<'a> {
    pub INPUT: &'a str,
    pub OUTPUT: &'a str,
    pub Histogram_FILE: Option<&'a str>,
    pub DEVIATIONS: f64,
    pub HISTOGRAM_WIDTH: Option<i32>,
    pub MIN_HISTOGRAM_WIDTH: Option<i32>,
    pub MINIMUM_PCT: f32,
    pub METRIC_ACCUMULATION_LEVEL: Vec<MetricAccumulationLevel>,
    pub INCLUDE_DUPLICATES: bool,
    pub multiCollector: Option<InsertSizeMetricsCollector>,
    pub headers: MetricsFile<i32>,
}
impl CollectInsertSizeMetrics<'_> {
    pub fn parse_minimum(value: &str) -> Option<f32> {
        rupicard_jdk::java::lang::double::parseFloat(&JStr::from(value)).ok()
    }
    pub fn minimum_text(value: f32) -> String {
        rupicard_jdk::java::lang::double::floatToString(value)
    }
    pub fn customCommandLineValidation(&self) -> NativeResult<Option<Vec<String>>> {
        let mut errors = Vec::new();
        if self.MINIMUM_PCT < 0.0 || self.MINIMUM_PCT > 0.5 {
            errors.push(format!("MINIMUM_PCT was set to {}. It must be between 0 and 0.5 so all data categories don't get discarded.",Self::minimum_text(self.MINIMUM_PCT)));
        }
        if self.Histogram_FILE.is_some() {
            let executor = RExecutor::default();
            if executor
                .runningInGatkLiteDocker()
                .map_err(|e| e.as_exception())?
            {
                errors.push("The histogram file cannot be written because it requires R, which is not available in the GATK Lite Docker image.".into());
            }
            // These checks are independent in CollectInsertSizeMetrics.
            if let Err(e) = executor.executeFromClasspath(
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
impl PackedCollector for CollectInsertSizeMetrics<'_> {
    fn insert_sizes_only(&self) -> bool {
        true
    }
    fn needs_alignment(&self) -> bool {
        true
    }
    fn accept_packed(&mut self, read: &PackedQuality<'_>) -> NativeResult<()> {
        let pair = read.alignment.ok_or("Missing projected alignment")?;
        if read.second && (!read.duplicate || self.INCLUDE_DUPLICATES) && pair.insert_size != 0 {
            self.multiCollector
                .as_mut()
                .ok_or("Collector not initialized")?
                .accept_projected_pair(pair.insert_size.wrapping_abs(), read.orientation(pair))?;
        }
        Ok(())
    }
}
impl SinglePassCollector for CollectInsertSizeMetrics<'_> {
    fn quality_projection(&mut self) -> Option<QualityProjection<'_>> {
        self.multiCollector.as_ref()?.levels.only_all_reads()?;
        Some(QualityProjection { collector: self })
    }
    fn usesNoRefReads(&self) -> bool {
        false
    }
    fn setup(&mut self, header: &SAMFileHeader, _samFile: &str) -> NativeResult<()> {
        IOUtil::assertFileIsWritable(self.OUTPUT).map_err(file_error)?;
        if let Some(chart) = self.Histogram_FILE {
            IOUtil::assertFileIsWritable(chart).map_err(file_error)?;
        }
        self.multiCollector = Some(InsertSizeMetricsCollector::new(
            &self.METRIC_ACCUMULATION_LEVEL,
            header.getReadGroups(),
            self.MINIMUM_PCT.into(),
            self.HISTOGRAM_WIDTH,
            self.MIN_HISTOGRAM_WIDTH,
            self.DEVIATIONS,
            self.INCLUDE_DUPLICATES,
        )?);
        Ok(())
    }
    fn acceptRead(
        &mut self,
        record: &SAMRecord,
        reference: Option<&ReferenceSequence>,
    ) -> NativeResult<()> {
        self.accept_cached(&MetricsRead::new(record), reference)
    }
    fn accept_cached(
        &mut self,
        read: &MetricsRead<'_>,
        _reference: Option<&ReferenceSequence>,
    ) -> NativeResult<()> {
        self.multiCollector
            .as_mut()
            .ok_or("Collector not initialized")?
            .accept_cached(read)?;
        Ok(())
    }
    fn finish(&mut self) -> NativeResult<()> {
        let collector = self
            .multiCollector
            .as_mut()
            .ok_or("Collector not initialized")?;
        collector.levels.finish()?;
        let file = &mut self.headers;
        collector.levels.addAllLevelsToFile(Some(file))?;
        if file.getNumHistograms() == 0 {
            // Picard does not create or overwrite the output when no orientation qualifies.
            let log = Log::getInstance("picard.analysis.CollectInsertSizeMetrics");
            log.warn([format!(
                "All data categories were discarded because they contained < {} of the total aligned paired data.",
                Self::minimum_text(self.MINIMUM_PCT)
            )]);
            let total = collector.levels.getAllReadsCollector().map_or_else(
                || "null".to_owned(),
                |group| {
                    rupicard_jdk::java::lang::double::toString(group.borrow().getTotalInserts())
                },
            );
            log.warn([format!("Total mapped pairs in all categories: {total}")]);
            return Ok(());
        }
        file.writeFile(self.OUTPUT)?;
        if let Some(chart) = self.Histogram_FILE {
            let output = std::path::absolute(self.OUTPUT)?;
            let chart = std::path::absolute(chart)?;
            let name = Path::new(self.INPUT).file_name().unwrap_or_default();
            let mut args = vec![
                Some(JStr::from(output.to_string_lossy().as_ref())),
                Some(JStr::from(chart.to_string_lossy().replace('%', "%%"))),
                Some(JStr::from(name.to_string_lossy().as_ref())),
            ];
            if let Some(width) = self.HISTOGRAM_WIDTH {
                args.push(Some(JStr::from(width.to_string())));
            } else if let Some(min) = self.MIN_HISTOGRAM_WIDTH {
                let mut max = i32::MIN;
                for h in file.getAllHistograms().iter().flatten() {
                    max = max.max(h.getMax().map_err(histogram_error)? as i32);
                }
                args.push(Some(JStr::from(max.max(min).to_string())));
            }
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
