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
use super::{
    directed::insert_size_metrics_collector::{InsertSizeMetricsCollector, histogram_error},
    metric_accumulation_level::MetricAccumulationLevel,
    single_pass_sam_program::{
        SinglePassCollector, assert_writable, input_name, write_metrics_file,
    },
};
use crate::helpers::{exceptions, lifecycle};
use crate::picard::{cmdline::command_line_program::NativeResult, util::r_executor::RExecutor};
use ruhtsjdk::htsjdk::samtools::{
    SAMFileHeader, SAMRecord, metrics::MetricsFile, reference::ReferenceSequence, util::IOUtil,
};
use rupicard_jdk::java::lang::{
    double::{self, floatToString},
    j_str::JStr,
};

const HISTOGRAM_R_SCRIPT: &str = "picard/analysis/insertSizeHistogram.R";

pub struct CollectInsertSizeMetrics<'a> {
    pub INPUT: Option<&'a str>,
    pub OUTPUT: Option<&'a str>,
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
    pub fn customCommandLineValidation(&self) -> NativeResult<Option<Vec<String>>> {
        let mut errors = Vec::new();
        if self.MINIMUM_PCT < 0.0 || self.MINIMUM_PCT > 0.5 {
            errors.push(format!("MINIMUM_PCT was set to {}. It must be between 0 and 0.5 so all data categories don't get discarded.",floatToString(self.MINIMUM_PCT)));
        }
        if self.Histogram_FILE.is_some() {
            let executor = RExecutor::default();
            if executor.runningInGatkLiteDocker()? {
                errors.push("The histogram file cannot be written because it requires R, which is not available in the GATK Lite Docker image.".into());
            }
            // These checks are independent in CollectInsertSizeMetrics.
            if let Err(e) = executor.executeFromClasspath(
                Some(&JStr::from("picard/analysis/checkRInstallation.R")),
                Some(&[]),
            ) {
                if !exceptions::is_subclass(e.class(), "htsjdk.samtools.SAMException") {
                    return Err(e.into());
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
use super::single_pass_sam_program::{BatchProgram, Counts, Plan, Totals};
impl BatchProgram for CollectInsertSizeMetrics<'_> {
    // Equivalence: EQP-METRIC-BATCHES
    fn plan(&mut self, _reference: Option<&std::sync::Arc<ReferenceSequence>>) -> Option<Plan> {
        if self.METRIC_ACCUMULATION_LEVEL.is_empty() {
            return None;
        }
        let include = self.INCLUDE_DUPLICATES;
        Some(Plan::new(
            || Ok(crate::helpers::metric_batches::Groups::new()),
            move |groups, r| {
                if let Some(arg) = InsertSizeMetricsCollector::observation(r, include)? {
                    groups.for_read(r, Vec::new)?.push(arg);
                }
                Ok(())
            },
            Totals::Insert,
        ))
    }
    // Equivalence: EQP-METRIC-BATCHES
    fn merge(&mut self, counts: Counts) -> NativeResult<()> {
        let Totals::Insert(groups) = counts.0 else {
            unreachable!("plan and owner agree")
        };
        use crate::picard::metrics::per_unit_metric_collector::PerUnitMetricCollector;
        let levels = &mut self.multiCollector.as_mut().expect("set up").levels;
        for (rg, args) in groups.rows {
            levels.accept_group(rg.as_ref(), |unit| {
                args.iter().try_for_each(|arg| unit.acceptRecord(arg))
            })?;
        }
        Ok(())
    }
}
impl SinglePassCollector for CollectInsertSizeMetrics<'_> {
    fn batch_program(&mut self) -> Option<&mut dyn BatchProgram> {
        Some(self)
    }
    fn usesNoRefReads(&self) -> bool {
        false
    }
    fn setup(&mut self, header: &SAMFileHeader, _samFile: &str) -> NativeResult<()> {
        assert_writable(self.OUTPUT)?;
        if let Some(chart) = self.Histogram_FILE {
            IOUtil::assertFileIsWritable(chart)?;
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
        self.multiCollector
            .as_mut()
            .ok_or("Collector not initialized")?
            .acceptRecord(record, reference)?;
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
            let log = lifecycle::log("CollectInsertSizeMetrics");
            log.warn([format!(
                "All data categories were discarded because they contained < {} of the total aligned paired data.",
                floatToString(self.MINIMUM_PCT)
            )]);
            let all_reads = collector.levels.getAllReadsCollector();
            let pairs = all_reads.map_or("null".to_owned(), |reads| {
                double::toString(reads.borrow().getTotalInserts())
            });
            log.warn([format!("Total mapped pairs in all categories: {pairs}")]);
            return Ok(());
        }
        let output = write_metrics_file(file, self.OUTPUT)?;
        if let Some(chart) = self.Histogram_FILE {
            let output = IOUtil::absolutePath(output)?;
            let chart = IOUtil::absolutePath(chart)?;
            let name = input_name(self.INPUT)?;
            let mut args = vec![
                Some(JStr::from(output.to_string_lossy().as_ref())),
                Some(JStr::from(chart.to_string_lossy().replace('%', "%%"))),
                Some(name),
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
