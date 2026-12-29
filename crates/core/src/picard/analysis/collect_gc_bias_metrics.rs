//! Port of `picard/analysis/CollectGcBiasMetrics.java` (owner: T12).

#![allow(non_snake_case)]
use super::{
    gc_bias_metrics_collector::GcBiasMetricsCollector,
    gc_bias_utils::GcBiasUtils,
    metric_accumulation_level::MetricAccumulationLevel,
    single_pass_sam_program::{SinglePassCollector, assert_writable, write_metrics_file},
};
use crate::helpers::exceptions;
use crate::picard::{
    cmdline::command_line_program::NativeResult,
    metrics::{multilevel_metrics::MetricBean, sam_record_and_reference::ReferenceRef},
    util::r_executor::RExecutor,
};
use ruhtsjdk::htsjdk::samtools::{SAMFileHeader, SAMRecord};
use ruhtsjdk::htsjdk::samtools::{
    metrics::MetricsFile, reference::ReferenceSequence, util::IOUtil,
};
use rupicard_jdk::java::lang::j_str::JStr;
use std::{cell::RefCell, path::Path, rc::Rc};

const R_SCRIPT: &str = "picard/analysis/gcBias.R";
const BINS: i32 = 101;
pub struct CollectGcBiasMetrics<'a> {
    pub OUTPUT: Option<&'a str>,
    pub SUMMARY_OUTPUT: Option<&'a str>,
    pub CHART_OUTPUT: Option<&'a str>,
    pub REFERENCE_SEQUENCE: Option<&'a str>,
    pub SCAN_WINDOW_SIZE: i32,
    // Picard 3.5.0 reports this parameter but never applies it to the calculations.
    pub MINIMUM_GENOME_FRACTION: f64,
    pub METRIC_ACCUMULATION_LEVEL: Vec<MetricAccumulationLevel>,
    pub IS_BISULFITE_SEQUENCED: bool,
    pub ALSO_IGNORE_DUPLICATES: bool,
    pub multiCollector: Option<GcBiasMetricsCollector>,
    pub details: MetricsFile<i32>,
    pub summary: MetricsFile<i32>,
    pub reference: Option<ReferenceRef>,
}
impl CollectGcBiasMetrics<'_> {
    pub fn customCommandLineValidation(&self) -> NativeResult<Option<Vec<String>>> {
        if self.CHART_OUTPUT.is_some() {
            let executor = RExecutor::default();
            if executor.runningInGatkLiteDocker()? {
                return Ok(Some(vec!["The histogram file cannot be written because it requires R, which is not available in the GATK Lite Docker image.".into()]));
            }
            if let Err(e) = executor.executeFromClasspath(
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
    fn writeResultsToFiles(&mut self) -> NativeResult<()> {
        let mut file = Vec::new();
        self.multiCollector
            .as_mut()
            .ok_or("Collector not initialized")?
            .levels
            .addAllLevelsToFile(Some(&mut file))?;
        for metrics in file {
            let details = metrics.DETAILS.ok_or("Missing GC detail file")?;
            for row in details.borrow().getMetrics() {
                self.details.addMetric(row.clone());
            }
            self.summary.addMetric(
                metrics
                    .SUMMARY
                    .ok_or("Missing GC summary")?
                    .borrow()
                    .to_metric_base(),
            );
        }
        let output = write_metrics_file(&self.details, self.OUTPUT)?;
        let summary = write_metrics_file(&self.summary, self.SUMMARY_OUTPUT)?;
        if let Some(chart) = self.CHART_OUTPUT {
            let args = [
                Some(JStr::from(
                    IOUtil::absolutePath(output)?.to_string_lossy().as_ref(),
                )),
                Some(JStr::from(
                    IOUtil::absolutePath(summary)?.to_string_lossy().as_ref(),
                )),
                Some(JStr::from(
                    IOUtil::absolutePath(chart)?
                        .to_string_lossy()
                        .replace('%', "%%"),
                )),
                Some(JStr::from(self.SCAN_WINDOW_SIZE.to_string())),
            ];
            // This command does not inspect the return code, even for empty charts.
            RExecutor::default().executeFromClasspath(Some(&JStr::from(R_SCRIPT)), Some(&args))?;
        }
        Ok(())
    }
}
use super::single_pass_sam_program::{BatchProgram, Counts, Plan, Totals};
impl BatchProgram for CollectGcBiasMetrics<'_> {
    // Equivalence: EQP-METRIC-BATCHES
    fn plan(&mut self, _reference: Option<&std::sync::Arc<ReferenceSequence>>) -> Option<Plan> {
        if self.METRIC_ACCUMULATION_LEVEL.is_empty() {
            return None;
        }
        self.multiCollector.as_ref()?.plan(_reference?)
    }
    fn merge(&mut self, counts: Counts) -> NativeResult<()> {
        let Totals::Gc(rows) = counts.0 else {
            unreachable!("plan and owner agree")
        };
        self.multiCollector.as_mut().expect("set up").merge(rows)
    }
}
impl SinglePassCollector for CollectGcBiasMetrics<'_> {
    fn batch_program(&mut self) -> Option<&mut dyn BatchProgram> {
        Some(self)
    }
    fn printsInAcceptRead(&self) -> bool {
        true
    }
    fn setup(&mut self, header: &SAMFileHeader, _input: &str) -> NativeResult<()> {
        if let Some(chart) = self.CHART_OUTPUT {
            IOUtil::assertFileIsWritable(chart)?;
        }
        assert_writable(self.SUMMARY_OUTPUT)?;
        let reference = self.REFERENCE_SEQUENCE.ok_or_else(|| {
            exceptions::error(
                "java.lang.IllegalArgumentException",
                "Cannot check readability of null file.",
            )
        })?;
        IOUtil::assertFileIsReadable(reference)?;
        let windows = GcBiasUtils::calculateRefWindowsByGc(
            BINS,
            Path::new(reference),
            self.SCAN_WINDOW_SIZE,
        )?;
        self.multiCollector = Some(GcBiasMetricsCollector::newWithDuplicates(
            &self.METRIC_ACCUMULATION_LEVEL,
            windows,
            header.getReadGroups(),
            self.SCAN_WINDOW_SIZE,
            self.IS_BISULFITE_SEQUENCED,
            self.ALSO_IGNORE_DUPLICATES,
        )?);
        self.reference = None;
        Ok(())
    }
    fn acceptRead(
        &mut self,
        rec: &SAMRecord,
        reference: Option<&ReferenceSequence>,
    ) -> NativeResult<()> {
        // One copy per contig lets the GC utility uppercase its reference without
        // mutating the input of another collector sharing SinglePassSamProgram.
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
        self.multiCollector
            .as_mut()
            .ok_or("Collector not initialized")?
            .levels
            .accept_borrowed(rec, |unit| unit.accept_read(rec, current.as_ref()))?;
        Ok(())
    }
    fn finish(&mut self) -> NativeResult<()> {
        self.multiCollector
            .as_mut()
            .ok_or("Collector not initialized")?
            .levels
            .finish()?;
        self.writeResultsToFiles()
    }
}
