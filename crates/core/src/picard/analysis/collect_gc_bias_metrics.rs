//! Port of `picard/analysis/CollectGcBiasMetrics.java` (owner: T12).

#![allow(non_snake_case)]
// This private Pass adapter is still referenced by CollectMultipleMetrics.
use super::gc_bias_metrics_collector::Gc;
use super::single_pass_sam_program::boolean;
use crate::helpers::hts_metrics2::Pass;
use crate::helpers::hts_metrics3::integer;
use crate::helpers::hts_records::{field, file};
use crate::picard::cmdline::command_line_program::Clp;
use crate::picard::util::r_executor::{self, Process};
use ruhtsjdk::htsjdk::samtools::{SAMFileHeader, SAMRecord};
use rupicard_boundary::channel::{Channel, Fault, Transport};
use rupicard_boundary::value::Value;
use rupicard_boundary::wire::JavaString;
use rupicard_spi::{bytes, runtime};

const CLASS: &str = "picard.analysis.CollectGcBiasMetrics";
const DETAIL: &str = "ACCUMULATION_LEVEL\tREADS_USED\tGC\tWINDOWS\tREAD_STARTS\tMEAN_BASE_QUALITY\tNORMALIZED_COVERAGE\tERROR_BAR_WIDTH\tSAMPLE\tLIBRARY\tREAD_GROUP";
const SUMMARY: &str = concat!(
    "ACCUMULATION_LEVEL\tREADS_USED\tWINDOW_SIZE\tTOTAL_CLUSTERS\tALIGNED_READS\tAT_DROPOUT\tGC_DROPOUT\t",
    "GC_NC_0_19\tGC_NC_20_39\tGC_NC_40_59\tGC_NC_60_79\tGC_NC_80_100\tSAMPLE\tLIBRARY\tREAD_GROUP"
);
pub(crate) struct Collector {
    gc: Gc,
    summary: JavaString,
    plot: Option<JavaString>,
    width: i32,
}
impl Pass for Collector {
    fn setup<T: Transport>(
        clp: &mut Clp<'_, T>,
        _: &SAMFileHeader,
        _: &JavaString,
        _: &JavaString,
    ) -> Result<Self, Fault> {
        let plot = match field(clp, CLASS, "CHART_OUTPUT")? {
            Value::File(p) => {
                bytes::assert_file_is_writable(clp.ch, &p)?;
                Some(p)
            }
            _ => None,
        };
        let summary = JavaString::of(&file(clp, CLASS, "SUMMARY_OUTPUT")?);
        bytes::assert_file_is_writable(clp.ch, &summary)?;
        let width = integer(clp, CLASS, "SCAN_WINDOW_SIZE")?;
        let bisulfite = boolean(clp, CLASS, "IS_BISULFITE_SEQUENCED")?;
        let unique = boolean(clp, CLASS, "ALSO_IGNORE_DUPLICATES")?;
        let reference = clp
            .reference_sequence
            .as_ref()
            .ok_or_else(|| Fault::Internal("missing reference".into()))?;
        let gc = Gc::new(clp.ch, reference, width as usize, bisulfite, unique)?;
        Ok(Self {
            gc,
            summary,
            plot,
            width,
        })
    }
    fn accept<T: Transport>(
        &mut self,
        ch: &mut Channel<T>,
        rec: &SAMRecord,
        reference: Option<&[u8]>,
    ) -> Result<(), Fault> {
        self.gc.accept(ch, rec, reference)
    }
    fn finish<T: Transport>(self, clp: &mut Clp<'_, T>, output: &JavaString) -> Result<(), Fault> {
        let (details, summary) = self.gc.reports(clp.ch)?;
        details.write(
            clp,
            output,
            "picard.analysis.GcBiasDetailMetrics",
            DETAIL,
            "",
        )?;
        summary.write(
            clp,
            &self.summary,
            "picard.analysis.GcBiasSummaryMetrics",
            SUMMARY,
            "",
        )?;
        if let Some(plot) = self.plot {
            let args = [
                runtime::file_absolute_path(clp.ch, output)?,
                runtime::file_absolute_path(clp.ch, &self.summary)?,
                JavaString::of(
                    &runtime::file_absolute_path(clp.ch, &plot)?
                        .to_string_lossy()
                        .replace('%', "%%"),
                ),
                runtime::to_string(clp.ch, &Value::Int(self.width))?,
            ];
            r_executor::execute_from_classpath(
                clp.ch,
                &mut Process,
                "picard/analysis/gcBias.R",
                &args,
            )?;
        }
        Ok(())
    }
}

use super::{
    gc_bias_metrics_collector::GcBiasMetricsCollector, gc_bias_utils::GcBiasUtils,
    metric_accumulation_level::MetricAccumulationLevel,
    single_pass_sam_program::SinglePassCollector,
};
use crate::picard::{
    cmdline::command_line_program::NativeResult,
    metrics::{multilevel_metrics::MetricBean, sam_record_and_reference::ReferenceRef},
    util::r_executor::RExecutor,
};
use ruhtsjdk::htsjdk::samtools::{
    metrics::MetricsFile, reference::ReferenceSequence, util::IOUtil,
};
use rupicard_jdk::java::lang::{j_str::JStr, throwable::JavaException};
use std::{cell::RefCell, path::Path, rc::Rc};

const R_SCRIPT: &str = "picard/analysis/gcBias.R";
const BINS: i32 = 101;
pub struct CollectGcBiasMetrics<'a> {
    pub OUTPUT: &'a str,
    pub SUMMARY_OUTPUT: &'a str,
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
        self.details.writeFile(self.OUTPUT)?;
        self.summary.writeFile(self.SUMMARY_OUTPUT)?;
        if let Some(chart) = self.CHART_OUTPUT {
            let args = [
                Some(JStr::from(
                    std::path::absolute(self.OUTPUT)?.to_string_lossy().as_ref(),
                )),
                Some(JStr::from(
                    std::path::absolute(self.SUMMARY_OUTPUT)?
                        .to_string_lossy()
                        .as_ref(),
                )),
                Some(JStr::from(
                    std::path::absolute(chart)?
                        .to_string_lossy()
                        .replace('%', "%%"),
                )),
                Some(JStr::from(self.SCAN_WINDOW_SIZE.to_string())),
            ];
            // This command does not inspect the return code, even for empty charts.
            RExecutor::default()
                .executeFromClasspath(Some(&JStr::from(R_SCRIPT)), Some(&args))
                .map_err(|e| e.as_exception())?;
        }
        Ok(())
    }
}
impl SinglePassCollector for CollectGcBiasMetrics<'_> {
    fn setup(&mut self, header: &SAMFileHeader, _input: &str) -> NativeResult<()> {
        if let Some(chart) = self.CHART_OUTPUT {
            IOUtil::assertFileIsWritable(chart)?;
        }
        IOUtil::assertFileIsWritable(self.SUMMARY_OUTPUT)?;
        let reference = self.REFERENCE_SEQUENCE.ok_or_else(|| JavaException {
            class: "java.lang.IllegalArgumentException",
            message: Some("Cannot check readability of null file.".into()),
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
            .acceptRecord(Some(Rc::new(RefCell::new(rec.clone()))), current)?;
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
