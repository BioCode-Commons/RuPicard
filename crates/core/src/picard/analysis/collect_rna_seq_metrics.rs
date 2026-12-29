//! Port of `picard/analysis/CollectRnaSeqMetrics.java` (owner: T29).
#![allow(non_snake_case)]
use super::{
    directed::rna_seq_metrics_collector::{RnaSeqMetricsCollector, StrandSpecificity},
    metric_accumulation_level::MetricAccumulationLevel,
    single_pass_sam_program::{SinglePassCollector, input_name, write_metrics_file},
};
use crate::helpers::{exceptions, lifecycle};
use crate::picard::{
    annotation::gene_annotation_reader::GeneAnnotationReader,
    cmdline::command_line_program::NativeResult, util::r_executor::RExecutor,
};
use ruhtsjdk::htsjdk::samtools::{SAMFileHeader, SAMRecord};
use ruhtsjdk::htsjdk::samtools::{
    metrics::MetricsFile, reference::ReferenceSequence, util::IOUtil,
};
use rupicard_jdk::java::lang::j_str::JStr;
use std::path::Path;

pub struct CollectRnaSeqMetrics<'a> {
    pub INPUT: Option<&'a str>,
    pub OUTPUT: Option<&'a str>,
    pub REF_FLAT: Option<&'a str>,
    pub RIBOSOMAL_INTERVALS: Option<&'a str>,
    pub STRAND_SPECIFICITY: StrandSpecificity,
    pub MINIMUM_LENGTH: i32,
    pub CHART_OUTPUT: Option<&'a str>,
    pub IGNORE_SEQUENCE: &'a [String],
    pub RRNA_FRAGMENT_PERCENTAGE: f64,
    pub METRIC_ACCUMULATION_LEVEL: Vec<MetricAccumulationLevel>,
    pub END_BIAS_BASES: i32,
    pub collector: Option<RnaSeqMetricsCollector>,
    pub plotSubtitle: String,
    pub file: MetricsFile<i32>,
}
impl CollectRnaSeqMetrics<'_> {
    pub fn customCommandLineValidation(&self) -> NativeResult<Option<Vec<String>>> {
        if self.RIBOSOMAL_INTERVALS.is_none() && self.RRNA_FRAGMENT_PERCENTAGE == 0.0 {
            return Err(exceptions::error(
                "picard.PicardException",
                "Must use a RIBOSOMAL_INTERVALS file if RRNA_FRAGMENT_PERCENTAGE = 0.0",
            )
            .into());
        }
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
}
use super::single_pass_sam_program::{BatchProgram, Counts, Plan, Totals};
impl BatchProgram for CollectRnaSeqMetrics<'_> {
    // Equivalence: EQP-METRIC-BATCHES
    fn plan(&mut self, _reference: Option<&std::sync::Arc<ReferenceSequence>>) -> Option<Plan> {
        let annotation = self.collector.as_ref()?.annotation()?.clone();
        Some(Plan::new(
            || Ok(crate::helpers::metric_batches::Routed::new()),
            move |rows, r| annotation.count(rows, r),
            Totals::Rna,
        ))
    }
    fn merge(&mut self, counts: Counts) -> NativeResult<()> {
        let Totals::Rna(rows) = counts.0 else {
            unreachable!("plan and owner agree")
        };
        self.collector.as_mut().expect("set up").merge(rows)
    }
}
impl SinglePassCollector for CollectRnaSeqMetrics<'_> {
    fn batch_program(&mut self) -> Option<&mut dyn BatchProgram> {
        if self.METRIC_ACCUMULATION_LEVEL.is_empty() {
            return None;
        }
        self.collector.as_ref()?.annotation()?;
        Some(self)
    }
    fn setup(&mut self, header: &SAMFileHeader, input: &str) -> NativeResult<()> {
        if let Some(chart) = self.CHART_OUTPUT {
            IOUtil::assertFileIsWritable(chart)?
        }
        let dictionary = header
            .getSequenceDictionary()
            .getSequences()
            .iter()
            .filter_map(|seq| seq.getSequenceName().map(JStr::from))
            .collect::<Vec<_>>();
        let genes =
            GeneAnnotationReader::loadRefFlat(self.REF_FLAT.map(Path::new), Some(&dictionary))?;
        let log = lifecycle::log("CollectRnaSeqMetrics");
        log.info([format!("Loaded {} genes.", genes.size())]);
        let initial = self.RIBOSOMAL_INTERVALS.map(|_| 0);
        let detector = RnaSeqMetricsCollector::makeOverlapDetector(
            Path::new(input),
            header,
            self.RIBOSOMAL_INTERVALS.map(Path::new),
            &log,
        )?;
        let ignored =
            RnaSeqMetricsCollector::makeIgnoredSequenceIndicesSet(header, self.IGNORE_SEQUENCE)?;
        self.collector = Some(RnaSeqMetricsCollector::newWithEndBiasBases(
            &self.METRIC_ACCUMULATION_LEVEL,
            header.getReadGroups(),
            initial,
            genes,
            detector,
            ignored,
            self.MINIMUM_LENGTH,
            self.STRAND_SPECIFICITY,
            self.RRNA_FRAGMENT_PERCENTAGE,
            true,
            self.END_BIAS_BASES,
        )?);
        if let [group] = header.getReadGroups() {
            self.plotSubtitle = group.getLibrary().unwrap_or_default().to_owned()
        }
        Ok(())
    }
    fn acceptRead(
        &mut self,
        rec: &SAMRecord,
        _refSeq: Option<&ReferenceSequence>,
    ) -> NativeResult<()> {
        self.collector
            .as_mut()
            .ok_or("Collector not initialized")?
            .levels
            .accept_borrowed(rec, |unit| unit.accept_read(rec))?;
        Ok(())
    }
    fn finish(&mut self) -> NativeResult<()> {
        let collector = self.collector.as_mut().ok_or("Collector not initialized")?;
        collector.levels.finish()?;
        collector.levels.addAllLevelsToFile(Some(&mut self.file))?;
        let output = write_metrics_file(&self.file, self.OUTPUT)?;
        let atLeastOneHistogram = self
            .file
            .getAllHistograms()
            .iter()
            .flatten()
            .any(|h| !h.isEmpty());
        if let Some(chart) = self.CHART_OUTPUT
            && atLeastOneHistogram
        {
            let args = [
                Some(JStr::from(
                    IOUtil::absolutePath(output)?.to_string_lossy().as_ref(),
                )),
                Some(JStr::from(
                    IOUtil::absolutePath(chart)?
                        .to_string_lossy()
                        .replace('%', "%%"),
                )),
                Some(input_name(self.INPUT)?),
                Some(JStr::from(self.plotSubtitle.as_str())),
            ];
            let status = RExecutor::default().executeFromClasspath(
                Some(&JStr::from("picard/analysis/rnaSeqCoverage.R")),
                Some(&args),
            )?;
            if status != 0 {
                return Err(exceptions::error(
                    "picard.PicardException",
                    "Problem invoking R to generate plot.",
                )
                .into());
            }
        }
        Ok(())
    }
}
impl CollectRnaSeqMetrics<'_> {}
