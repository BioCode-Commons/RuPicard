//! Port of `picard/analysis/CollectRnaSeqMetrics.java` (owner: T29).
#![allow(non_snake_case)]
use super::{
    directed::rna_seq_metrics_collector::{RnaSeqMetricsCollector, StrandSpecificity},
    metric_accumulation_level::MetricAccumulationLevel,
    single_pass_sam_program::SinglePassCollector,
};
use crate::picard::{
    annotation::gene_annotation_reader::GeneAnnotationReader,
    cmdline::command_line_program::NativeResult, util::r_executor::RExecutor,
};
use ruhtsjdk::htsjdk::samtools::{SAMFileHeader, SAMRecord};
use ruhtsjdk::htsjdk::samtools::{
    metrics::MetricsFile, reference::ReferenceSequence, util::IOUtil,
};
use rupicard_jdk::java::lang::{j_str::JStr, throwable::JavaException};
use std::{cell::RefCell, path::Path, rc::Rc};

pub struct CollectRnaSeqMetrics<'a> {
    pub INPUT: &'a str,
    pub OUTPUT: &'a str,
    pub REF_FLAT: &'a str,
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
            return Err(JavaException {
                class: "picard.PicardException",
                message: Some(
                    "Must use a RIBOSOMAL_INTERVALS file if RRNA_FRAGMENT_PERCENTAGE = 0.0".into(),
                ),
            }
            .into());
        }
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
}
impl SinglePassCollector for CollectRnaSeqMetrics<'_> {
    fn setup(&mut self, header: &SAMFileHeader, input: &str) -> NativeResult<()> {
        if let Some(chart) = self.CHART_OUTPUT {
            IOUtil::assertFileIsWritable(chart)?
        }
        let dictionary = header
            .getSequenceDictionary()
            .getSequences()
            .iter()
            .flat_map(|seq| {
                // The Java dictionary accepts AN aliases when filtering refFlat.
                // Preserve the spelling so mixed-contig transcripts are rejected.
                seq.getSequenceName()
                    .into_iter()
                    .chain(seq.getAlternativeSequenceNames())
                    .map(JStr::from)
            })
            .collect::<Vec<_>>();
        let genes =
            GeneAnnotationReader::loadRefFlat(Some(Path::new(self.REF_FLAT)), Some(&dictionary))?;
        let initial = self.RIBOSOMAL_INTERVALS.map(|_| 0);
        let detector = RnaSeqMetricsCollector::makeOverlapDetector(
            Path::new(input),
            header,
            self.RIBOSOMAL_INTERVALS.map(Path::new),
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
            .acceptRecord(Some(Rc::new(RefCell::new(rec.clone()))), None)?;
        Ok(())
    }
    fn finish(&mut self) -> NativeResult<()> {
        let collector = self.collector.as_mut().ok_or("Collector not initialized")?;
        collector.levels.finish()?;
        collector.levels.addAllLevelsToFile(Some(&mut self.file))?;
        self.file.writeFile(self.OUTPUT)?;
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
                    std::path::absolute(self.OUTPUT)?.to_string_lossy().as_ref(),
                )),
                Some(JStr::from(
                    std::path::absolute(chart)?
                        .to_string_lossy()
                        .replace('%', "%%"),
                )),
                Some(JStr::from(
                    Path::new(self.INPUT)
                        .file_name()
                        .unwrap_or_default()
                        .to_string_lossy()
                        .as_ref(),
                )),
                Some(JStr::from(self.plotSubtitle.as_str())),
            ];
            let status = RExecutor::default()
                .executeFromClasspath(
                    Some(&JStr::from("picard/analysis/rnaSeqCoverage.R")),
                    Some(&args),
                )
                .map_err(|e| e.as_exception())?;
            if status != 0 {
                return Err(JavaException {
                    class: "picard.PicardException",
                    message: Some("Problem invoking R to generate plot.".into()),
                }
                .into());
            }
        }
        Ok(())
    }
}
impl CollectRnaSeqMetrics<'_> {
    pub fn orderedIgnoredSequences(input: &[String]) -> NativeResult<Vec<String>> {
        let mut names = rupicard_jdk::java::util::hash_set::HashSet::<String>::new();
        for value in input {
            names.add(value.clone()).map_err(|e| format!("{e:?}"))?;
        }
        Ok(names
            .iter()
            .map_err(|e| format!("{e:?}"))?
            .cloned()
            .collect())
    }
}
