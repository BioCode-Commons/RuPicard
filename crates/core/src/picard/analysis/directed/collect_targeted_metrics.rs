//! Port of picard/analysis/directed/CollectTargetedMetrics.java (owner: T18).
#![allow(non_snake_case, clippy::too_many_arguments)]
use super::target_metrics_collector::TargetMetricsCollector;
use crate::helpers::exceptions;
use crate::helpers::paths::absolute_path;
use crate::{
    helpers::{
        hts_records::AlignmentIo,
        lifecycle,
        progress::{RecordForms, progress_logger},
    },
    picard::{
        analysis::{
            collect_quality_yield_metrics::metrics_file,
            metric_accumulation_level::MetricAccumulationLevel,
            theoretical_sensitivity::TheoreticalSensitivity,
        },
        cmdline::command_line_program::NativeResult,
        metrics::multilevel_metrics::MetricBean,
        util::sequence_dictionary_utils::SequenceDictionaryUtils,
    },
};
use ruhtsjdk::htsjdk::samtools::{
    SAMReadGroupRecord, SamReader,
    reference::{ReferenceSequenceFile, ReferenceSequenceFileFactory},
    util::{IOUtil, IntervalList},
};
use std::{
    cell::RefCell,
    path::{Path, PathBuf},
    rc::Rc,
    time::SystemTime,
};
pub struct PanelOptions {
    pub INPUT: PathBuf,
    pub OUTPUT: PathBuf,
    pub REFERENCE_SEQUENCE: Option<PathBuf>,
    pub TARGET_INTERVALS: Vec<PathBuf>,
    pub METRIC_ACCUMULATION_LEVEL: Vec<MetricAccumulationLevel>,
    pub PER_TARGET_COVERAGE: Option<PathBuf>,
    pub PER_BASE_COVERAGE: Option<PathBuf>,
    pub NEAR_DISTANCE: i32,
    pub MINIMUM_MAPPING_QUALITY: i32,
    pub MINIMUM_BASE_QUALITY: i32,
    pub CLIP_OVERLAPPING_READS: bool,
    pub INCLUDE_INDELS: bool,
    pub COVERAGE_CAP: i32,
    pub SAMPLE_SIZE: i32,
    pub THEORETICAL_SENSITIVITY_OUTPUT: Option<PathBuf>,
    pub ALLELE_FRACTION: Vec<f64>,
    pub policy: String,
}
impl Default for PanelOptions {
    fn default() -> Self {
        Self {
            INPUT: PathBuf::new(),
            OUTPUT: PathBuf::new(),
            REFERENCE_SEQUENCE: None,
            TARGET_INTERVALS: Vec::new(),
            METRIC_ACCUMULATION_LEVEL: vec![MetricAccumulationLevel::ALL_READS],
            PER_TARGET_COVERAGE: None,
            PER_BASE_COVERAGE: None,
            NEAR_DISTANCE: super::target_metrics_collector::NEAR_PROBE_DISTANCE_DEFAULT,
            MINIMUM_MAPPING_QUALITY: 1,
            MINIMUM_BASE_QUALITY: 0,
            CLIP_OVERLAPPING_READS: false,
            INCLUDE_INDELS: false,
            COVERAGE_CAP: 200,
            SAMPLE_SIZE: 10000,
            THEORETICAL_SENSITIVITY_OUTPUT: None,
            ALLELE_FRACTION: vec![0.001, 0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.3, 0.5],
            policy: "STRICT".to_owned(),
        }
    }
}
pub trait CollectTargetedMetrics {
    /// The name of `getClass()`, which is that of the log.
    fn className(&self) -> &'static str;
    fn options(&self) -> &PanelOptions;
    fn getProbeIntervals(&self) -> NativeResult<IntervalList>;
    fn getProbeSetName(&self) -> String;
    fn makeCollector(
        &self,
        accumulation: &[MetricAccumulationLevel],
        groups: &[SAMReadGroupRecord],
        reference: Option<&mut dyn ReferenceSequenceFile>,
        per_target: Option<PathBuf>,
        per_base: Option<PathBuf>,
        targets: &IntervalList,
        probes: &IntervalList,
        name: Option<String>,
        near: i32,
    ) -> NativeResult<TargetMetricsCollector>;
    // Equivalence: EQP-METRIC-BATCHES
    fn doWork(&self, command: &str, started: SystemTime) -> NativeResult<i32> {
        let p = self.options();
        for path in &p.TARGET_INTERVALS {
            IOUtil::assertFileIsReadable(path)?
        }
        IOUtil::assertFileIsReadable(&p.INPUT)?;
        IOUtil::assertFileIsWritable(&p.OUTPUT)?;
        if let Some(path) = &p.PER_TARGET_COVERAGE {
            IOUtil::assertFileIsWritable(path)?
        }
        let io = AlignmentIo {
            reference: p.REFERENCE_SEQUENCE.clone(),
            policy: p.policy.clone(),
            ..Default::default()
        };
        let mut reader = io.reader(p.INPUT.to_str().ok_or("Invalid input file name")?)?;
        let header = reader.getSharedFileHeader().ok_or("Missing SAM header")?;
        let targets = IntervalList::fromFiles(&p.TARGET_INTERVALS)?;
        let label = absolute_path(&p.INPUT).to_string_lossy().into_owned();
        let dict = Some(header.getSequenceDictionary());
        SequenceDictionaryUtils::assertSequenceDictionariesEqual(
            dict,
            &label,
            Some(targets.getHeader().getSequenceDictionary()),
            "target intervals",
        )?;
        SequenceDictionaryUtils::assertSequenceDictionariesEqual(
            dict,
            &label,
            Some(
                self.getProbeIntervals()?
                    .getHeader()
                    .getSequenceDictionary(),
            ),
            "probe intervals",
        )?;
        let mut reference = if let Some(f) = &p.REFERENCE_SEQUENCE {
            IOUtil::assertFileIsReadable(f)?;
            let r =
                ReferenceSequenceFileFactory::getReferenceSequenceFile(IOUtil::absolutePath(f)?)?;
            SequenceDictionaryUtils::assertSequenceDictionariesEqual(
                dict,
                &label,
                r.getSequenceDictionary()?,
                &absolute_path(f.as_ref()).to_string_lossy(),
            )?;
            Some(r)
        } else {
            None
        };
        // Picard reads the probe interval file a second time after checking dictionaries.
        let mut collector = self.makeCollector(
            &p.METRIC_ACCUMULATION_LEVEL,
            header.getReadGroups(),
            reference
                .as_mut()
                .map(|r| r.as_mut() as &mut dyn ReferenceSequenceFile),
            p.PER_TARGET_COVERAGE.clone(),
            p.PER_BASE_COVERAGE.clone(),
            &targets,
            &self.getProbeIntervals()?,
            Some(self.getProbeSetName()),
            p.NEAR_DISTANCE,
        )?;
        let mut progress = progress_logger(self.className(), 1_000_000, "Processed", "records");
        let mut records = reader.iterator()?;
        if ruhtsjdk::htsjdk::samtools::util::parallelism::threads() > 1
            && records.is_bam()
            && p.policy != "LENIENT"
            && !p.METRIC_ACCUMULATION_LEVEL.is_empty()
            && !p.INCLUDE_INDELS
        {
            let all_reads_only =
                p.METRIC_ACCUMULATION_LEVEL == [MetricAccumulationLevel::ALL_READS];
            collector.batches(
                &mut crate::helpers::metric_batches::Scan {
                    records: &mut records,
                    walker: &mut None,
                    progress: &mut progress,
                    stop_after: 0,
                    all_records: true,
                },
                all_reads_only,
            )?;
        } else {
            for rec in records.by_ref() {
                let rec = Rc::new(RefCell::new(rec?));
                let late = progress.before(&rec.borrow());
                collector.acceptRecord(rec)?;
                progress.after(late)?;
            }
        }
        drop(records);
        let mut metrics = metrics_file(command, started)?;
        collector.finish()?;
        collector.addAllLevelsToFile(&mut metrics)?;
        metrics
            .writeFile(&p.OUTPUT)
            .map_err(|e| exceptions::metrics_file(&p.OUTPUT, e))?;
        if let Some(path) = &p.THEORETICAL_SENSITIVITY_OUTPUT {
            let mut file = metrics_file(command, started)?;
            lifecycle::log(self.className()).info([format!(
                "Calculating theoretical sentitivity at {} allele fractions.",
                p.ALLELE_FRACTION.len()
            )]);
            let values = TheoreticalSensitivity::calculateSensitivities(
                p.SAMPLE_SIZE,
                &collector.getDepthHistogram(),
                &collector.getBaseQualityHistogram(),
                &p.ALLELE_FRACTION,
            )?;
            for v in values {
                file.addMetric(v.to_metric_base());
            }
            file.writeFile(path)
                .map_err(|e| exceptions::metrics_file(path, e))?;
        }
        drop(reader);
        Ok(0)
    }
    fn renderProbeNameFromFile(path: &Path) -> String
    where
        Self: Sized,
    {
        let s = path.file_name().unwrap_or_default().to_string_lossy();
        s.split('.').next().unwrap_or_default().to_owned()
    }
    fn customCommandLineValidation(&self) -> Option<Vec<String>> {
        let p = self.options();
        if p.PER_TARGET_COVERAGE.is_some() {
            if p.METRIC_ACCUMULATION_LEVEL != [MetricAccumulationLevel::ALL_READS] {
                return Some(vec!["PER_TARGET_COVERAGE can be specified only when METRIC_ACCUMULATION_LEVEL is set to ALL_READS.".into()]);
            }
            if p.REFERENCE_SEQUENCE.is_none() {
                return Some(vec![
                    "Must supply REFERENCE_SEQUENCE when supplying PER_TARGET_COVERAGE".into(),
                ]);
            }
        }
        None
    }
}
