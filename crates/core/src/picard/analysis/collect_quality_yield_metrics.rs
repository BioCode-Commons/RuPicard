//! Per-read quality yield and the mergeable Picard metrics row.
use super::single_pass_sam_program::{SinglePassCollector, assert_writable, write_metrics_file};
use crate::helpers::exceptions;
use crate::helpers::exceptions::picard_error;
use crate::picard::cmdline::command_line_program::{NativeResult, check_files_read_before};
use ruhtsjdk::htsjdk::samtools::{
    SAMFileHeader, SAMRecord,
    metrics::{MetricBase, MetricField, MetricsFile, StringHeader},
    reference::ReferenceSequence,
    util::FormatValue,
};
use std::time::SystemTime;

const BEAN: &str = "picard.analysis.CollectQualityYieldMetrics$QualityYieldMetrics";
const COLUMNS: [&str; 11] = [
    "TOTAL_READS",
    "PF_READS",
    "READ_LENGTH",
    "TOTAL_BASES",
    "PF_BASES",
    "Q20_BASES",
    "PF_Q20_BASES",
    "Q30_BASES",
    "PF_Q30_BASES",
    "Q20_EQUIVALENT_YIELD",
    "PF_Q20_EQUIVALENT_YIELD",
];

/// The headers of a metrics file: the command line and the time of the launch.
pub fn metrics_file(command: &str, started: SystemTime) -> NativeResult<MetricsFile<i32>> {
    let date = format!(
        "Started on: {}",
        rupicard_jdk::java::util::date::to_string(started)
    );
    let mut file = MetricsFile::new();
    file.addHeader(StringHeader::withValue(command)?);
    file.addHeader(StringHeader::withValue(&date)?);
    Ok(file)
}

#[derive(Default, Debug, PartialEq)]
pub struct QualityYieldMetrics {
    values: [i64; 11],
    original: bool,
}
#[allow(non_snake_case)]
impl QualityYieldMetrics {
    pub fn new() -> Self {
        Self::withOriginalQualities(false)
    }
    pub fn withOriginalQualities(original: bool) -> Self {
        Self {
            original,
            ..Self::default()
        }
    }
    pub fn calculateDerivedFields(&mut self) {
        self.values[2] = if self.values[0] == 0 {
            0
        } else {
            i64::from(self.values[3].wrapping_div(self.values[0]) as i32)
        };
    }
    pub fn merge(&mut self, other: &Self) -> NativeResult<&mut Self> {
        if self.original != other.original {
            return Err("Field useOriginalQualities has different values".into());
        }
        for (i, v) in self.values.iter_mut().enumerate() {
            if i != 2 {
                *v = v.wrapping_add(other.values[i]);
            }
        }
        self.calculateDerivedFields();
        Ok(self)
    }
    pub(crate) fn from_row(bean: &MetricBase) -> NativeResult<Self> {
        if bean.getClassName() != BEAN {
            return Err(exceptions::error(
                "picard.PicardException",
                "Only objects of the same type can be merged",
            )
            .into());
        }
        let mut metrics = Self::new();
        for field in bean.fields() {
            let index = COLUMNS
                .iter()
                .position(|s| *s == field.name)
                .ok_or("Unknown quality metrics field")?;
            metrics.values[index] = match field.value {
                FormatValue::Long(n) => n,
                FormatValue::Int(n) => i64::from(n),
                _ => return Err("Invalid quality yield value".into()),
            };
        }
        Ok(metrics)
    }
    pub(crate) fn row(&self) -> MetricBase {
        MetricBase::withFields(
            BEAN,
            COLUMNS
                .iter()
                .zip(self.values)
                .enumerate()
                .map(|(i, (&name, v))| {
                    MetricField::new(
                        name,
                        if i == 2 {
                            FormatValue::Int(v as i32)
                        } else {
                            FormatValue::Long(v)
                        },
                    )
                }),
        )
    }
}

pub struct QualityYieldMetricsCollector {
    secondary: bool,
    supplementary: bool,
    metrics: QualityYieldMetrics,
}
#[allow(non_snake_case)]
impl QualityYieldMetricsCollector {
    pub fn new(original: bool, secondary: bool, supplementary: bool) -> Self {
        Self {
            secondary,
            supplementary,
            metrics: QualityYieldMetrics::withOriginalQualities(original),
        }
    }
    pub fn acceptRecord(
        &mut self,
        record: &SAMRecord,
        _reference: Option<&ReferenceSequence>,
    ) -> NativeResult<()> {
        if (!self.secondary && record.isSecondaryAlignment())
            || (!self.supplementary && record.getSupplementaryAlignmentFlag())
        {
            return Ok(());
        }
        let length = i64::from(record.getReadLength());
        let passes = !record.getReadFailsVendorQualityCheckFlag();
        let oq = if self.metrics.original {
            record.getOriginalBaseQualities()?
        } else {
            None
        };
        let quals = match &oq {
            Some(original) => original,
            None => record.tryGetBaseQualities()?.unwrap_or_default(),
        };
        let (mut q20, mut q30, mut sum) = (0i64, 0i64, 0i64);
        for &b in quals {
            let q = b as i8;
            sum += i64::from(q);
            q20 += i64::from(q >= 20);
            q30 += i64::from(q >= 30);
        }
        // SEQ determines read length even if QUAL is missing or OQ has a different length.
        let values = &mut self.metrics.values;
        for (i, delta) in [(0, 1), (3, length), (5, q20), (7, q30), (9, sum)] {
            values[i] = values[i].wrapping_add(delta);
            if passes {
                values[i + 1] = values[i + 1].wrapping_add(delta);
            }
        }
        Ok(())
    }
    pub fn finish(&mut self) {
        self.metrics.values[9] /= 20;
        self.metrics.values[10] /= 20;
        self.metrics.calculateDerivedFields();
    }
    pub fn addMetricsToFile(&self, file: &mut MetricsFile<i32>) {
        file.addMetric(self.metrics.row());
    }
}

pub struct CollectQualityYieldMetrics<'a> {
    pub output: Option<&'a str>,
    pub headers: MetricsFile<i32>,
    pub original: bool,
    pub secondary: bool,
    pub supplementary: bool,
    pub flow: bool,
    pub collector: Option<QualityYieldMetricsCollector>,
}
use super::single_pass_sam_program::{BatchProgram, Counts, Plan, Totals};
impl BatchProgram for CollectQualityYieldMetrics<'_> {
    // Equivalence: EQP-METRIC-BATCHES
    fn plan(&mut self, _reference: Option<&std::sync::Arc<ReferenceSequence>>) -> Option<Plan> {
        let local =
            QualityYieldMetricsCollector::new(self.original, self.secondary, self.supplementary);
        Some(Plan::new(
            move || Ok(local),
            |c, r| c.acceptRecord(r, None),
            |c| Totals::Yield(c.metrics.values),
        ))
    }
    // Equivalence: EQP-METRIC-BATCHES
    fn merge(&mut self, counts: Counts) -> NativeResult<()> {
        let Totals::Yield(values) = counts.0 else {
            unreachable!("plan and owner agree")
        };
        let metrics = &mut self.collector.as_mut().expect("set up").metrics;
        for (v, delta) in metrics.values.iter_mut().zip(values) {
            *v = v.wrapping_add(delta);
        }
        Ok(())
    }
}
#[allow(non_snake_case)]
impl SinglePassCollector for CollectQualityYieldMetrics<'_> {
    fn batch_program(&mut self) -> Option<&mut dyn BatchProgram> {
        Some(self)
    }
    fn usesNoRefReads(&self) -> bool {
        true
    }
    fn setup(&mut self, _header: &SAMFileHeader, input: &str) -> NativeResult<()> {
        if self.flow {
            return Err(picard_error("FLOW_MODE is obsolete. Flow support now provided by CollectQualityYieldMetricsFlow").into());
        }
        assert_writable(self.output)?;
        if let Some(output) = self.output {
            check_files_read_before(&[input], output)?;
        }
        self.collector = Some(QualityYieldMetricsCollector::new(
            self.original,
            self.secondary,
            self.supplementary,
        ));
        Ok(())
    }
    fn acceptRead(
        &mut self,
        record: &SAMRecord,
        reference: Option<&ReferenceSequence>,
    ) -> NativeResult<()> {
        self.collector
            .as_mut()
            .ok_or("Collector not initialized")?
            .acceptRecord(record, reference)
    }
    fn finish(&mut self) -> NativeResult<()> {
        let collector = self.collector.as_mut().ok_or("Collector not initialized")?;
        collector.finish();
        collector.addMetricsToFile(&mut self.headers);
        write_metrics_file(&self.headers, self.output)?;
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn merge_recomputes_mean_and_sums_finished_yields() {
        let mut a = QualityYieldMetricsCollector::new(false, false, false);
        a.metrics.values = [2, 1, 0, 11, 3, 0, 0, 0, 0, 39, 19];
        a.finish();
        let mut b = QualityYieldMetricsCollector::new(false, false, false);
        b.metrics.values = [1, 1, 0, 2, 2, 0, 0, 0, 0, 19, 19];
        b.finish();
        a.metrics.merge(&b.metrics).unwrap();
        assert_eq!(a.metrics.values, [3, 2, 4, 13, 5, 0, 0, 0, 0, 1, 0]);
        assert!(
            a.metrics
                .merge(&QualityYieldMetrics::withOriginalQualities(true))
                .is_err()
        );
    }
    #[test]
    fn empty_and_overflow_follow_java_integer_rules() {
        let mut a = QualityYieldMetrics::new();
        a.calculateDerivedFields();
        assert_eq!(a.values[2], 0);
        a.values[0] = i64::MAX;
        let mut b = QualityYieldMetrics::new();
        b.values[0] = 1;
        a.merge(&b).unwrap();
        assert_eq!(a.values[0], i64::MIN);
    }

    #[test]
    fn signed_quality_sums_across_byte_counter_boundaries() {
        for len in [0, 1, 254, 255, 256, 509, 510, 511, 1024] {
            for score in [0_u8, 19, 20, 29, 30, 127, 128, 255] {
                let mut record = SAMRecord::new(None);
                record.setReadBases(vec![b'A'; len]);
                record.setBaseQualities(vec![score; len]);
                let mut collector = QualityYieldMetricsCollector::new(false, false, false);
                collector.acceptRecord(&record, None).unwrap();
                let n = len as i64;
                let signed = score as i8;
                assert_eq!(
                    collector.metrics.values[5],
                    if signed >= 20 { n } else { 0 }
                );
                assert_eq!(
                    collector.metrics.values[7],
                    if signed >= 30 { n } else { 0 }
                );
                assert_eq!(collector.metrics.values[9], n * i64::from(signed));
            }
        }
    }
}
