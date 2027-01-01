//! Per-read quality yield and the mergeable Picard metrics row.
use super::single_pass_sam_program::SinglePassCollector;
use super::single_pass_sam_program::{PackedCollector, PackedQuality, QualityProjection};
use crate::picard::analysis::single_pass_sam_program::MetricsRead;
use crate::picard::cmdline::command_line_program::{NativeResult, check_files};
use ruhtsjdk::htsjdk::samtools::{
    SAMFileHeader, SAMRecord, SAMRecordError,
    metrics::{MetricBase, MetricField, MetricsFile, StringHeader},
    reference::ReferenceSequence,
    util::{DateParser, FormatValue},
};
use std::time::{SystemTime, UNIX_EPOCH};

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

/// Picard records the launch time, not the end of the collection. Sphere uses UTC.
pub fn metrics_file(command: &str, started: SystemTime) -> NativeResult<MetricsFile<i32>> {
    let seconds = started.duration_since(UNIX_EPOCH)?.as_secs();
    let iso = DateParser::getIsoDate((seconds * 1000) as i64);
    let day = ["Thu", "Fri", "Sat", "Sun", "Mon", "Tue", "Wed"][(seconds / 86400 % 7) as usize];
    let month = [
        "Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec",
    ][iso[5..7].parse::<usize>()? - 1];
    let date = format!(
        "Started on: {day} {month} {} {} UTC {}",
        &iso[8..10],
        &iso[11..19],
        &iso[..4]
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
            return Err("Only objects of the same type can be merged".into());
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
        self.accept_cached(&MetricsRead::new(record))
    }
    fn accept_cached(&mut self, read: &MetricsRead<'_>) -> NativeResult<()> {
        let record = read.record;
        if (!self.secondary && record.isSecondaryAlignment())
            || (!self.supplementary && record.getSupplementaryAlignmentFlag())
        {
            return Ok(());
        }
        let length = i64::from(record.getReadLength());
        let passes = !record.getReadFailsVendorQualityCheckFlag();
        // Picard updates the counts even if decoding OQ or reading QUAL
        // fails. API callers may catch that error and inspect the metrics.
        self.count_read(length, passes);
        // Only a final, unshared BAM record may skip the getter caches.
        // If OQ could override QUAL, keep Picard's decoding and error order.
        if read.final_quality_scan
            && read.is_fresh()
            && let Some(quals) = record.pending_bam_qualities()
            && (!self.metrics.original
                || record.pending_bam_tags_absent(&[i16::from_le_bytes(*b"OQ")]))
        {
            self.accumulate_qualities(passes, quals);
            return Ok(());
        }
        let tags = read.tags();
        let oq = if self.metrics.original && tags.is_none() {
            record
                .getOriginalBaseQualities()
                .map_err(super::histogram_generator::record_error)?
        } else {
            None
        };
        let quals = match oq.as_deref().or_else(|| tags.and_then(|t| t.qualities)) {
            Some(q) => q,
            // Missing qualities in a BAM are an empty array. Only an
            // explicit null array fails in the Java enhanced for loop.
            None => record.tryGetBaseQualities()?.ok_or_else(|| {
                SAMRecordError::NullPointer(
                    r#"Cannot read the array length because "<local6>" is null"#.into(),
                )
            })?,
        };
        self.accumulate_qualities(passes, quals);
        Ok(())
    }
    fn accumulate(&mut self, length: i64, passes: bool, quals: &[u8]) {
        self.count_read(length, passes);
        self.accumulate_qualities(passes, quals);
    }
    fn count_read(&mut self, length: i64, passes: bool) {
        // SEQ determines read length even if QUAL is absent or OQ differs in length.
        let values = &mut self.metrics.values;
        values[0] = values[0].wrapping_add(1);
        values[3] = values[3].wrapping_add(length);
        if passes {
            values[1] = values[1].wrapping_add(1);
            values[4] = values[4].wrapping_add(length);
        }
    }
    fn accumulate_qualities(&mut self, passes: bool, quals: &[u8]) {
        let (mut q20, mut q30, mut sum) = (0i64, 0i64, 0i64);
        // Even all -128 or all 127 scores fit in an i16 over 255
        // positions. Both threshold counters fit in a u8 over this span.
        for chunk in quals.chunks(255) {
            let (mut high20, mut high30, mut total) = (0_u8, 0_u8, 0_i16);
            for &b in chunk {
                let q = b as i8;
                total += i16::from(q);
                high20 += u8::from(q >= 20);
                high30 += u8::from(q >= 30);
            }
            sum += i64::from(total);
            q20 += i64::from(high20);
            q30 += i64::from(high30);
        }
        let values = &mut self.metrics.values;
        for (i, delta) in [(5, q20), (7, q30), (9, sum)] {
            values[i] = values[i].wrapping_add(delta);
            if passes {
                values[i + 1] = values[i + 1].wrapping_add(delta);
            }
        }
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
    pub output: &'a str,
    pub headers: MetricsFile<i32>,
    pub original: bool,
    pub secondary: bool,
    pub supplementary: bool,
    pub flow: bool,
    pub collector: Option<QualityYieldMetricsCollector>,
}
impl PackedCollector for CollectQualityYieldMetrics<'_> {
    fn accept_packed(&mut self, read: &PackedQuality<'_>) -> NativeResult<()> {
        self.collector
            .as_mut()
            .ok_or("Collector not initialized")?
            .accumulate(read.qualities.len() as i64, true, read.qualities);
        Ok(())
    }
}
#[allow(non_snake_case)]
impl SinglePassCollector for CollectQualityYieldMetrics<'_> {
    fn accepts_final_qualities(&self) -> bool {
        true
    }
    fn accepts_ordered_bam(&self) -> bool {
        true
    }
    fn quality_projection(&mut self) -> Option<QualityProjection<'_>> {
        Some(QualityProjection { collector: self })
    }
    fn usesNoRefReads(&self) -> bool {
        true
    }
    fn setup(&mut self, _header: &SAMFileHeader, input: &str) -> NativeResult<()> {
        if self.flow {
            return Err("FLOW_MODE is obsolete. Flow support now provided by CollectQualityYieldMetricsFlow".into());
        }
        check_files(&[input], Some(self.output))?;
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
        self.accept_cached(&MetricsRead::new(record), reference)
    }
    fn accept_cached(
        &mut self,
        read: &MetricsRead<'_>,
        _reference: Option<&ReferenceSequence>,
    ) -> NativeResult<()> {
        self.collector
            .as_mut()
            .ok_or("Collector not initialized")?
            .accept_cached(read)
    }
    fn finish(&mut self) -> NativeResult<()> {
        let collector = self.collector.as_mut().ok_or("Collector not initialized")?;
        collector.finish();
        collector.addMetricsToFile(&mut self.headers);
        Ok(self.headers.writeFile(self.output)?)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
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
}
