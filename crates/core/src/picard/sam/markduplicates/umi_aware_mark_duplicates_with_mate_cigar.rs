//! Port of picard/sam/markduplicates/UmiAwareMarkDuplicatesWithMateCigar.java (owner: T17).
#![allow(non_snake_case)]

use super::{
    simple_mark_duplicates_with_mate_cigar::SimpleMarkDuplicatesWithMateCigar,
    umi_aware_duplicate_set_iterator::{UmiAwareDuplicateSetIterator, UmiMetricsMap},
    umi_metrics::COLUMNS,
};
use crate::picard::cmdline::command_line_program::NativeResult;
use ruhtsjdk::htsjdk::samtools::{
    DuplicateSetIterator,
    metrics::{MetricBase, MetricField, MetricsFile},
    util::{FormatValue, IOUtil},
};
use rupicard_jdk::java::lang::throwable::JavaException;

pub struct UmiAwareMarkDuplicatesWithMateCigar<'a> {
    pub simple: SimpleMarkDuplicatesWithMateCigar<'a>,
    pub umi_metrics: &'a str,
    pub tag: Option<&'a str>,
    pub molecule: Option<&'a str>,
    pub distance: i32,
    pub allow: bool,
    pub duplex: bool,
}

pub(super) struct UmiOptions<'a> {
    tag: Option<&'a str>,
    molecule: Option<&'a str>,
    distance: i32,
    allow: bool,
    duplex: bool,
    metrics: &'a mut UmiMetricsMap,
}

impl UmiAwareMarkDuplicatesWithMateCigar<'_> {
    pub fn doWork(&mut self) -> NativeResult<i32> {
        IOUtil::assertFileIsWritable(self.umi_metrics).map_err(|e| JavaException {
            class: e.className(),
            message: Some(e.getMessage().into()),
        })?;
        let mut metrics = UmiMetricsMap::default();
        let status = self.simple.run(Some(UmiOptions {
            tag: self.tag,
            molecule: self.molecule,
            distance: self.distance,
            allow: self.allow,
            duplex: self.duplex,
            metrics: &mut metrics,
        }))?;
        let mut file = MetricsFile::<f64>::new();
        for header in self.simple.headers.getHeaders() {
            file.addHeader(header.clone());
        }
        for m in metrics.values() {
            let values = [
                m.LIBRARY.as_ref().map_or(FormatValue::Null, |s| {
                    FormatValue::String(String::from_utf16_lossy(s.as_units()))
                }),
                FormatValue::Double(m.MEAN_UMI_LENGTH),
                FormatValue::Long(m.OBSERVED_UNIQUE_UMIS),
                FormatValue::Long(m.INFERRED_UNIQUE_UMIS),
                FormatValue::Long(m.OBSERVED_BASE_ERRORS),
                FormatValue::Long(m.DUPLICATE_SETS_IGNORING_UMI),
                FormatValue::Long(m.DUPLICATE_SETS_WITH_UMI),
                FormatValue::Double(m.OBSERVED_UMI_ENTROPY),
                FormatValue::Double(m.INFERRED_UMI_ENTROPY),
                FormatValue::Double(m.UMI_BASE_QUALITIES),
                FormatValue::Double(m.PCT_UMI_WITH_N),
            ];
            file.addMetric(MetricBase::withFields(
                "picard.sam.markduplicates.UmiMetrics",
                COLUMNS
                    .split('\t')
                    .zip(values)
                    .map(|(k, v)| MetricField::new(k, v)),
            ));
        }
        file.writeFile(self.umi_metrics)?;
        Ok(status)
    }

    pub(super) fn getDuplicateSetIterator<'r, 'm>(
        mut wrapped: DuplicateSetIterator<'r>,
        opts: UmiOptions<'m>,
    ) -> NativeResult<UmiAwareDuplicateSetIterator<'r, 'm>> {
        // A null tag isn't read until UmiGraph fetches the first record.
        let tag = match opts.tag {
            Some(tag) => tag,
            None if !wrapped.hasNext() => "",
            None => {
                wrapped.nextSet()?.getRecords()?;
                return Err(Box::new(JavaException {
                    class: "java.lang.NullPointerException",
                    message: Some(
                        "Cannot invoke \"String.length()\" because \"tag\" is null".into(),
                    ),
                }));
            }
        };
        Ok(UmiAwareDuplicateSetIterator::new(
            wrapped,
            opts.distance,
            tag.into(),
            opts.molecule.map(str::to_owned),
            opts.allow,
            opts.duplex,
            opts.metrics,
        ))
    }
}
