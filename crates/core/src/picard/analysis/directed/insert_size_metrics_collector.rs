//! Port of `picard/analysis/directed/InsertSizeMetricsCollector.java` (owner: T10).

use crate::helpers::hts_metrics2::{Groups, Labels, Report};
use ruhtsjdk::htsjdk::samtools::{
    PairOrientation, SAMRecord, SamPairError, SamPairUtil, util::Histogram,
};
use rupicard_boundary::value::Value;

pub(crate) struct Settings {
    pub minimum: f32,
    pub width: Option<i32>,
    pub min_width: Option<i32>,
    pub deviations: f64,
    pub duplicates: bool,
}

#[derive(Default)]
pub(crate) struct Unit([Histogram<i32>; 3]);

impl Settings {
    pub fn accept(&self, groups: &mut Groups<Unit>, rec: &SAMRecord) -> Result<(), SamPairError> {
        if !rec.getReadPairedFlag()
            || rec.getReadUnmappedFlag()
            || rec.getMateUnmappedFlag()?
            || rec.getFirstOfPairFlag()?
            || rec.isSecondaryOrSupplementary()
            || (rec.getDuplicateReadFlag() && !self.duplicates)
            || rec.getInferredInsertSize() == 0
            || rec.getReferenceName() != rec.getMateReferenceName()
        {
            return Ok(());
        }
        let size = rec.getInferredInsertSize().wrapping_abs();
        let orientation = SamPairUtil::getPairOrientation(rec)?;
        groups.accept(rec, |unit| {
            unit.0[orientation.ordinal() as usize].increment(size)
        })
    }

    fn trim_width(&self, median: f64, mad: f64) -> i32 {
        self.width.unwrap_or_else(|| {
            let calculated = (median + self.deviations * mad) as i32;
            self.min_width.map_or(calculated, |w| w.max(calculated))
        })
    }
}

impl Unit {
    pub fn emit(
        &self,
        settings: &Settings,
        labels: &Labels,
        report: &mut Report,
    ) -> Result<f64, String> {
        let total = self.0.iter().map(Histogram::getCount).sum::<f64>();
        if total == 0. {
            return Ok(total);
        }
        let prefix = labels
            .iter()
            .rev()
            .flatten()
            .next()
            .map(String::as_str)
            .unwrap_or("All_Reads");
        for (&orientation, h) in PairOrientation::values().iter().zip(&self.0) {
            let count = h.getCount();
            if count < total * f64::from(settings.minimum) {
                continue;
            }
            // Zero cutoff emits rows for empty orientations. All widths and
            // order statistics precede trimming. Only mean and SD follow it.
            let mut stats = Stats::default();
            if !h.isEmpty() {
                stats = Stats::measure(h, count)?;
            }
            let mut trimmed = h.clone();
            trimmed.trimByWidth(settings.trim_width(stats.median, stats.mad))?;
            let (mean, sd) = if trimmed.isEmpty() {
                (0., 0.)
            } else {
                (trimmed.getMean()?, trimmed.getStandardDeviation()?)
            };
            let mut row = vec![
                Value::double(stats.median),
                Value::double(stats.mode),
                Value::double(stats.mad),
                Value::Int(stats.min),
                Value::Int(stats.max),
                Value::double(mean),
                Value::double(sd),
                Value::Long(count as i64),
                Value::str(orientation.name()),
            ];
            row.extend(stats.widths.map(Value::Int));
            row.extend(
                labels
                    .iter()
                    .map(|v| Value::str(v.as_deref().unwrap_or_default())),
            );
            report.rows.push(row);
            report.histograms.push((
                format!("{prefix}.{}_count", orientation.name().to_ascii_lowercase()),
                trimmed,
            ));
        }
        Ok(total)
    }
}

#[derive(Default)]
struct Stats {
    median: f64,
    mode: f64,
    mad: f64,
    min: i32,
    max: i32,
    widths: [i32; 11],
}
impl Stats {
    fn measure(h: &Histogram<i32>, count: f64) -> Result<Self, String> {
        let median = h.getMedian()?;
        let min = h.getMin()?;
        let max = h.getMax()?;
        let mut widths = [0; 11];
        let (mut low, mut high) = (median, median);
        let mut covered = 0.;
        let limits = [0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 0.95, 0.99];
        while low >= min - 1. || high <= max + 1. {
            if let Some(bin) = h.get(&(low as i32)) {
                covered += bin.getValue();
            }
            if low != high
                && let Some(bin) = h.get(&(high as i32))
            {
                covered += bin.getValue();
            }
            let fraction = covered / count;
            let distance = ((high - low) as i32).wrapping_add(1);
            for (slot, limit) in widths.iter_mut().zip(limits) {
                if *slot == 0 && fraction >= limit {
                    *slot = distance;
                }
            }
            if widths[10] != 0 {
                break;
            }
            low -= 1.;
            high += 1.;
        }
        Ok(Self {
            median,
            mode: h.getMode()?,
            mad: h.getMedianAbsoluteDeviation()?,
            min: min as i32,
            max: max as i32,
            widths,
        })
    }
}
