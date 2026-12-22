//! Native implementation of picard.analysis.WgsMetrics.
#![allow(non_snake_case)]
/*
 * The MIT License
 *
 * Copyright (c) 2019 The Broad Institute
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

use super::{
    abstract_wgs_metrics_collector::{WgsIntervals, bounds, error, null},
    mergeable_metric_base::{
        MergeClass, MergeField, MergeRule, MergeSource, MergeValue, MergeableMetricBase,
    },
};
use ruhtsjdk::htsjdk::samtools::{
    metrics::{MetricBase, MetricField},
    util::{Histogram, IntervalList, QualityUtil},
};
use rupicard_jdk::java::{
    lang::throwable::{JResult, JavaException},
    util::random::Random,
};

const LOG_ODDS_THRESHOLD: f64 = 3.0;
const CLASS: &str = "picard.analysis.WgsMetrics";
const NEED_DEPTH: &str = "Depth histogram is required when deriving metrics.";
fn picard(msg: &str) -> JavaException {
    error("picard.PicardException", msg)
}
fn invalid(msg: String) -> JavaException {
    error("java.lang.IllegalArgumentException", msg)
}

#[derive(Default)]
pub struct WgsMetrics {
    pub metric_class: Option<&'static str>,
    pub intervals: Option<IntervalList>,
    pub highQualityDepthHistogram: Option<Histogram<i32>>,
    pub unfilteredDepthHistogram: Option<Histogram<i32>>,
    pub unfilteredBaseQHistogram: Option<Histogram<i32>>,
    pub coverageCap: i32,
    pub theoreticalHetSensitivitySampleSize: i32,
    pub GENOME_TERRITORY: i64,
    pub MEAN_COVERAGE: f64,
    pub SD_COVERAGE: f64,
    pub MEDIAN_COVERAGE: f64,
    pub MAD_COVERAGE: f64,
    pub PCT_EXC_ADAPTER: f64,
    pub PCT_EXC_MAPQ: f64,
    pub PCT_EXC_DUPE: f64,
    pub PCT_EXC_UNPAIRED: f64,
    pub PCT_EXC_BASEQ: f64,
    pub PCT_EXC_OVERLAP: f64,
    pub PCT_EXC_CAPPED: f64,
    pub PCT_EXC_TOTAL: f64,
    pub PCT_1X: f64,
    pub PCT_5X: f64,
    pub PCT_10X: f64,
    pub PCT_15X: f64,
    pub PCT_20X: f64,
    pub PCT_25X: f64,
    pub PCT_30X: f64,
    pub PCT_40X: f64,
    pub PCT_50X: f64,
    pub PCT_60X: f64,
    pub PCT_70X: f64,
    pub PCT_80X: f64,
    pub PCT_90X: f64,
    pub PCT_100X: f64,
    pub FOLD_80_BASE_PENALTY: f64,
    pub FOLD_90_BASE_PENALTY: f64,
    pub FOLD_95_BASE_PENALTY: f64,
    pub HET_SNP_SENSITIVITY: f64,
    pub HET_SNP_Q: f64,
}
impl WgsMetrics {
    pub fn new() -> Self {
        Self {
            coverageCap: -1,
            theoreticalHetSensitivitySampleSize: -1,
            ..Self::default()
        }
    }
    #[allow(clippy::too_many_arguments)]
    pub fn withHistograms(
        intervals: Option<&WgsIntervals>,
        highQualityDepthHistogram: Option<Histogram<i32>>,
        unfilteredDepthHistogram: Option<Histogram<i32>>,
        adapter: f64,
        mapq: f64,
        dupes: f64,
        pairing: f64,
        baseq: f64,
        overlap: f64,
        capping: f64,
        total: f64,
        coverageCap: i32,
        unfilteredBaseQHistogram: Option<Histogram<i32>>,
        theoreticalHetSensitivitySampleSize: i32,
    ) -> JResult<Self> {
        let intervals=intervals.ok_or_else(||null("Cannot invoke \"htsjdk.samtools.util.IntervalList.uniqued()\" because \"intervals\" is null"))?.borrow().uniqued().map_err(invalid)?;
        let mut metrics = Self {
            intervals: Some(intervals),
            highQualityDepthHistogram,
            unfilteredDepthHistogram,
            unfilteredBaseQHistogram,
            coverageCap,
            theoreticalHetSensitivitySampleSize,
            PCT_EXC_ADAPTER: adapter,
            PCT_EXC_MAPQ: mapq,
            PCT_EXC_DUPE: dupes,
            PCT_EXC_UNPAIRED: pairing,
            PCT_EXC_BASEQ: baseq,
            PCT_EXC_OVERLAP: overlap,
            PCT_EXC_CAPPED: capping,
            PCT_EXC_TOTAL: total,
            ..Self::new()
        };
        metrics.calculateDerivedFields()?;
        Ok(metrics)
    }
    pub fn metric(&self) -> MetricBase {
        MetricBase::withFields(
            self.metric_class.unwrap_or(CLASS),
            [
                MetricField::new("GENOME_TERRITORY", self.GENOME_TERRITORY),
                MetricField::new("MEAN_COVERAGE", self.MEAN_COVERAGE),
                MetricField::new("SD_COVERAGE", self.SD_COVERAGE),
                MetricField::new("MEDIAN_COVERAGE", self.MEDIAN_COVERAGE),
                MetricField::new("MAD_COVERAGE", self.MAD_COVERAGE),
                MetricField::new("PCT_EXC_ADAPTER", self.PCT_EXC_ADAPTER),
                MetricField::new("PCT_EXC_MAPQ", self.PCT_EXC_MAPQ),
                MetricField::new("PCT_EXC_DUPE", self.PCT_EXC_DUPE),
                MetricField::new("PCT_EXC_UNPAIRED", self.PCT_EXC_UNPAIRED),
                MetricField::new("PCT_EXC_BASEQ", self.PCT_EXC_BASEQ),
                MetricField::new("PCT_EXC_OVERLAP", self.PCT_EXC_OVERLAP),
                MetricField::new("PCT_EXC_CAPPED", self.PCT_EXC_CAPPED),
                MetricField::new("PCT_EXC_TOTAL", self.PCT_EXC_TOTAL),
                MetricField::new("PCT_1X", self.PCT_1X),
                MetricField::new("PCT_5X", self.PCT_5X),
                MetricField::new("PCT_10X", self.PCT_10X),
                MetricField::new("PCT_15X", self.PCT_15X),
                MetricField::new("PCT_20X", self.PCT_20X),
                MetricField::new("PCT_25X", self.PCT_25X),
                MetricField::new("PCT_30X", self.PCT_30X),
                MetricField::new("PCT_40X", self.PCT_40X),
                MetricField::new("PCT_50X", self.PCT_50X),
                MetricField::new("PCT_60X", self.PCT_60X),
                MetricField::new("PCT_70X", self.PCT_70X),
                MetricField::new("PCT_80X", self.PCT_80X),
                MetricField::new("PCT_90X", self.PCT_90X),
                MetricField::new("PCT_100X", self.PCT_100X),
                MetricField::new("FOLD_80_BASE_PENALTY", self.FOLD_80_BASE_PENALTY),
                MetricField::new("FOLD_90_BASE_PENALTY", self.FOLD_90_BASE_PENALTY),
                MetricField::new("FOLD_95_BASE_PENALTY", self.FOLD_95_BASE_PENALTY),
                MetricField::new("HET_SNP_SENSITIVITY", self.HET_SNP_SENSITIVITY),
                MetricField::new("HET_SNP_Q", self.HET_SNP_Q),
            ],
        )
    }
    pub fn merge(&mut self, other: &Self) -> JResult<&mut Self> {
        let (Some(high), Some(otherHigh), Some(_), Some(otherDepth)) = (
            &self.highQualityDepthHistogram,
            &other.highQualityDepthHistogram,
            &self.unfilteredDepthHistogram,
            &other.unfilteredDepthHistogram,
        ) else {
            return Err(picard(NEED_DEPTH));
        };
        let mine=self.intervals.as_mut().ok_or_else(||null("Cannot invoke \"htsjdk.samtools.util.IntervalList.getBaseCount()\" because \"this.intervals\" is null"))?;
        let theirs=other.intervals.as_ref().ok_or_else(||null("Cannot invoke \"htsjdk.samtools.util.IntervalList.getBaseCount()\" because \"otherMetric.intervals\" is null"))?;
        let territory = mine.getBaseCount().wrapping_add(theirs.getBaseCount());
        mine.addall(theirs.getIntervals().iter().cloned())
            .map_err(invalid)?;
        *mine = mine.uniqued().map_err(invalid)?;
        if mine.getBaseCount() != territory {
            return Err(picard(
                "Trying to merge WgsMetrics calculated on intervals that overlap.",
            ));
        }
        let a = high.getSum().map_err(invalid)? as i64;
        let b = otherHigh.getSum().map_err(invalid)? as i64;
        let total = a.wrapping_add(b);
        let left = (a as f64 / (1.0 - self.PCT_EXC_TOTAL)) as i64;
        let right = (b as f64 / (1.0 - other.PCT_EXC_TOTAL)) as i64;
        let all = left.wrapping_add(right) as f64;
        if all > 0.0 {
            let weighted = |x: f64, y: f64| (x * left as f64 + y * right as f64) / all;
            self.PCT_EXC_ADAPTER = weighted(self.PCT_EXC_ADAPTER, other.PCT_EXC_ADAPTER);
            self.PCT_EXC_MAPQ = weighted(self.PCT_EXC_MAPQ, other.PCT_EXC_MAPQ);
            self.PCT_EXC_DUPE = weighted(self.PCT_EXC_DUPE, other.PCT_EXC_DUPE);
            self.PCT_EXC_UNPAIRED = weighted(self.PCT_EXC_UNPAIRED, other.PCT_EXC_UNPAIRED);
            self.PCT_EXC_BASEQ = weighted(self.PCT_EXC_BASEQ, other.PCT_EXC_BASEQ);
            self.PCT_EXC_OVERLAP = weighted(self.PCT_EXC_OVERLAP, other.PCT_EXC_OVERLAP);
            self.PCT_EXC_CAPPED = weighted(self.PCT_EXC_CAPPED, other.PCT_EXC_CAPPED);
            self.PCT_EXC_TOTAL = (all - total as f64) / all;
        }
        <Self as MergeableMetricBase>::merge(self, MergeSource::Other(other))?;
        self.highQualityDepthHistogram
            .as_mut()
            .expect("validated histogram")
            .addHistogram(otherHigh);
        self.unfilteredDepthHistogram
            .as_mut()
            .expect("validated histogram")
            .addHistogram(otherDepth);
        if let (Some(quality), Some(otherQuality)) = (
            &mut self.unfilteredBaseQHistogram,
            &other.unfilteredBaseQHistogram,
        ) {
            quality.addHistogram(otherQuality);
        }
        Ok(self)
    }
    pub fn calculate_derived_fields(&mut self) -> JResult<()> {
        let (Some(high), Some(depth)) = (
            &self.highQualityDepthHistogram,
            &self.unfilteredDepthHistogram,
        ) else {
            return Err(picard(NEED_DEPTH));
        };
        if self.unfilteredBaseQHistogram.is_some() && self.theoreticalHetSensitivitySampleSize <= 0
        {
            return Err(picard(
                "Sample size is required when a baseQ histogram is given when deriving metrics.",
            ));
        }
        let len = self.coverageCap.wrapping_add(1);
        if len < 0 {
            return Err(error(
                "java.lang.NegativeArraySizeException",
                len.to_string(),
            ));
        }
        if len > i32::MAX - 2 {
            return Err(error(
                "java.lang.OutOfMemoryError",
                "Requested array size exceeds VM limit",
            ));
        }
        let mut array = vec![0_i64; len as usize];
        for bin in high.values() {
            let i = (*bin.getId()).min(self.coverageCap);
            let d = array
                .get_mut(i as usize)
                .ok_or_else(|| bounds(i, len as usize))?;
            *d = (*d as f64 + bin.getValue()) as i64;
        }
        self.GENOME_TERRITORY = high.getSumOfValues() as i64;
        self.MEAN_COVERAGE = high.getMean().map_err(invalid)?;
        self.SD_COVERAGE = high.getStandardDeviation().map_err(invalid)?;
        self.MEDIAN_COVERAGE = high.getMedian().map_err(invalid)?;
        self.MAD_COVERAGE = high.getMedianAbsoluteDeviation().map_err(invalid)?;
        let pct = |n: usize| {
            array.iter().skip(n).copied().fold(0_i64, i64::wrapping_add) as f64
                / self.GENOME_TERRITORY as f64
        };
        self.PCT_1X = pct(1);
        self.PCT_5X = pct(5);
        self.PCT_10X = pct(10);
        self.PCT_15X = pct(15);
        self.PCT_20X = pct(20);
        self.PCT_25X = pct(25);
        self.PCT_30X = pct(30);
        self.PCT_40X = pct(40);
        self.PCT_50X = pct(50);
        self.PCT_60X = pct(60);
        self.PCT_70X = pct(70);
        self.PCT_80X = pct(80);
        self.PCT_90X = pct(90);
        self.PCT_100X = pct(100);
        if high.getCount() > 0.0 {
            self.FOLD_80_BASE_PENALTY =
                self.MEAN_COVERAGE / high.getPercentile(0.2).map_err(invalid)?;
            self.FOLD_90_BASE_PENALTY =
                self.MEAN_COVERAGE / high.getPercentile(0.1).map_err(invalid)?;
            self.FOLD_95_BASE_PENALTY =
                self.MEAN_COVERAGE / high.getPercentile(0.05).map_err(invalid)?;
        } else {
            self.FOLD_80_BASE_PENALTY = 0.0;
            self.FOLD_90_BASE_PENALTY = 0.0;
            self.FOLD_95_BASE_PENALTY = 0.0;
        }
        if let Some(q) = &self.unfilteredBaseQHistogram {
            self.HET_SNP_SENSITIVITY = het_snp_sensitivity(
                depth,
                q,
                self.theoreticalHetSensitivitySampleSize as usize,
                LOG_ODDS_THRESHOLD,
            )?;
            self.HET_SNP_Q = f64::from(QualityUtil::getPhredScoreFromErrorProbability(
                1.0 - self.HET_SNP_SENSITIVITY,
            ));
        }
        Ok(())
    }
}
static WGS: MergeClass = MergeClass {
    binary_name: CLASS,
    parent: None,
    fields: &[
        MergeField::new(
            "intervals",
            "htsjdk.samtools.util.IntervalList",
            MergeRule::Manual,
        ),
        MergeField::new(
            "highQualityDepthHistogram",
            "htsjdk.samtools.util.Histogram",
            MergeRule::Manual,
        ),
        MergeField::new(
            "unfilteredDepthHistogram",
            "htsjdk.samtools.util.Histogram",
            MergeRule::Manual,
        ),
        MergeField::new(
            "unfilteredBaseQHistogram",
            "htsjdk.samtools.util.Histogram",
            MergeRule::Manual,
        ),
        MergeField::new("coverageCap", "int", MergeRule::AssertEquals),
        MergeField::new(
            "theoreticalHetSensitivitySampleSize",
            "int",
            MergeRule::Keep,
        ),
        MergeField::new("GENOME_TERRITORY", "long", MergeRule::Derived),
        MergeField::new("MEAN_COVERAGE", "double", MergeRule::Derived),
        MergeField::new("SD_COVERAGE", "double", MergeRule::Derived),
        MergeField::new("MEDIAN_COVERAGE", "double", MergeRule::Derived),
        MergeField::new("MAD_COVERAGE", "double", MergeRule::Derived),
        MergeField::new("PCT_EXC_ADAPTER", "double", MergeRule::Derived),
        MergeField::new("PCT_EXC_MAPQ", "double", MergeRule::Derived),
        MergeField::new("PCT_EXC_DUPE", "double", MergeRule::Derived),
        MergeField::new("PCT_EXC_UNPAIRED", "double", MergeRule::Derived),
        MergeField::new("PCT_EXC_BASEQ", "double", MergeRule::Derived),
        MergeField::new("PCT_EXC_OVERLAP", "double", MergeRule::Derived),
        MergeField::new("PCT_EXC_CAPPED", "double", MergeRule::Derived),
        MergeField::new("PCT_EXC_TOTAL", "double", MergeRule::Derived),
        MergeField::new("PCT_1X", "double", MergeRule::Derived),
        MergeField::new("PCT_5X", "double", MergeRule::Derived),
        MergeField::new("PCT_10X", "double", MergeRule::Derived),
        MergeField::new("PCT_15X", "double", MergeRule::Derived),
        MergeField::new("PCT_20X", "double", MergeRule::Derived),
        MergeField::new("PCT_25X", "double", MergeRule::Derived),
        MergeField::new("PCT_30X", "double", MergeRule::Derived),
        MergeField::new("PCT_40X", "double", MergeRule::Derived),
        MergeField::new("PCT_50X", "double", MergeRule::Derived),
        MergeField::new("PCT_60X", "double", MergeRule::Derived),
        MergeField::new("PCT_70X", "double", MergeRule::Derived),
        MergeField::new("PCT_80X", "double", MergeRule::Derived),
        MergeField::new("PCT_90X", "double", MergeRule::Derived),
        MergeField::new("PCT_100X", "double", MergeRule::Derived),
        MergeField::new("FOLD_80_BASE_PENALTY", "double", MergeRule::Derived),
        MergeField::new("FOLD_90_BASE_PENALTY", "double", MergeRule::Derived),
        MergeField::new("FOLD_95_BASE_PENALTY", "double", MergeRule::Derived),
        MergeField::new("HET_SNP_SENSITIVITY", "double", MergeRule::Derived),
        MergeField::new("HET_SNP_Q", "double", MergeRule::Derived),
    ],
};
impl MergeableMetricBase for WgsMetrics {
    fn merge_class(&self) -> &'static MergeClass {
        &WGS
    }
    fn read_merge_field(&self, _: &MergeClass, field: &MergeField) -> MergeValue {
        match field.name {
            "coverageCap" => MergeValue::Int(self.coverageCap),
            "theoreticalHetSensitivitySampleSize" => {
                MergeValue::Int(self.theoreticalHetSensitivitySampleSize)
            }
            "GENOME_TERRITORY" => MergeValue::Long(self.GENOME_TERRITORY),
            "MEAN_COVERAGE" => MergeValue::Double(self.MEAN_COVERAGE),
            "SD_COVERAGE" => MergeValue::Double(self.SD_COVERAGE),
            "MEDIAN_COVERAGE" => MergeValue::Double(self.MEDIAN_COVERAGE),
            "MAD_COVERAGE" => MergeValue::Double(self.MAD_COVERAGE),
            "PCT_EXC_ADAPTER" => MergeValue::Double(self.PCT_EXC_ADAPTER),
            "PCT_EXC_MAPQ" => MergeValue::Double(self.PCT_EXC_MAPQ),
            "PCT_EXC_DUPE" => MergeValue::Double(self.PCT_EXC_DUPE),
            "PCT_EXC_UNPAIRED" => MergeValue::Double(self.PCT_EXC_UNPAIRED),
            "PCT_EXC_BASEQ" => MergeValue::Double(self.PCT_EXC_BASEQ),
            "PCT_EXC_OVERLAP" => MergeValue::Double(self.PCT_EXC_OVERLAP),
            "PCT_EXC_CAPPED" => MergeValue::Double(self.PCT_EXC_CAPPED),
            "PCT_EXC_TOTAL" => MergeValue::Double(self.PCT_EXC_TOTAL),
            "PCT_1X" => MergeValue::Double(self.PCT_1X),
            "PCT_5X" => MergeValue::Double(self.PCT_5X),
            "PCT_10X" => MergeValue::Double(self.PCT_10X),
            "PCT_15X" => MergeValue::Double(self.PCT_15X),
            "PCT_20X" => MergeValue::Double(self.PCT_20X),
            "PCT_25X" => MergeValue::Double(self.PCT_25X),
            "PCT_30X" => MergeValue::Double(self.PCT_30X),
            "PCT_40X" => MergeValue::Double(self.PCT_40X),
            "PCT_50X" => MergeValue::Double(self.PCT_50X),
            "PCT_60X" => MergeValue::Double(self.PCT_60X),
            "PCT_70X" => MergeValue::Double(self.PCT_70X),
            "PCT_80X" => MergeValue::Double(self.PCT_80X),
            "PCT_90X" => MergeValue::Double(self.PCT_90X),
            "PCT_100X" => MergeValue::Double(self.PCT_100X),
            "FOLD_80_BASE_PENALTY" => MergeValue::Double(self.FOLD_80_BASE_PENALTY),
            "FOLD_90_BASE_PENALTY" => MergeValue::Double(self.FOLD_90_BASE_PENALTY),
            "FOLD_95_BASE_PENALTY" => MergeValue::Double(self.FOLD_95_BASE_PENALTY),
            "HET_SNP_SENSITIVITY" => MergeValue::Double(self.HET_SNP_SENSITIVITY),
            "HET_SNP_Q" => MergeValue::Double(self.HET_SNP_Q),
            _ => MergeValue::Null,
        }
    }
    fn write_merge_field(&mut self, _: &MergeClass, field: &MergeField, value: MergeValue) {
        if let ("coverageCap", MergeValue::Int(n)) = (field.name, value) {
            self.coverageCap = n
        }
    }
    fn calculateDerivedFields(&mut self) -> JResult<()> {
        WgsMetrics::calculate_derived_fields(self)
    }
}

// Histogram indices, summation order and all 600 possible rejection draws
// follow TheoreticalSensitivity for the Java HET SNP calculation.
fn normalized(h: &Histogram<i32>) -> Vec<f64> {
    let sum = h.getSumOfValues();
    (0..h.size())
        .map(|i| h.get(&i).map_or(0.0, |v| v.getValue() / sum))
        .collect()
}
fn het_snp_sensitivity(
    depth: &Histogram<i32>,
    quality: &Histogram<i32>,
    samples: usize,
    log_odds: f64,
) -> JResult<f64> {
    let distribution = normalized(depth);
    let n = distribution.len().min(1001);
    let mut weights = normalized(quality);
    let mut max = *weights.first().ok_or_else(|| bounds(0, 0))?;
    for &v in &weights {
        if v > max {
            max = v
        }
    }
    if max == 0.0 {
        return Err(picard("Quality score distribution is empty."));
    }
    weights.iter_mut().for_each(|v| *v /= max);
    let empty = weights.iter().all(|w| w.is_nan());
    let mut rng = Random::new(51);
    let mut draw = || {
        if !empty {
            for _ in 0..600 {
                let index = (weights.len() as f64 * rng.nextDouble()) as usize;
                if rng.nextDouble() < weights[index] {
                    return index as i32;
                }
            }
        }
        0
    };
    let mut sums: Vec<_> = (0..n).map(|_| Vec::with_capacity(samples)).collect();
    for _ in 0..samples {
        let mut sum = 0_i32;
        for row in &mut sums {
            row.push(sum);
            sum = sum.wrapping_add(draw())
        }
    }
    for row in &mut sums {
        row.sort_unstable()
    }
    let mut alt = vec![0.; n];
    let mut result = 0.;
    for i in 0..n {
        let threshold = 10.0 * (i as f64 * std::f64::consts::LOG10_2 + log_odds);
        for j in (1..i).rev() {
            alt[j] = (i as f64 * 0.5 / j as f64) * alt[j - 1]
        }
        alt[0] = 0.5_f64.powi(i as i32);
        alt[i] = alt[0];
        for j in 0..=i {
            let below = sums[j].partition_point(|&x| threshold > f64::from(x));
            let above = (samples - below) as f64 / samples as f64;
            result += distribution[i] * alt[j] * above;
        }
    }
    Ok(result)
}
