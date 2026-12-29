//! Port of `picard/analysis/TheoreticalSensitivity.java` (owner: U-THEO).

//! The two simulations have different depth limits and different PRNG
//! lifetimes. In particular the last draw of every cumulative sample is
//! discarded but still advances the next sample's wheel.
use crate::helpers::{
    exceptions::{error, illegal_argument},
    lifecycle,
};
use rupicard_jdk::java::util::random::Random;

const CLASS: &str = "TheoreticalSensitivity";
const SEED: i64 = 51;
pub(crate) const LOG_ODDS: f64 = 6.2;

// Standalone Picard 3.5.0 methods. Both RNGs are seeded per depth exactly as
// in the reference and the final discarded draw advances the next iteration.
use super::theoretical_sensitivity_metrics::TheoreticalSensitivityMetrics;
use commons_math::{distribution::BinomialDistribution, random::Well19937c};
use ruhtsjdk::htsjdk::samtools::util::{Histogram, QualityUtil};
use rupicard_jdk::java::lang::{math, throwable::JResult};

const SAMPLING_MAX: i32 = 600;
const MAX_CONSIDERED_DEPTH_HET_SENS: usize = 1000;
const LARGE_NUMBER_OF_DRAWS: i32 = 10;
const DEPTH_BIN_WIDTH: f64 = 0.01;
pub struct RouletteWheel {
    probabilities: Vec<f64>,
    /// Every weight is NaN, as after normalizing a histogram without bases.
    empty: bool,
    rng: Random,
}
#[allow(non_snake_case)]
impl RouletteWheel {
    pub fn new(weights: &[f64]) -> JResult<Self> {
        let mut max = *weights.first().ok_or_else(|| {
            error(
                "java.lang.ArrayIndexOutOfBoundsException",
                "Index 0 out of bounds for length 0",
            )
        })?;
        for &value in &weights[1..] {
            if value > max {
                max = value
            }
        }
        if max == 0.0 {
            return Err(error(
                "picard.PicardException",
                "Quality score distribution is empty.",
            ));
        }
        let probabilities: Vec<_> = weights.iter().map(|x| x / max).collect();
        Ok(Self {
            rng: Random::new(SEED),
            empty: probabilities.iter().all(|p| p.is_nan()),
            probabilities,
        })
    }
    /// Shortcut for an empty wheel: no number is less than NaN, so Java rejects 600 candidates and
    /// returns 0 each time. The generator belongs to this wheel alone, so leaving out its steps
    /// changes no later draw.
    pub fn draw(&mut self) -> i32 {
        if self.empty {
            return 0;
        }
        for _ in 0..SAMPLING_MAX {
            let n = (self.probabilities.len() as f64 * self.rng.nextDouble()) as usize;
            if self.rng.nextDouble() < self.probabilities[n] {
                return n as i32;
            }
        }
        0
    }
    pub fn sampleCumulativeSums(
        &mut self,
        maxNumberOfSummands: i32,
        sampleSize: i32,
        withLogging: bool,
    ) -> Vec<Vec<i32>> {
        let log = lifecycle::log(CLASS);
        let mut sums: Vec<_> = (0..maxNumberOfSummands).map(|_| Vec::new()).collect();
        for iteration in 0..sampleSize {
            let mut sum = 0_i32;
            for m in &mut sums {
                m.push(sum);
                sum = sum.wrapping_add(self.draw())
            }
            if withLogging && iteration % 1000 == 0 {
                log.info([format!("{iteration} sampling iterations completed")]);
            }
        }
        sums
    }
}
#[derive(Default)]
pub struct TheoreticalSensitivity;
#[allow(non_snake_case)]
impl TheoreticalSensitivity {
    pub fn new() -> Self {
        Self
    }
    pub fn hetSNPSensitivity(
        depth: &[f64],
        quality: &[f64],
        sampleSize: i32,
        threshold: f64,
    ) -> JResult<f64> {
        Self::hetSNPSensitivityWithLogging(depth, quality, sampleSize, threshold, true)
    }
    pub fn hetSNPSensitivityWithLogging(
        depth: &[f64],
        quality: &[f64],
        sampleSize: i32,
        threshold: f64,
        withLogging: bool,
    ) -> JResult<f64> {
        let log = lifecycle::log(CLASS);
        let info = |text| {
            if withLogging {
                log.info([text]);
            }
        };
        let n = depth.len().min(MAX_CONSIDERED_DEPTH_HET_SENS + 1);
        info("Creating Roulette Wheel");
        let mut wheel = RouletteWheel::new(quality)?;
        info("Calculating quality sums from quality sampler");
        let mut sums = wheel.sampleCumulativeSums(n as i32, sampleSize, withLogging);
        // Java computes Math.log10(2). Its documentation allows an error of 1 ulp. This is equal
        // for a JVM that returns the nearest double, 0x3fd34413509f79ff, which is LOG10_2. Temurin
        // 17.0.21.1 on amd64 does, as measured in the interpreter and in compiled code.
        let thresholds: Vec<_> = (0..n)
            .map(|k| 10.0 * (k as f64 * std::f64::consts::LOG10_2 + threshold))
            .collect();
        info("Calculating theoretical het sensitivity");
        let probabilities = Self::proportionsAboveThresholds(&mut sums, &thresholds);
        let alt = Self::hetAltDepthDistribution(n as i32);
        let mut result = 0.;
        for i in 0..n {
            for (j, p) in probabilities.iter().enumerate().take(i + 1) {
                result += depth[i] * alt[i][j] * p[i];
            }
        }
        Ok(result)
    }
    pub fn proportionsAboveThresholds(lists: &mut [Vec<i32>], thresholds: &[f64]) -> Vec<Vec<f64>> {
        lists
            .iter_mut()
            .map(|list| {
                list.sort_unstable();
                let mut j = 0;
                thresholds
                    .iter()
                    .map(|&threshold| {
                        while j < list.len() && threshold > f64::from(list[j]) {
                            j += 1
                        }
                        if j == list.len() {
                            0.0
                        } else {
                            (list.len() - j) as f64 / list.len() as f64
                        }
                    })
                    .collect()
            })
            .collect()
    }
    pub fn hetAltDepthDistribution(n: i32) -> Vec<Vec<f64>> {
        let mut rows: Vec<Vec<f64>> = Vec::new();
        for i in 0..n {
            let mut row = vec![math::pow(0.5, f64::from(i))];
            for j in 1..i {
                row.push(
                    (f64::from(i) * 0.5 / f64::from(j)) * rows[(i - 1) as usize][(j - 1) as usize],
                );
            }
            if i > 0 {
                row.push(row[0])
            }
            rows.push(row);
        }
        rows
    }
    pub fn normalizeHistogram(h: Option<&Histogram<i32>>) -> JResult<Vec<f64>> {
        let h = h.ok_or_else(|| {
            error(
                "picard.PicardException",
                "Histogram is null and cannot be normalized",
            )
        })?;
        let sum = h.getSumOfValues();
        Ok((0..h.size())
            .map(|i| h.get(&i).map_or(0., |bin| bin.getValue() / sum))
            .collect())
    }
    pub fn isCalled(totalDepth: i32, altDepth: i32, sum: f64, af: f64, threshold: f64) -> bool {
        let limit = 10.0
            * (f64::from(altDepth) * -math::log10(af)
                + f64::from(totalDepth.wrapping_sub(altDepth)) * -math::log10(1.0 - af)
                + threshold);
        sum > limit
    }
    pub fn sensitivityAtConstantDepthWithSeed(
        depth: i32,
        quality: &Histogram<i32>,
        threshold: f64,
        sampleSize: i32,
        af: f64,
        seed: i64,
    ) -> JResult<f64> {
        if depth == 0 {
            return Ok(0.0);
        }
        let mut wheel = RouletteWheel::new(&Self::trimDistribution(&Self::normalizeHistogram(
            Some(quality),
        )?))?;
        let mut normal = Random::new(seed);
        let mut generator = Well19937c::from_i64(seed);
        let distribution =
            BinomialDistribution::new(depth, af).map_err(|e| illegal_argument(e.to_string()))?;
        let mean = quality.getMean().map_err(illegal_argument)?;
        let sd = quality.getStandardDeviation().map_err(illegal_argument)?;
        let mut called = 0;
        for _ in 0..sampleSize {
            let alt = distribution
                .sample(&mut generator)
                .map_err(|e| illegal_argument(e.to_string()))?;
            let sum = if alt < LARGE_NUMBER_OF_DRAWS {
                (0..alt).fold(0_i32, |s, _| s.wrapping_add(wheel.draw()))
            } else {
                Self::drawSumOfQScores(alt, mean, sd, normal.nextGaussian())
            };
            if Self::isCalled(depth, alt, f64::from(sum), af, threshold) {
                called += 1
            }
        }
        Ok(f64::from(called) / f64::from(sampleSize))
    }
    pub fn drawSumOfQScores(alt: i32, mean: f64, sd: f64, z: f64) -> i32 {
        (f64::from(alt) * mean + z * f64::from(alt).sqrt() * sd) as i32
    }
    pub fn sensitivityAtConstantDepth(
        depth: i32,
        quality: &Histogram<i32>,
        threshold: f64,
        sampleSize: i32,
        af: f64,
    ) -> JResult<f64> {
        Self::sensitivityAtConstantDepthWithSeed(depth, quality, threshold, sampleSize, af, SEED)
    }
    pub fn theoreticalSensitivity(
        depth: &Histogram<i32>,
        quality: &Histogram<i32>,
        sampleSize: i32,
        threshold: f64,
        af: f64,
    ) -> JResult<f64> {
        if !af.is_nan() && !(0.0..=1.0).contains(&af) {
            return Err(illegal_argument(
                "Allele fractions must be between 0 and 1.",
            ));
        }
        let probabilities = Self::normalizeHistogram(Some(depth))?;
        let mut sensitivity = 0.0;
        let mut current = 0;
        let mut right = 0.0;
        while current < probabilities.len() {
            let mut delta = 0.0;
            while current < probabilities.len()
                && (delta == 0.0
                    || (delta < DEPTH_BIN_WIDTH && probabilities[current] < DEPTH_BIN_WIDTH / 2.0))
            {
                delta += probabilities[current];
                current += 1;
            }
            let left = right;
            right = Self::sensitivityAtConstantDepth(
                current as i32,
                quality,
                threshold,
                sampleSize,
                af,
            )?;
            sensitivity += delta * (left + right) / 2.0;
        }
        Ok(sensitivity)
    }
    pub fn trimDistribution(distribution: &[f64]) -> Vec<f64> {
        let n = distribution
            .iter()
            .rposition(|x| *x != 0.0)
            .map_or(0, |i| i + 1);
        distribution[..n].to_vec()
    }
    pub fn calculateSensitivities(
        sampleSize: i32,
        depth: &Histogram<i32>,
        quality: &Histogram<i32>,
        fractions: &[f64],
    ) -> JResult<Vec<TheoreticalSensitivityMetrics>> {
        fractions
            .iter()
            .map(|&af| {
                let s = Self::theoreticalSensitivity(depth, quality, sampleSize, LOG_ODDS, af)?;
                Ok(TheoreticalSensitivityMetrics {
                    ALLELE_FRACTION: af,
                    THEORETICAL_SENSITIVITY: s,
                    THEORETICAL_SENSITIVITY_Q: QualityUtil::getPhredScoreFromErrorProbability(
                        1.0 - s,
                    ),
                    LOG_ODDS_THRESHOLD: LOG_ODDS,
                    SAMPLE_SIZE: sampleSize,
                })
            })
            .collect()
    }
}
