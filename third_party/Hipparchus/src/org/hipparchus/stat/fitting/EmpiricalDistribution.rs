// Adapted from Hipparchus 2.0 stat.fitting.EmpiricalDistribution (Apache-2.0).
use crate::{MathError, normal::NormalDistribution, statistics::StreamingStatistics};

/// Hipparchus's default 1,000-bin distribution for finite observations.
pub struct EmpiricalDistribution {
    binStats: Vec<StreamingStatistics>,
    upperBounds: Vec<f64>,
    min: f64,
    max: f64,
    delta: f64,
}
impl EmpiricalDistribution {
    pub const DEFAULT_BIN_COUNT: usize = 1000;
    pub fn load(data: &[f64]) -> Result<Self, MathError> {
        let mut min = f64::NAN;
        let mut max = f64::NAN;
        for &v in data {
            if !v.is_finite() {
                return Err(MathError::NonFinite);
            }
            if min.is_nan() || v < min {
                min = v;
            }
            if max.is_nan() || v > max {
                max = v;
            }
        }
        let delta = (max - min) / Self::DEFAULT_BIN_COUNT as f64;
        let mut result = Self {
            binStats: vec![StreamingStatistics::default(); Self::DEFAULT_BIN_COUNT],
            upperBounds: vec![0.; Self::DEFAULT_BIN_COUNT],
            min,
            max,
            delta,
        };
        result.fillBinStats(data);
        Ok(result)
    }
    fn fillBinStats(&mut self, data: &[f64]) {
        for &v in data {
            let i = self.findBin(v);
            self.binStats[i].addValue(v);
        }
        self.upperBounds[0] = self.binStats[0].getN() as f64 / data.len() as f64;
        for i in 1..Self::DEFAULT_BIN_COUNT - 1 {
            self.upperBounds[i] =
                self.upperBounds[i - 1] + self.binStats[i].getN() as f64 / data.len() as f64;
        }
        self.upperBounds[Self::DEFAULT_BIN_COUNT - 1] = 1.0;
    }
    fn findBin(&self, value: f64) -> usize {
        let i = ((value - self.min) / self.delta).ceil() as usize;
        i.saturating_sub(1).min(Self::DEFAULT_BIN_COUNT - 1)
    }
    fn pBminus(&self, i: usize) -> f64 {
        if i == 0 { 0.0 } else { self.upperBounds[i - 1] }
    }
    fn pB(&self, i: usize) -> f64 {
        if i == 0 {
            self.upperBounds[0]
        } else {
            self.upperBounds[i] - self.upperBounds[i - 1]
        }
    }
    pub fn cumulativeProbability(&self, x: f64) -> Result<f64, MathError> {
        if x < self.min {
            return Ok(0.0);
        }
        if x >= self.max {
            return Ok(1.0);
        }
        let i = self.findBin(x);
        let bin = self.binStats[i];
        let previous = self.pBminus(i);
        let probability = self.pB(i);
        // Hipparchus also uses a constant kernel for a bin with no observations.
        // The mean is NaN there and the probability mass is zero.
        if bin.getN() < 2 || bin.getVariance() == 0.0 {
            return Ok(if x < bin.getMean() {
                previous
            } else {
                previous + probability
            });
        }
        let kernel = NormalDistribution {
            mean: bin.getMean(),
            standardDeviation: bin.getVariance().sqrt(),
        };
        // Only these two entries of getUpperBounds() contribute to this query.
        let lower = if i == 0 {
            self.min
        } else {
            self.min + self.delta * i as f64
        };
        let upper = if i + 1 == Self::DEFAULT_BIN_COUNT {
            self.max
        } else {
            self.min + self.delta * (i + 1) as f64
        };
        let mass = kernel.probability(lower, upper)?;
        let within =
            (kernel.cumulativeProbability(x)? - kernel.cumulativeProbability(lower)?) / mass;
        Ok(previous + probability * within)
    }
}
