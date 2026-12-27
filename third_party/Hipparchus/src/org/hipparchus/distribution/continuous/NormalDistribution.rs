// Adapted from Hipparchus 2.0 distribution.continuous.NormalDistribution (Apache-2.0).
use crate::{
    MathError,
    erf::{erf_interval, erfc},
};
#[derive(Clone, Copy)]
pub(crate) struct NormalDistribution {
    pub(crate) mean: f64,
    pub(crate) standardDeviation: f64,
}
impl NormalDistribution {
    pub(crate) fn cumulativeProbability(self, x: f64) -> Result<f64, MathError> {
        let dev = x - self.mean;
        if dev.abs() > 40.0 * self.standardDeviation {
            return Ok(if dev < 0.0 { 0.0 } else { 1.0 });
        }
        Ok(0.5 * erfc(-dev / (self.standardDeviation * std::f64::consts::SQRT_2))?)
    }
    pub(crate) fn probability(self, x0: f64, x1: f64) -> Result<f64, MathError> {
        let denom = self.standardDeviation * std::f64::consts::SQRT_2;
        Ok(0.5 * erf_interval((x0 - self.mean) / denom, (x1 - self.mean) / denom)?)
    }
}
