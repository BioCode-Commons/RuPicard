// Adapted from Hipparchus 2.0 stat.descriptive.StreamingStatistics,
// FirstMoment and SecondMoment (Apache-2.0).
#[derive(Clone, Copy, Default)]
pub(crate) struct StreamingStatistics {
    count: u64,
    mean: f64,
    m2: f64,
}
impl StreamingStatistics {
    pub(crate) fn addValue(&mut self, value: f64) {
        self.count += 1;
        let dev = value - self.mean;
        let nDev = dev / self.count as f64;
        self.mean += nDev;
        self.m2 += (self.count as f64 - 1.0) * dev * nDev;
    }
    pub(crate) fn getN(self) -> u64 {
        self.count
    }
    pub(crate) fn getMean(self) -> f64 {
        if self.count == 0 { f64::NAN } else { self.mean }
    }
    pub(crate) fn getVariance(self) -> f64 {
        match self.count {
            0 => f64::NAN,
            1 => 0.0,
            n => self.m2 / (n as f64 - 1.0),
        }
    }
}
