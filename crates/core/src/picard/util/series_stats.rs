//! Port of `picard/util/SeriesStats.java` (owner: U-BASE).

use rupicard_jdk::java::lang::{jls, math};
use rupicard_jdk::java::util::tree_map::{NaturalDouble, TreeMap};

/// Statistics of a series of numbers. The bins have `Double`'s order: -0.0 and 0.0 have a bin each,
/// and all NaNs share the last one.
pub struct SeriesStats {
    last: f64,
    count: i32,
    sum: f64,
    min: f64,
    max: f64,
    bins: TreeMap<f64, i64, NaturalDouble>,
}

impl Default for SeriesStats {
    fn default() -> Self {
        SeriesStats {
            last: f64::NAN,
            count: 0,
            sum: 0.0,
            min: f64::NAN,
            max: f64::NAN,
            bins: TreeMap::new(),
        }
    }
}

#[allow(non_snake_case)]
impl SeriesStats {
    pub fn new() -> Self {
        SeriesStats::default()
    }

    /// Adds a number to the series.
    pub fn add(&mut self, v: f64) {
        self.last = v;
        self.sum += v;
        if self.count > 0 {
            self.min = math::min_f64(self.min, v);
            self.max = math::max_f64(self.max, v);
        } else {
            self.min = v;
            self.max = v;
        }
        self.count = self.count.wrapping_add(1);
        match self.bins.getMut(&v) {
            Some(size) => *size = size.wrapping_add(1),
            None => {
                self.bins.put(v, 1);
            }
        }
    }

    pub fn getLast(&self) -> f64 {
        self.last
    }

    pub fn getCount(&self) -> i32 {
        self.count
    }

    pub fn getMin(&self) -> f64 {
        if self.count != 0 { self.min } else { f64::NAN }
    }

    pub fn getMax(&self) -> f64 {
        if self.count != 0 { self.max } else { f64::NAN }
    }

    /// The number of different values.
    pub fn getUniq(&self) -> i32 {
        self.bins.size() as i32
    }

    pub fn getMean(&self) -> f64 {
        if self.count != 0 {
            self.sum / f64::from(self.count)
        } else {
            f64::NAN
        }
    }

    pub fn getMedian(&self) -> f64 {
        self.getPercentile(50.0)
    }

    /// The value at a percentile; the greatest one for an index outside the series.
    pub fn getPercentile(&self, percentile: f64) -> f64 {
        if self.count == 0 {
            return f64::NAN;
        }
        if self.count == 1 {
            return self.last;
        }
        let percentile_index = jls::d2i(f64::from(self.count) * percentile / 100.0);
        let mut index = 0i32;
        for (value, size) in self.bins.entrySet() {
            let end = i64::from(index).wrapping_add(*size);
            if percentile_index >= index && i64::from(percentile_index) < end {
                return *value;
            }
            index = end as i32;
        }
        // count is 0 until the first add, and every add leaves its value in a bin
        *self
            .bins
            .lastKey()
            .expect("a series with a count has a bin")
    }

    /// The standard deviation. The squares are added in the order of the bins.
    pub fn getStd(&self) -> f64 {
        if self.count == 0 {
            return f64::NAN;
        }
        let mean = self.getMean();
        let mut vsum = 0.0;
        for (value, size) in self.bins.entrySet() {
            let deviation = *value - mean;
            vsum += (deviation * deviation) * *size as f64;
        }
        (vsum / f64::from(self.count)).sqrt()
    }
}
