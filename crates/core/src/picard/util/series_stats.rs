//! Port of `picard/util/SeriesStats.java` (owner: U-BASE).

use rupicard_boundary::batch::Caps;
use rupicard_boundary::channel::{Channel, Fault, Transport};
use rupicard_jdk::java::lang::{jls, math};
use rupicard_jdk::java::util::tree_map::{NaturalDouble, TreeMap};
use rupicard_spi::functions;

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

    pub fn get_last(&self) -> f64 {
        self.last
    }

    pub fn get_count(&self) -> i32 {
        self.count
    }

    pub fn get_min(&self) -> f64 {
        if self.count != 0 { self.min } else { f64::NAN }
    }

    pub fn get_max(&self) -> f64 {
        if self.count != 0 { self.max } else { f64::NAN }
    }

    /// The number of different values.
    pub fn get_uniq(&self) -> i32 {
        self.bins.size() as i32
    }

    pub fn get_mean(&self) -> f64 {
        if self.count != 0 {
            self.sum / f64::from(self.count)
        } else {
            f64::NAN
        }
    }

    pub fn get_median(&self) -> f64 {
        self.get_percentile(50.0)
    }

    /// The value at a percentile; the greatest one for an index outside the series.
    pub fn get_percentile(&self, percentile: f64) -> f64 {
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
    pub fn get_std<T: Transport>(&self, ch: &mut Channel<T>, caps: &Caps) -> Result<f64, Fault> {
        if self.count == 0 {
            return Ok(f64::NAN);
        }
        let mean = self.get_mean();
        let deviations: Vec<f64> = self.bins.entrySet().map(|(v, _)| v - mean).collect();
        let squares = functions::pow_to(ch, caps, &deviations, 2.0)?;
        let mut vsum = 0.0;
        for (square, (_, size)) in squares.iter().zip(self.bins.entrySet()) {
            vsum += square * *size as f64;
        }
        Ok(math::sqrt(vsum / f64::from(self.count)))
    }
}
