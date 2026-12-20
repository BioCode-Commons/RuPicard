//! WgsMetrics.calculateDerivedFields and its two sensitivity calculations.
//! The standalone U-THEO module is a stub on this base.

use crate::helpers::hts_wgs::{Metrics, caps};
use crate::picard::cmdline::command_line_program::Clp;
use crate::picard::picard_exception::picard_exception;
use ruhtsjdk::htsjdk::samtools::util::Histogram;
use rupicard_boundary::batch::Caps;
use rupicard_boundary::channel::{Channel, Fault, Transport};
use rupicard_boundary::value::Value;
use rupicard_boundary::wire::JavaString;
use rupicard_spi::functions::{self, Binomial, Function, Gaussians};
use rupicard_spi::runtime::{self, Level};

pub(super) const COLUMNS: &str = concat!(
    "GENOME_TERRITORY\tMEAN_COVERAGE\tSD_COVERAGE\tMEDIAN_COVERAGE\tMAD_COVERAGE\t",
    "PCT_EXC_ADAPTER\tPCT_EXC_MAPQ\tPCT_EXC_DUPE\tPCT_EXC_UNPAIRED\tPCT_EXC_BASEQ\t",
    "PCT_EXC_OVERLAP\tPCT_EXC_CAPPED\tPCT_EXC_TOTAL\tPCT_1X\tPCT_5X\tPCT_10X\tPCT_15X\t",
    "PCT_20X\tPCT_25X\tPCT_30X\tPCT_40X\tPCT_50X\tPCT_60X\tPCT_70X\tPCT_80X\t",
    "PCT_90X\tPCT_100X\tFOLD_80_BASE_PENALTY\tFOLD_90_BASE_PENALTY\tFOLD_95_BASE_PENALTY\t",
    "HET_SNP_SENSITIVITY\tHET_SNP_Q"
);

// Constructor and uniform draws only, from the B4J clean-room Random
// (0d606d5, crates/jdk/src/java/util/random.rs, Java SE 17 Random Javadoc,
// crates/jdk/docs/Random-model.md). No Gaussian state: those draws use F4.
// Imported from BioCode-Commons/RuGATK 5ad05b3 staging/j2; relicensed MIT by the owner for RuPicard.
const MULTIPLIER: i64 = 0x5DEECE66D;
const ADDEND: i64 = 0xB;
const MASK: i64 = (1i64 << 48) - 1;

#[derive(Clone, Debug)]
struct Random {
    seed: i64,
}

impl Random {
    pub fn new(seed: i64) -> Self {
        Random {
            seed: (seed ^ MULTIPLIER) & MASK,
        }
    }

    /// `next(bits)` for `1 <= bits <= 32`.
    fn next(&mut self, bits: u32) -> i32 {
        self.seed = self.seed.wrapping_mul(MULTIPLIER).wrapping_add(ADDEND) & MASK;
        ((self.seed as u64) >> (48 - bits)) as i32
    }

    /// `next_double()`.
    pub fn next_double(&mut self) -> f64 {
        let hi = (self.next(26) as i64) << 27;
        let lo = self.next(27) as i64;
        (hi + lo) as f64 / (1i64 << 53) as f64
    }
}

const SEED: i64 = 51;
struct RouletteWheel {
    random: Random,
    probabilities: Vec<f64>,
}

impl RouletteWheel {
    fn new<T: Transport>(ch: &mut Channel<T>, mut weights: Vec<f64>) -> Result<Self, Fault> {
        let mut max = weights[0];
        for &x in &weights {
            if x > max {
                max = x;
            }
        }
        if max == 0.0 {
            return Err(picard_exception(
                ch,
                &JavaString::of("Quality score distribution is empty."),
            ));
        }
        weights.iter_mut().for_each(|x| *x /= max);
        Ok(Self {
            random: Random::new(SEED),
            probabilities: weights,
        })
    }
    fn draw(&mut self) -> i32 {
        for _ in 0..600 {
            let i = (self.probabilities.len() as f64 * self.random.next_double()) as usize;
            if self.random.next_double() < self.probabilities[i] {
                return i as i32;
            }
        }
        0
    }
}

fn histogram(bins: &[i64]) -> Histogram<i32> {
    let mut h = Histogram::new();
    for (i, &n) in bins.iter().enumerate() {
        h.incrementBy(i as i32, n as f64);
    }
    h
}

fn normalized(bins: &[i64]) -> Vec<f64> {
    let sum = bins.iter().fold(0.0, |a, &n| a + n as f64);
    bins.iter().map(|&n| n as f64 / sum).collect()
}

fn het<T: Transport>(
    ch: &mut Channel<T>,
    caps: &Caps,
    depth: &[i64],
    quals: &[i64],
    samples: i32,
) -> Result<f64, Fault> {
    let log = |ch: &mut Channel<T>, s: &str| {
        runtime::log(
            ch,
            "picard.analysis.TheoreticalSensitivity",
            Level::Info,
            None,
            &[Value::str(s)],
        )
    };
    let depths = normalized(depth);
    let n = depths.len().min(1001);
    log(ch, "Creating Roulette Wheel")?;
    let mut wheel = RouletteWheel::new(ch, normalized(quals))?;
    log(ch, "Calculating quality sums from quality sampler")?;
    let mut sums: Vec<Vec<i32>> = (0..n)
        .map(|_| Vec::with_capacity(samples as usize))
        .collect();
    for i in 0..samples {
        let mut sum = 0;
        for row in &mut sums {
            row.push(sum);
            sum += wheel.draw();
        }
        if i % 1000 == 0 {
            let text = runtime::format(ch, "%d sampling iterations completed", &[Value::Int(i)])?;
            log(ch, &text.to_string_lossy())?;
        }
    }
    let log2 = functions::math(ch, caps, Function::Log10, &[2.0])?[0];
    log(ch, "Calculating theoretical het sensitivity")?;
    for row in &mut sums {
        row.sort_unstable();
    }
    let exponents: Vec<_> = (0..n).map(|i| i as f64).collect();
    let powers = functions::pow_of(ch, caps, 0.5, &exponents)?;
    // Only the preceding binomial row is needed. For each sorted sample,
    // Picard includes ties at the threshold.
    let mut previous = vec![0.; n];
    let mut next = vec![0.; n];
    let mut sensitivity = 0.;
    for i in 0..n {
        let threshold = 10. * (i as f64 * log2 + 3.);
        next[0] = powers[i];
        next[i] = powers[i];
        for m in 1..i {
            next[m] = (i as f64 * 0.5 / m as f64) * previous[m - 1];
        }
        for m in 0..=i {
            let below = sums[m].partition_point(|&v| (v as f64) < threshold);
            let proportion = (sums[m].len() - below) as f64 / f64::from(samples);
            sensitivity += depths[i] * next[m] * proportion;
        }
        std::mem::swap(&mut previous, &mut next);
    }
    Ok(sensitivity)
}

pub(super) struct Counts {
    pub high: Vec<i64>,
    pub depth: Vec<i64>,
    pub baseq: Vec<i64>,
    // adapter, MAPQ, duplicate, unpaired, base quality, overlap, cap
    pub excluded: [i64; 7],
}

impl Counts {
    pub fn metrics<T: Transport>(
        &self,
        ch: &mut Channel<T>,
        samples: i32,
    ) -> Result<Vec<Value>, Fault> {
        if samples <= 0 {
            return Err(picard_exception(
                ch,
                &JavaString::of(
                    "Sample size is required when a baseQ histogram is given when deriving metrics.",
                ),
            ));
        }
        let h = histogram(&self.high);
        let total = h.getSum().map_err(Fault::Internal)?;
        let all = [2, 0, 1, 3, 4, 5, 6]
            .iter()
            .fold(total, |a, &i| a + self.excluded[i] as f64);
        let territory = h.getSumOfValues() as i64;
        let mean = h.getMean().map_err(Fault::Internal)?;
        let mut result = vec![
            Value::Long(territory),
            Value::double(mean),
            Value::double(h.getStandardDeviation().map_err(Fault::Internal)?),
            Value::double(h.getMedian().map_err(Fault::Internal)?),
            Value::double(h.getMedianAbsoluteDeviation().map_err(Fault::Internal)?),
        ];
        let ratio = |n| Value::double(if all == 0. { 0. } else { n / all });
        result.extend(self.excluded.iter().map(|&v| ratio(v as f64)));
        result.push(ratio(all - total));
        for threshold in [1, 5, 10, 15, 20, 25, 30, 40, 50, 60, 70, 80, 90, 100] {
            let sum = self
                .high
                .iter()
                .skip(threshold)
                .copied()
                .fold(0i64, i64::wrapping_add);
            result.push(Value::double(sum as f64 / territory as f64));
        }
        for percentile in [0.2, 0.1, 0.05] {
            result.push(Value::double(if territory > 0 {
                mean / h.getPercentile(percentile).map_err(Fault::Internal)?
            } else {
                0.
            }));
        }
        let limits = caps(ch)?;
        let sensitivity = het(ch, &limits, &self.depth, &self.baseq, samples)?;
        let score = functions::phred_scores(ch, &limits, &[1. - sensitivity])?[0];
        result.extend([Value::double(sensitivity), Value::Int(score)]);
        Ok(result)
    }

    pub fn sensitivity_file<T: Transport>(
        &self,
        clp: &mut Clp<'_, T>,
        path: &JavaString,
        samples: i32,
        fractions: &[f64],
    ) -> Result<(), Fault> {
        let limits = caps(clp.ch)?;
        let depth = normalized(&self.depth);
        let mut qualities = normalized(&self.baseq);
        while qualities.last() == Some(&0.) {
            qualities.pop();
        }
        let h = histogram(&self.baseq);
        let sim = Simulation {
            samples,
            qualities,
            mean: h.getMean().map_err(Fault::Internal)?,
            sd: h.getStandardDeviation().map_err(Fault::Internal)?,
            limits,
        };
        let mut rows = Vec::new();
        for &fraction in fractions {
            let logs =
                functions::math(clp.ch, &limits, Function::Log10, &[fraction, 1. - fraction])?;
            let (mut i, mut right, mut sensitivity) = (0, 0., 0.);
            while i < depth.len() {
                let mut delta = 0.;
                while i < depth.len() && (delta == 0. || (delta < 0.01 && depth[i] < 0.005)) {
                    delta += depth[i];
                    i += 1;
                }
                let left = right;
                right = sim.at_depth(clp.ch, i as i32, fraction, &logs)?;
                sensitivity += delta * (left + right) / 2.;
            }
            let score = functions::phred_scores(clp.ch, &limits, &[1. - sensitivity])?[0];
            rows.push([
                Value::double(fraction),
                Value::double(sensitivity),
                Value::Int(score),
                Value::double(6.2),
                Value::Int(samples),
            ]);
        }
        let mut output = Metrics::open(clp, path)?;
        output.bean("picard.analysis.TheoreticalSensitivityMetrics", "ALLELE_FRACTION\tTHEORETICAL_SENSITIVITY\tTHEORETICAL_SENSITIVITY_Q\tLOG_ODDS_THRESHOLD\tSAMPLE_SIZE")?;
        for row in rows {
            output.row(row)?;
        }
        output.finish(false)
    }
}

struct Simulation {
    samples: i32,
    qualities: Vec<f64>,
    mean: f64,
    sd: f64,
    limits: Caps,
}

impl Simulation {
    fn at_depth<T: Transport>(
        &self,
        ch: &mut Channel<T>,
        depth: i32,
        fraction: f64,
        logs: &[f64],
    ) -> Result<f64, Fault> {
        let mut wheel = RouletteWheel::new(ch, self.qualities.clone())?;
        let mut binomial = Binomial::new(SEED, depth, fraction);
        let mut gaussian = Gaussians::new(SEED);
        let mut called = 0;
        let mut todo = self.samples as usize;
        while todo > 0 {
            let draws = binomial.sample(ch, &self.limits, todo)?;
            todo -= draws.len();
            let large = draws.iter().filter(|&&alt| alt >= 10).count();
            let mut z = gaussian.next(ch, &self.limits, large)?.into_iter();
            for alt in draws {
                let sum = if alt < 10 {
                    (0..alt).map(|_| wheel.draw()).sum::<i32>()
                } else {
                    let normal = z
                        .next()
                        .ok_or_else(|| Fault::Internal("missing Gaussian draw".into()))?;
                    (f64::from(alt) * self.mean + normal * f64::from(alt).sqrt() * self.sd) as i32
                };
                let threshold =
                    10. * (f64::from(alt) * -logs[0] + f64::from(depth - alt) * -logs[1] + 6.2);
                called += i32::from(f64::from(sum) > threshold);
            }
        }
        binomial.release(ch)?;
        gaussian.release(ch)?;
        Ok(f64::from(called) / f64::from(self.samples))
    }
}
