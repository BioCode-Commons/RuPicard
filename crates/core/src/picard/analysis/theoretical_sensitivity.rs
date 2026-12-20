//! Port of `picard/analysis/TheoreticalSensitivity.java` (owner: U-THEO).

//! The two simulations have different depth limits and different PRNG
//! lifetimes. In particular the last draw of every cumulative sample is
//! discarded but still advances the next sample's wheel.
use rupicard_boundary::batch::Caps;
use rupicard_boundary::channel::{Channel, Fault, Transport};
use rupicard_boundary::value::Value;
use rupicard_boundary::wire::JavaString;
use rupicard_jdk::java::util::random::Random;
use rupicard_spi::functions::{self, Binomial, Function, Gaussians};
use rupicard_spi::runtime::{self, Level};

use crate::picard::picard_exception::picard_exception;
use crate::picard::util::math_util;

const CLASS: &str = "picard.analysis.TheoreticalSensitivity";
const SEED: i64 = 51;
pub(crate) const LOG_ODDS: f64 = 6.2;

/// The target collector materializes zero bins, including the unused
/// trailing qualities. Their presence affects the random sequence.
fn normalized(counts: &[i64]) -> Vec<f64> {
    let total = counts.iter().fold(0., |a, &n| a + n as f64);
    counts.iter().map(|&n| n as f64 / total).collect()
}

struct RouletteWheel {
    probability: Vec<f64>,
    random: Random,
}

impl RouletteWheel {
    fn new<T: Transport>(ch: &mut Channel<T>, weights: &[f64]) -> Result<Self, Fault> {
        let max = math_util::max(weights).map_err(|e| Fault::Internal(format!("{e:?}")))?;
        if max == 0. {
            return Err(picard_exception(
                ch,
                &JavaString::of("Quality score distribution is empty."),
            ));
        }
        Ok(Self {
            probability: weights.iter().map(|w| w / max).collect(),
            random: Random::new(SEED),
        })
    }

    fn draw(&mut self) -> i32 {
        for _ in 0..600 {
            let n = (self.probability.len() as f64 * self.random.nextDouble()) as usize;
            if self.random.nextDouble() < self.probability[n] {
                return n as i32;
            }
        }
        0
    }
}

fn log<T: Transport>(ch: &mut Channel<T>, msg: &str) -> Result<(), Fault> {
    runtime::log(ch, CLASS, Level::Info, None, &[Value::str(msg)])
}

pub(crate) fn het_snp_sensitivity<T: Transport>(
    ch: &mut Channel<T>,
    caps: &Caps,
    depths: &[i64],
    qualities: &[i64],
    sample_size: usize,
    log_odds: f64,
) -> Result<f64, Fault> {
    let distribution = normalized(depths);
    let n = distribution.len().min(1001);
    log(ch, "Creating Roulette Wheel")?;
    let mut wheel = RouletteWheel::new(ch, &normalized(qualities))?;
    log(ch, "Calculating quality sums from quality sampler")?;
    let mut sums = vec![Vec::with_capacity(sample_size); n];
    // All weights are NaN for an empty histogram. Every draw then fails
    // all 600 comparisons and returns zero. This wheel has no later user.
    let empty = qualities.iter().all(|&x| x == 0);
    for iteration in 0..sample_size {
        let mut sum = 0;
        for row in &mut sums {
            row.push(sum);
            if !empty {
                sum += wheel.draw();
            }
        }
        if iteration % 1000 == 0 {
            let msg = runtime::format(
                ch,
                "%d sampling iterations completed",
                &[Value::Int(iteration as i32)],
            )?;
            runtime::log(ch, CLASS, Level::Info, None, &[Value::Str(msg)])?;
        }
    }
    let log_two = functions::math(ch, caps, Function::Log10, &[2.])?[0];
    log(ch, "Calculating theoretical het sensitivity")?;
    for row in &mut sums {
        row.sort_unstable();
    }
    let exponents: Vec<_> = (0..n).map(|i| i as f64).collect();
    let edges = functions::pow_of(ch, caps, 0.5, &exponents)?;
    // Visit depths and alternate depths in Picard's summation order.
    // Only the previous binomial row is needed for the next recurrence.
    let mut alt = vec![0.; n];
    let mut result = 0.;
    for depth in 0..n {
        let threshold = 10. * (depth as f64 * log_two + log_odds);
        for m in (1..depth).rev() {
            alt[m] = (depth as f64 * 0.5 / m as f64) * alt[m - 1];
        }
        alt[0] = edges[depth];
        alt[depth] = edges[depth];
        for m in 0..=depth {
            let below = sums[m].partition_point(|&x| threshold > f64::from(x));
            let above = if below == sample_size {
                0.
            } else {
                (sample_size - below) as f64 / sample_size as f64
            };
            result += distribution[depth] * alt[m] * above;
        }
    }
    Ok(result)
}

struct QualityDistribution {
    weights: Vec<f64>,
    mean: f64,
    deviation: f64,
}

impl QualityDistribution {
    fn new<T: Transport>(ch: &mut Channel<T>, caps: &Caps, counts: &[i64]) -> Result<Self, Fault> {
        let mut weights = normalized(counts);
        while weights.last() == Some(&0.) {
            weights.pop();
        }
        let mut total = 0.;
        let mut product = 0.;
        for (i, &count) in counts.iter().enumerate() {
            total += count as f64;
            product += i as f64 * count as f64;
        }
        let mean = product / total;
        let deltas: Vec<_> = (0..counts.len()).map(|i| i as f64 - mean).collect();
        let squares = functions::pow_to(ch, caps, &deltas, 2.)?;
        let variance = counts
            .iter()
            .zip(squares)
            .fold(0., |s, (&n, d)| s + n as f64 * d)
            / (total - 1.);
        Ok(Self {
            weights,
            mean,
            deviation: variance.sqrt(),
        })
    }

    fn at_depth<T: Transport>(
        &self,
        ch: &mut Channel<T>,
        caps: &Caps,
        depth: i32,
        samples: usize,
        fraction: f64,
        logs: &[f64],
    ) -> Result<f64, Fault> {
        let mut wheel = RouletteWheel::new(ch, &self.weights)?;
        let mut generator = Gaussians::new(SEED);
        let mut binomial = Binomial::new(SEED, depth, fraction);
        let mut called = 0;
        let mut left = samples;
        while left > 0 {
            let trials = binomial.sample(ch, caps, left)?;
            left -= trials.len();
            let large = trials.iter().filter(|&&m| m >= 10).count();
            let normals = generator.next(ch, caps, large)?;
            let mut normal = normals.into_iter();
            for m in trials {
                let sum = if m < 10 {
                    (0..m).map(|_| wheel.draw()).sum::<i32>()
                } else {
                    let z = normal
                        .next()
                        .ok_or_else(|| Fault::Internal("missing Gaussian draw".into()))?;
                    (f64::from(m) * self.mean + z * f64::from(m).sqrt() * self.deviation) as i32
                };
                let threshold =
                    10. * (f64::from(m) * -logs[0] + f64::from(depth - m) * -logs[1] + LOG_ODDS);
                called += usize::from(f64::from(sum) > threshold);
            }
        }
        binomial.release(ch)?;
        generator.release(ch)?;
        Ok(called as f64 / samples as f64)
    }
}

pub(crate) fn calculate_sensitivities<T: Transport>(
    ch: &mut Channel<T>,
    caps: &Caps,
    depths: &[i64],
    qualities: &[i64],
    samples: usize,
    fractions: &[f64],
) -> Result<Vec<(f64, i32)>, Fault> {
    let quality = QualityDistribution::new(ch, caps, qualities)?;
    let depth = normalized(depths);
    let mut results = Vec::new();
    for &fraction in fractions {
        let logs = functions::math(ch, caps, Function::Log10, &[fraction, 1. - fraction])?;
        let mut current = 0;
        let mut sensitivity = 0.;
        let mut right = 0.;
        while current < depth.len() {
            let mut delta = 0.;
            while current < depth.len() && (delta == 0. || (delta < 0.01 && depth[current] < 0.005))
            {
                delta += depth[current];
                current += 1;
            }
            let left = right;
            right = quality.at_depth(ch, caps, current as i32, samples, fraction, &logs)?;
            sensitivity += delta * (left + right) / 2.;
        }
        results.push(sensitivity);
    }
    let errors: Vec<_> = results.iter().map(|&x| 1. - x).collect();
    let scores = functions::phred_scores(ch, caps, &errors)?;
    Ok(results.into_iter().zip(scores).collect())
}
