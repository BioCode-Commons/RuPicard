//! Port of `picard/fingerprint/HaplotypeProbabilities.java` (owner: U-FP).

//! Fingerprint likelihoods in AA, Aa, aa order. The order of operations
//! follows HaplotypeProbabilitiesUsingLogLikelihoods and picard.util.MathUtil.
use rupicard_boundary::{
    batch::Caps,
    channel::{Channel, Fault, Transport},
};
use rupicard_spi::functions::{self, Function};

pub(super) type Triple = [f64; 3];

#[derive(Clone, Copy)]
pub(super) enum Likelihood {
    Genotype(Triple),
    Log(Triple),
}

pub(super) struct Probabilities {
    pub likelihood: Triple,
    pub best: usize,
    pub lod: f64,
    pub evidence: bool,
}

pub(super) fn prior(maf: f64) -> Triple {
    let major = 1.0 - maf;
    [major * major, major * maf * 2.0, maf * maf]
}

fn max(row: Triple) -> f64 {
    row.into_iter().fold(f64::NEG_INFINITY, f64::max)
}

pub(super) fn sum(row: Triple) -> f64 {
    (0.0 + row[0] + row[1]) + row[2]
}

pub(super) fn multiply(a: Triple, b: Triple) -> Triple {
    std::array::from_fn(|i| a[i] * b[i])
}

fn normalize(values: Triple) -> Triple {
    const MAX: f64 = 0.9999999999999999;
    let total = sum(values);
    values.map(|p| (p / total).clamp((1.0 - MAX) / 2.0, MAX))
}

fn biggest_two(values: Triple, initial: f64) -> [f64; 2] {
    let mut best = [initial; 2];
    for x in values {
        if x > best[0] {
            best = [x, best[0]];
        } else if x > best[1] {
            best[1] = x;
        }
    }
    best
}

pub(super) fn log10<T: Transport>(
    ch: &mut Channel<T>,
    caps: &Caps,
    x: &[f64],
) -> Result<Vec<f64>, Fault> {
    functions::math(ch, caps, Function::Log10, x)
}

/// setLogLikelihoods. Each row must be independent of the others in
/// this batch. In particular, never combine successive base observations.
pub(super) fn set_logs<T: Transport>(
    ch: &mut Channel<T>,
    caps: &Caps,
    rows: &mut [Triple],
) -> Result<(), Fault> {
    for row in rows.iter_mut() {
        let largest = max(*row);
        *row = row.map(|x| x - largest);
    }
    let powers = functions::pow_of(ch, caps, 10.0, rows.as_flattened())?;
    let sums = powers
        .as_chunks::<3>()
        .0
        .iter()
        .map(|p| sum([p[0], p[1], p[2]]))
        .collect::<Vec<_>>();
    for (row, d) in rows.iter_mut().zip(log10(ch, caps, &sums)?) {
        *row = row.map(|x| x - d);
    }
    Ok(())
}

/// pNormalizeLogProbability uses the +300 shift *after* setLogLikelihoods.
/// GT-only calls instead use pNormalizeVector and log10 of the top two.
pub(super) fn evaluate<T: Transport>(
    ch: &mut Channel<T>,
    caps: &Caps,
    rows: &[(Likelihood, Triple)],
) -> Result<Vec<Probabilities>, Fault> {
    let priors = rows
        .iter()
        .filter_map(|&(ll, p)| matches!(ll, Likelihood::Log(_)).then_some(p))
        .collect::<Vec<_>>();
    let logs = log10(ch, caps, priors.as_flattened())?;
    let mut logs = logs.as_chunks::<3>().0.iter();
    let mut powers = Vec::new();
    let mut ratios = Vec::new();
    let mut result = Vec::new();
    for &(ll, p) in rows {
        let (likelihood, lod, evidence) = match ll {
            Likelihood::Genotype(values) => {
                let posterior = normalize(multiply(values, p));
                ratios.extend(biggest_two(posterior, 0.0));
                (values, 0.0, true)
            }
            Likelihood::Log(values) => {
                let lp = logs
                    .next()
                    .ok_or_else(|| Fault::Internal("short prior batch".into()))?;
                let shifted = std::array::from_fn(|i| values[i] + lp[i]);
                for row in [values, shifted] {
                    let bump = 300.0 - max(row);
                    powers.extend(row.map(|x| x + bump));
                }
                let [best, second] = biggest_two(shifted, -f64::MAX);
                ([0.0; 3], best - second, values.iter().any(|&v| v != 0.0))
            }
        };
        result.push(Probabilities {
            likelihood,
            lod,
            evidence,
            best: 0,
        });
    }
    let probabilities = functions::pow_of(ch, caps, 10.0, &powers)?;
    let mut probabilities = probabilities.as_chunks::<6>().0.iter();
    let scores = log10(ch, caps, &ratios)?;
    let mut scores = scores.as_chunks::<2>().0.iter();
    for (&(ll, p), result) in rows.iter().zip(&mut result) {
        let [a, b, c] = match ll {
            Likelihood::Log(_) => {
                let x = probabilities
                    .next()
                    .ok_or_else(|| Fault::Internal("short likelihood batch".into()))?;
                result.likelihood = normalize([x[0], x[1], x[2]]);
                normalize([x[3], x[4], x[5]])
            }
            Likelihood::Genotype(values) => {
                let x = scores
                    .next()
                    .ok_or_else(|| Fault::Internal("short LOD batch".into()))?;
                result.lod = x[0] - x[1];
                normalize(multiply(values, p))
            }
        };
        result.best = if a > b && a > c {
            0
        } else if b > c {
            1
        } else {
            2
        };
    }
    Ok(result)
}
