// Adapted from Hipparchus 2.0 special.Gamma (Apache-2.0).
// Only the a = 1/2 branch and tolerances supplied by Erf are needed here.
use crate::{MathError, fraction};
use commons_math::special::{fast_exp_35, fast_log_35, log_gamma};
const SHAPE: f64 = 0.5;
const EPSILON: f64 = 1.0e-15;
const LIMIT: i32 = 10_000;
fn factor(x: f64) -> f64 {
    fast_exp_35(-x + SHAPE * fast_log_35(x) - log_gamma(SHAPE))
}
pub(crate) fn regularizedGammaP(x: f64) -> Result<f64, MathError> {
    if x.is_nan() || x < 0.0 {
        return Ok(f64::NAN);
    }
    if x == 0.0 {
        return Ok(0.0);
    }
    if x >= SHAPE + 1.0 {
        return Ok(1.0 - regularizedGammaQ(x)?);
    }
    let mut n = 0;
    let mut term = 1.0 / SHAPE;
    let mut sum = term;
    while (term / sum).abs() > EPSILON && n < LIMIT && sum < f64::INFINITY {
        n += 1;
        term *= x / (SHAPE + f64::from(n));
        sum += term;
    }
    if n >= LIMIT {
        return Err(MathError::NoConvergence);
    }
    Ok(if sum.is_infinite() {
        1.0
    } else {
        factor(x) * sum
    })
}
pub(crate) fn regularizedGammaQ(x: f64) -> Result<f64, MathError> {
    if x.is_nan() || x < 0.0 {
        return Ok(f64::NAN);
    }
    if x == 0.0 {
        return Ok(1.0);
    }
    if x < SHAPE + 1.0 {
        return Ok(1.0 - regularizedGammaP(x)?);
    }
    let continued = fraction::evaluate(
        |n| 2.0 * n + 1.0 - SHAPE + x,
        |n| n * (SHAPE - n),
        EPSILON,
        LIMIT,
    )?;
    Ok(factor(x) * (1.0 / continued))
}
