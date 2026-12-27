// Adapted from Hipparchus 2.0 special.Erf (Apache-2.0).
use crate::{
    MathError,
    gamma::{regularizedGammaP, regularizedGammaQ},
};
const X_CRIT: f64 = 0.4769362762044697;
fn erf(x: f64) -> Result<f64, MathError> {
    if x.abs() > 40.0 {
        return Ok(if x > 0.0 { 1.0 } else { -1.0 });
    }
    let p = regularizedGammaP(x * x)?;
    Ok(if x < 0.0 { -p } else { p })
}
pub(crate) fn erfc(x: f64) -> Result<f64, MathError> {
    if x.abs() > 40.0 {
        return Ok(if x > 0.0 { 0.0 } else { 2.0 });
    }
    let q = regularizedGammaQ(x * x)?;
    Ok(if x < 0.0 { 2.0 - q } else { q })
}
pub(crate) fn erf_interval(x1: f64, x2: f64) -> Result<f64, MathError> {
    if x1 > x2 {
        return Ok(-erf_interval(x2, x1)?);
    }
    if x1 < -X_CRIT && x2 < 0.0 {
        return Ok(erfc(-x2)? - erfc(-x1)?);
    }
    if x2 > X_CRIT && x1 > 0.0 {
        return Ok(erfc(x1)? - erfc(x2)?);
    }
    Ok(erf(x2)? - erf(x1)?)
}
