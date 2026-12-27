// Adapted from Hipparchus 2.0 util.ContinuedFraction (Apache-2.0).
use crate::MathError;
fn guarded(v: f64) -> f64 {
    if v.abs() <= 1.0e-50 { 1.0e-50 } else { v }
}
pub(crate) fn evaluate(
    a: impl Fn(f64) -> f64,
    b: impl Fn(f64) -> f64,
    epsilon: f64,
    maxIterations: i32,
) -> Result<f64, MathError> {
    let mut h = guarded(a(0.0));
    let mut d = 0.0;
    let mut c = h;
    for i in 1..maxIterations {
        let n = f64::from(i);
        let (an, bn) = (a(n), b(n));
        let next_d = guarded(an + bn * d);
        c = guarded(an + bn / c);
        d = 1.0 / next_d;
        let step = c * d;
        h *= step;
        if !h.is_finite() {
            return Err(MathError::NonFinite);
        }
        if (step - 1.0).abs() < epsilon {
            return Ok(h);
        }
    }
    Err(MathError::NoConvergence)
}
