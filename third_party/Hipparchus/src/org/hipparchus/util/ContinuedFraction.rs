// Adapted from Hipparchus 2.0 util.ContinuedFraction (Apache-2.0).
use crate::MathError;
/// Evaluate the Hipparchus coefficient functions in their original order.
pub fn evaluate(
    a: impl Fn(f64) -> f64,
    b: impl Fn(f64) -> f64,
    epsilon: f64,
    maxIterations: i32,
) -> Result<f64, MathError> {
    commons_math::special::fraction_with_precision(
        a(0.0),
        |i| {
            let n = f64::from(i);
            (a(n), b(n))
        },
        epsilon,
        maxIterations,
    )
}
