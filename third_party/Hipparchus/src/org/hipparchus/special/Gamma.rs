// Adapted from Hipparchus 2.0 special.Gamma (Apache-2.0).
// Only the a = 1/2 branch and tolerances supplied by Erf are needed here.
use crate::MathError;
use commons_math::special::regularized_gamma_half_35;

pub(crate) fn regularizedGammaP(x: f64) -> Result<f64, MathError> {
    regularized_gamma_half_35(x, false)
}

pub(crate) fn regularizedGammaQ(x: f64) -> Result<f64, MathError> {
    regularized_gamma_half_35(x, true)
}
