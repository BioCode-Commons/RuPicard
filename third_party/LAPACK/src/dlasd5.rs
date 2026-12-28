//! DLASD5, Reference-LAPACK/lapack 6ec7f2bc4ecf. See LICENSE.txt.

/// Return the updated singular value at one-based index I (1 or 2).
/// DLASD4 supplies 0 <= D(1) < D(2), a unit vector Z and positive RHO.
/// Form DELTA and WORK from the shift, before rounding it into the root.
pub fn dlasd5(
    i: usize,
    d: &[f64; 2],
    z: &[f64; 2],
    delta: &mut [f64; 2],
    rho: f64,
    work: &mut [f64; 2],
) -> f64 {
    let del = d[1] - d[0];
    let delsq = del * (d[1] + d[0]);
    if i == 1 {
        let w = 1.0
            + 4.0 * rho * (z[1] * z[1] / (d[0] + 3.0 * d[1]) - z[0] * z[0] / (3.0 * d[0] + d[1]))
                / del;
        if w > 0.0 {
            let b = delsq + rho * (z[0] * z[0] + z[1] * z[1]);
            let c = rho * z[0] * z[0] * delsq;
            let tau = 2.0 * c / (b + (b * b - 4.0 * c).abs().sqrt());
            let tau = tau / (d[0] + (d[0] * d[0] + tau).sqrt());
            let dsigma = d[0] + tau;
            *delta = [-tau, del - tau];
            *work = [2.0 * d[0] + tau, dsigma + d[1]];
            return dsigma;
        }
    }

    // For the other first-root branch and for the second root, the
    // shift is relative to D(2)^2. Its sign selects the stable formula.
    let b = -delsq + rho * (z[0] * z[0] + z[1] * z[1]);
    let c = rho * z[1] * z[1] * delsq;
    let disc = (b * b + 4.0 * c).sqrt();
    let tau = if i == 1 {
        let shift = if b > 0.0 {
            -2.0 * c / (b + disc)
        } else {
            (b - disc) / 2.0
        };
        shift / (d[1] + (d[1] * d[1] + shift).abs().sqrt())
    } else {
        let shift = if b > 0.0 {
            (b + disc) / 2.0
        } else {
            2.0 * c / (-b + disc)
        };
        shift / (d[1] + (d[1] * d[1] + shift).sqrt())
    };
    let dsigma = d[1] + tau;
    *delta = [-(del + tau), -tau];
    *work = [d[0] + tau + d[1], 2.0 * d[1] + tau];
    dsigma
}
