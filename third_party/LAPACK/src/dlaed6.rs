//! DLAED6, Reference-LAPACK/lapack 6ec7f2bc4ecf. See LICENSE.txt.
use crate::dgesdd::EPS;

// For binary64, INT(LOG(SafMin) / LOG(Base) / 3) truncates -1022/3
// towards zero. Both scale factors and their inverses are exact.
const SMALL1: f64 = f64::from_bits((1023_u64 - 340) << 52);
const SMALL2: f64 = SMALL1 * SMALL1;
const SMINV1: f64 = 1.0 / SMALL1;
const SMINV2: f64 = SMINV1 * SMINV1;

fn quadratic_step(a: f64, b: f64, c: f64) -> f64 {
    let temp = a.abs().max(b.abs()).max(c.abs());
    let a = a / temp;
    let b = b / temp;
    let c = c / temp;
    if c == 0.0 {
        b / a
    } else if a <= 0.0 {
        (a - (a * a - 4.0 * b * c).abs().sqrt()) / (2.0 * c)
    } else {
        2.0 * b / (a + (a * a - 4.0 * b * c).abs().sqrt())
    }
}

/// Solve the three-pole secular equation using the Gragg-Thornton-Warner
/// iteration. ORGATI selects the second interval between adjacent poles.
/// Returns (TAU, INFO), retaining the last iterate when INFO = 1 so the
/// caller can handle nonconvergence as in LAPACK.
pub fn dlaed6(
    kniter: usize,
    orgati: bool,
    rho: f64,
    d: &[f64; 3],
    z: &[f64; 3],
    finit: f64,
) -> (f64, i32) {
    let left = usize::from(orgati);
    let right = left + 1;
    let mut lbd = d[left];
    let mut ubd = d[right];
    if finit < 0.0 {
        lbd = 0.0;
    } else {
        ubd = 0.0;
    }
    let mut tau = 0.0;
    if kniter == 2 {
        let c = if orgati {
            let temp = (d[2] - d[1]) / 2.0;
            rho + z[0] / ((d[0] - d[1]) - temp)
        } else {
            let temp = (d[0] - d[1]) / 2.0;
            rho + z[2] / ((d[2] - d[1]) - temp)
        };
        let a = c * (d[left] + d[right]) + z[left] + z[right];
        let b = c * d[left] * d[right] + z[left] * d[right] + z[right] * d[left];
        tau = quadratic_step(a, b, c);
        if tau < lbd || tau > ubd {
            tau = (lbd + ubd) / 2.0;
        }
        if d.contains(&tau) {
            tau = 0.0;
        } else {
            let temp = finit
                + tau * z[0] / (d[0] * (d[0] - tau))
                + tau * z[1] / (d[1] * (d[1] - tau))
                + tau * z[2] / (d[2] * (d[2] - tau));
            if temp <= 0.0 {
                lbd = tau;
            } else {
                ubd = tau;
            }
            if finit.abs() <= temp.abs() {
                tau = 0.0;
            }
        }
    }

    let temp = (d[left] - tau).abs().min((d[right] - tau).abs());
    let (dscale, zscale, inverse) = if temp <= SMALL1 {
        let (factor, inverse) = if temp <= SMALL2 {
            (SMINV2, SMALL2)
        } else {
            (SMINV1, SMALL1)
        };
        let dscale = d.map(|x| x * factor);
        let zscale = z.map(|x| x * factor);
        tau *= factor;
        lbd *= factor;
        ubd *= factor;
        (dscale, zscale, Some(inverse))
    } else {
        (*d, *z, None)
    };

    let mut fc = 0.0;
    let mut df = 0.0;
    let mut ddf = 0.0;
    for i in 0..3 {
        let temp = 1.0 / (dscale[i] - tau);
        let temp1 = zscale[i] * temp;
        let temp2 = temp1 * temp;
        let temp3 = temp2 * temp;
        fc += temp1 / dscale[i];
        df += temp2;
        ddf += temp3;
    }
    let mut f = finit + tau * fc;
    let mut info = 0;
    if f != 0.0 {
        if f <= 0.0 {
            lbd = tau;
        } else {
            ubd = tau;
        }
        info = 1;
        'iterate: for _ in 2..=40 {
            let temp1 = dscale[left] - tau;
            let temp2 = dscale[right] - tau;
            let a = (temp1 + temp2) * f - temp1 * temp2 * df;
            let b = temp1 * temp2 * f;
            let c = f - (temp1 + temp2) * df + temp1 * temp2 * ddf;
            let mut eta = quadratic_step(a, b, c);
            if f * eta >= 0.0 {
                eta = -f / df;
            }
            tau += eta;
            if tau < lbd || tau > ubd {
                tau = (lbd + ubd) / 2.0;
            }
            fc = 0.0;
            let mut erretm = 0.0;
            df = 0.0;
            ddf = 0.0;
            for i in 0..3 {
                let gap = dscale[i] - tau;
                if gap == 0.0 {
                    info = 0;
                    break 'iterate;
                }
                let temp = 1.0 / gap;
                let temp1 = zscale[i] * temp;
                let temp2 = temp1 * temp;
                let temp3 = temp2 * temp;
                let temp4 = temp1 / dscale[i];
                fc += temp4;
                erretm += temp4.abs();
                df += temp2;
                ddf += temp3;
            }
            f = finit + tau * fc;
            erretm = 8.0 * (finit.abs() + tau.abs() * erretm) + tau.abs() * df;
            if f.abs() <= 4.0 * EPS * erretm || ubd - lbd <= 4.0 * EPS * tau.abs() {
                info = 0;
                break;
            }
            if f <= 0.0 {
                lbd = tau;
            } else {
                ubd = tau;
            }
        }
    }
    if let Some(factor) = inverse {
        tau *= factor;
    }
    (tau, info)
}
