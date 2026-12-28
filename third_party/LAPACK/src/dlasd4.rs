//! DLASD4, Reference-LAPACK/lapack 6ec7f2bc4ecf. See LICENSE.txt.
use crate::{dgesdd::EPS, dlaed6::dlaed6, dlasd5::dlasd5};

const MAXIT: usize = 400;

/// Find the square root of the I-th eigenvalue after the rank-one update
/// diag(D)^2 + RHO * Z * Z'. I is one-based. As in DLASD4, D is strictly
/// increasing and nonnegative, Z has unit norm and RHO is positive.
///
/// Returns (SIGMA, INFO). INFO = 1 preserves the final iterate on failure
/// to converge. DELTA and WORK carry the shifted factors used by DLASD3.
pub fn dlasd4(
    i: usize,
    d: &[f64],
    z: &[f64],
    delta: &mut [f64],
    rho: f64,
    work: &mut [f64],
) -> Result<(f64, i32), &'static str> {
    let n = d.len();
    if i == 0 || i > n || n > i32::MAX as usize {
        return Err("DLASD4 requires 1 <= I <= N in the LAPACK integer range.");
    }
    if z.len() < n || delta.len() < n || work.len() < n {
        return Err("DLASD4 requires N entries in Z, DELTA and WORK.");
    }
    if n == 1 {
        let sigma = (d[0] * d[0] + rho * z[0] * z[0]).sqrt();
        delta[0] = 1.0;
        work[0] = 1.0;
        return Ok((sigma, 0));
    }
    if n == 2 {
        let sigma = dlasd5(
            i,
            d.first_chunk().unwrap(),
            z.first_chunk().unwrap(),
            delta.first_chunk_mut().unwrap(),
            rho,
            work.first_chunk_mut().unwrap(),
        );
        return Ok((sigma, 0));
    }
    let mut p = Poles {
        d,
        z: &z[..n],
        delta: &mut delta[..n],
        work: &mut work[..n],
        rhoinv: 1.0 / rho,
    };
    Ok(if i == n {
        p.largest(rho)
    } else {
        p.interior(i - 1)
    })
}

struct Poles<'a> {
    d: &'a [f64],
    z: &'a [f64],
    delta: &'a mut [f64],
    work: &'a mut [f64],
    rhoinv: f64,
}

struct Interval {
    i: usize,
    ii: usize,
    orgati: bool,
    delsq: f64,
}

struct Evaluation {
    psi: f64,
    dpsi: f64,
    phi: f64,
    dphi: f64,
    w: f64,
    dw: f64,
    erretm: f64,
}

#[inline]
fn square(x: f64) -> f64 {
    x * x
}

impl Poles<'_> {
    fn factors(&mut self, origin: f64, shift: f64) {
        for j in 0..self.d.len() {
            self.work[j] = self.d[j] + origin + shift;
            self.delta[j] = (self.d[j] - origin) - shift;
        }
    }

    // I = N. The first correction has distinct safeguards, including
    // a cap on the squared shift. Later steps can only halve that shift.
    fn largest(&mut self, rho: f64) -> (f64, i32) {
        let (d, z) = (self.d, self.z);
        let last = d.len() - 1;
        let ii = last - 1;
        let temp = rho / 2.0;
        let temp1 = temp / (d[last] + (d[last] * d[last] + temp).sqrt());
        self.factors(d[last], temp1);
        let mut psi = 0.0;
        for (j, &x) in z[..ii].iter().enumerate() {
            psi += x * x / (self.delta[j] * self.work[j]);
        }
        let c = self.rhoinv + psi;
        let w = c
            + z[ii] * z[ii] / (self.delta[ii] * self.work[ii])
            + z[last] * z[last] / (self.delta[last] * self.work[last]);
        let at_bound = if w <= 0.0 {
            let temp1 = (d[last] * d[last] + rho).sqrt();
            let temp = z[ii] * z[ii]
                / ((d[ii] + temp1) * (d[last] - d[ii] + rho / (d[last] + temp1)))
                + z[last] * z[last] / rho;
            c <= temp
        } else {
            false
        };
        let tau = if at_bound {
            rho
        } else {
            let delsq = (d[last] - d[ii]) * (d[last] + d[ii]);
            let a = -c * delsq + z[ii] * z[ii] + z[last] * z[last];
            let b = z[last] * z[last] * delsq;
            let root = (a * a + 4.0 * b * c).sqrt();
            let tau2 = if a < 0.0 {
                2.0 * b / (root - a)
            } else {
                (a + root) / (2.0 * c)
            };
            tau2 / (d[last] + (d[last] * d[last] + tau2).sqrt())
        };
        let mut sigma = d[last] + tau;
        self.factors(d[last], tau);
        for niter in 2..=MAXIT {
            let first = niter == 2;
            let mut psi = 0.0;
            let mut dpsi = 0.0;
            let mut erretm = 0.0;
            // The first evaluation uses DELTA * WORK. Later evaluations
            // interchange the two factors in every denominator.
            let (left, right) = if first {
                (&*self.delta, &*self.work)
            } else {
                (&*self.work, &*self.delta)
            };
            for (j, &x) in z[..last].iter().enumerate() {
                let temp = x / (left[j] * right[j]);
                psi += x * temp;
                dpsi += temp * temp;
                erretm += psi;
            }
            let temp = z[last] / (left[last] * right[last]);
            let phi = z[last] * temp;
            let dphi = temp * temp;
            erretm = 8.0 * (-phi - psi) + erretm.abs() - phi + self.rhoinv;
            let w = self.rhoinv + phi + psi;
            if w.abs() <= EPS * erretm {
                return (sigma, 0);
            }
            let dtnsq1 = self.work[ii] * self.delta[ii];
            let dtnsq = self.work[last] * self.delta[last];
            let mut c = w - dtnsq1 * dpsi - dtnsq * dphi;
            let (x, y) = if first {
                (dtnsq, dtnsq1)
            } else {
                (dtnsq1, dtnsq)
            };
            let product = x * y;
            let a = (dtnsq + dtnsq1) * w - product * (dpsi + dphi);
            let b = product * w;
            if first && c < 0.0 {
                c = c.abs();
            }
            let mut eta = if first && c == 0.0 {
                rho - sigma * sigma
            } else if a >= 0.0 {
                (a + (a * a - 4.0 * b * c).abs().sqrt()) / (2.0 * c)
            } else {
                2.0 * b / (a - (a * a - 4.0 * b * c).abs().sqrt())
            };
            if w * eta > 0.0 {
                eta = -w / (dpsi + dphi);
            }
            let temp = eta - dtnsq;
            if first {
                if temp > rho {
                    eta = rho + dtnsq;
                }
            } else if temp <= 0.0 {
                eta /= 2.0;
            }
            eta /= sigma + (eta + sigma * sigma).sqrt();
            sigma += eta;
            for j in 0..d.len() {
                self.delta[j] -= eta;
                self.work[j] += eta;
            }
        }
        (sigma, 1)
    }

    // For interior roots PSI accumulates from the left and PHI from the
    // right. The initial three-pole decision excludes the pole at II.
    fn evaluate(&self, interval: &Interval, swtch3: Option<&mut bool>) -> Evaluation {
        let ii = interval.ii;
        let mut psi = 0.0;
        let mut dpsi = 0.0;
        let mut erretm = 0.0;
        for j in 0..ii {
            let temp = self.z[j] / (self.work[j] * self.delta[j]);
            psi += self.z[j] * temp;
            dpsi += temp * temp;
            erretm += psi;
        }
        erretm = erretm.abs();
        let mut phi = 0.0;
        let mut dphi = 0.0;
        for j in (ii + 1..self.d.len()).rev() {
            let temp = self.z[j] / (self.work[j] * self.delta[j]);
            phi += self.z[j] * temp;
            dphi += temp * temp;
            erretm += phi;
        }
        let mut w = self.rhoinv + phi + psi;
        if let Some(use_three) = swtch3 {
            *use_three = ii != 0
                && ii + 1 != self.d.len()
                && if interval.orgati { w < 0.0 } else { w > 0.0 };
        }
        let temp = self.z[ii] / (self.work[ii] * self.delta[ii]);
        let dw = dpsi + dphi + temp * temp;
        let temp = self.z[ii] * temp;
        w += temp;
        erretm = 8.0 * (phi - psi) + erretm + 2.0 * self.rhoinv + 3.0 * temp.abs();
        Evaluation {
            psi,
            dpsi,
            phi,
            dphi,
            w,
            dw,
            erretm,
        }
    }

    fn two_poles(&self, interval: &Interval, e: &Evaluation, swtch: bool) -> f64 {
        let Interval {
            i,
            ii,
            orgati,
            delsq,
        } = *interval;
        let ip1 = i + 1;
        let dtipsq = self.work[ip1] * self.delta[ip1];
        let dtisq = self.work[i] * self.delta[i];
        let (mut dpsi, mut dphi) = (e.dpsi, e.dphi);
        let c = if swtch {
            let temp = self.z[ii] / (self.work[ii] * self.delta[ii]);
            if orgati {
                dpsi += temp * temp;
            } else {
                dphi += temp * temp;
            }
            e.w - dtisq * dpsi - dtipsq * dphi
        } else if orgati {
            e.w - dtipsq * e.dw + delsq * square(self.z[i] / dtisq)
        } else {
            e.w - dtisq * e.dw - delsq * square(self.z[ip1] / dtipsq)
        };
        let mut a = (dtipsq + dtisq) * e.w - dtipsq * dtisq * e.dw;
        let b = dtipsq * dtisq * e.w;
        if c == 0.0 {
            if a == 0.0 {
                a = if swtch {
                    dtisq * dtisq * dpsi + dtipsq * dtipsq * dphi
                } else if orgati {
                    square(self.z[i]) + dtipsq * dtipsq * (dpsi + dphi)
                } else {
                    square(self.z[ip1]) + dtisq * dtisq * (dpsi + dphi)
                };
            }
            b / a
        } else if a <= 0.0 {
            (a - (a * a - 4.0 * b * c).abs().sqrt()) / (2.0 * c)
        } else {
            2.0 * b / (a + (a * a - 4.0 * b * c).abs().sqrt())
        }
    }

    fn three_poles(
        &self,
        interval: &Interval,
        e: &Evaluation,
        swtch: bool,
        niter: usize,
    ) -> (f64, i32) {
        let (d, z) = (self.d, self.z);
        let ii = interval.ii;
        let (im, ip) = (ii - 1, ii + 1);
        let dtiim = self.work[im] * self.delta[im];
        let dtiip = self.work[ip] * self.delta[ip];
        let temp = self.rhoinv + e.psi + e.phi;
        let (c, first, last) = if swtch {
            (
                temp - dtiim * e.dpsi - dtiip * e.dphi,
                dtiim * dtiim * e.dpsi,
                dtiip * dtiip * e.dphi,
            )
        } else if interval.orgati {
            let temp1 = square(z[im] / dtiim);
            let c = temp - dtiip * (e.dpsi + e.dphi) - (d[im] - d[ip]) * (d[im] + d[ip]) * temp1;
            let last = if e.dpsi < temp1 {
                dtiip * dtiip * e.dphi
            } else {
                dtiip * dtiip * ((e.dpsi - temp1) + e.dphi)
            };
            (c, square(z[im]), last)
        } else {
            let temp1 = square(z[ip] / dtiip);
            let c = temp - dtiim * (e.dpsi + e.dphi) - (d[ip] - d[im]) * (d[im] + d[ip]) * temp1;
            let first = if e.dphi < temp1 {
                dtiim * dtiim * e.dpsi
            } else {
                dtiim * dtiim * (e.dpsi + (e.dphi - temp1))
            };
            (c, first, square(z[ip]))
        };
        let dd = [dtiim, self.delta[ii] * self.work[ii], dtiip];
        let zz = [first, square(z[ii]), last];
        dlaed6(niter, interval.orgati, c, &dd, &zz, e.w)
    }

    fn interior(&mut self, i: usize) -> (f64, i32) {
        let (d, z) = (self.d, self.z);
        let ip1 = i + 1;
        let delsq = (d[ip1] - d[i]) * (d[ip1] + d[i]);
        let delsq2 = delsq / 2.0;
        let sq2 = ((d[i] * d[i] + d[ip1] * d[ip1]) / 2.0).sqrt();
        let temp = delsq2 / (d[i] + sq2);
        self.factors(d[i], temp);
        let term = |j: usize| z[j] * z[j] / (self.work[j] * self.delta[j]);
        let mut psi = 0.0;
        for j in 0..i {
            psi += term(j);
        }
        let mut phi = 0.0;
        for j in (ip1 + 1..d.len()).rev() {
            phi += term(j);
        }
        let c = self.rhoinv + psi + phi;
        let w = c + term(i) + term(ip1);
        let orgati = w > 0.0;
        let mut geomavg = false;
        let (ii, mut sglb, mut sgub, mut tau) = if orgati {
            let a = c * delsq + z[i] * z[i] + z[ip1] * z[ip1];
            let b = z[i] * z[i] * delsq;
            let root = (a * a - 4.0 * b * c).abs().sqrt();
            let tau2 = if a > 0.0 {
                2.0 * b / (a + root)
            } else {
                (a - root) / (2.0 * c)
            };
            let mut tau = tau2 / (d[i] + (d[i] * d[i] + tau2).sqrt());
            let bound = EPS.sqrt();
            if d[i] <= bound * d[ip1] && z[i].abs() <= bound && d[i] > 0.0 {
                tau = (10.0 * d[i]).min(temp);
                geomavg = true;
            }
            (i, 0.0, temp, tau)
        } else {
            let sglb = -delsq2 / (d[ip1] + sq2);
            let a = c * delsq - z[i] * z[i] - z[ip1] * z[ip1];
            let b = z[ip1] * z[ip1] * delsq;
            let root = (a * a + 4.0 * b * c).abs().sqrt();
            let tau2 = if a < 0.0 {
                2.0 * b / (a - root)
            } else {
                -(a + root) / (2.0 * c)
            };
            let tau = tau2 / (d[ip1] + (d[ip1] * d[ip1] + tau2).abs().sqrt());
            (ip1, sglb, 0.0, tau)
        };
        let mut sigma = d[ii] + tau;
        self.factors(d[ii], tau);
        let interval = Interval {
            i,
            ii,
            orgati,
            delsq,
        };
        let mut swtch = false;
        let mut swtch3 = false;
        let mut e = self.evaluate(&interval, Some(&mut swtch3));
        for niter in 2..=MAXIT {
            if e.w.abs() <= EPS * e.erretm {
                return (sigma, 0);
            }
            if e.w <= 0.0 {
                sglb = sglb.max(tau);
            } else {
                sgub = sgub.min(tau);
            }
            let mut eta = if swtch3 {
                let (eta, info) = self.three_poles(&interval, &e, swtch, niter);
                if info == 0 {
                    eta
                } else {
                    // DLAED6 failure switches this and all subsequent
                    // iterations back to the two-pole interpolation.
                    swtch3 = false;
                    self.two_poles(&interval, &e, swtch)
                }
            } else {
                self.two_poles(&interval, &e, swtch)
            };
            if e.w * eta >= 0.0 {
                eta = -e.w / e.dw;
            }
            eta /= sigma + (sigma * sigma + eta).sqrt();
            let temp = tau + eta;
            if temp > sgub || temp < sglb {
                let bound = if e.w < 0.0 { sgub } else { sglb };
                eta = (bound - tau) / 2.0;
                if geomavg && (if e.w < 0.0 { tau > 0.0 } else { sglb > 0.0 }) {
                    eta = (bound * tau).sqrt() - tau;
                }
            }
            let prew = e.w;
            tau += eta;
            sigma += eta;
            for j in 0..d.len() {
                self.work[j] += eta;
                self.delta[j] -= eta;
            }
            e = self.evaluate(&interval, None);
            if niter == 2 {
                let signed = if orgati { -e.w } else { e.w };
                swtch = signed > prew.abs() / 10.0;
            } else if e.w * prew > 0.0 && e.w.abs() > prew.abs() / 10.0 {
                swtch = !swtch;
            }
        }
        (sigma, 1)
    }
}
