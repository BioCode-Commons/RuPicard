// Adapted in Rust from Apache Commons Math 3.6.1. See LICENSE.txt and NOTICE.txt.
//! Univariate maximization with BrentOptimizer's default convergence criterion.

#[derive(Clone, Copy, Debug)]
pub struct UnivariatePointValuePair {
    pub point: f64,
    pub value: f64,
}

#[derive(Debug)]
pub enum BrentError<E> {
    Tolerance,
    Interval,
    Guess,
    TooManyEvaluations,
    Objective(E),
}

fn equal(x: f64, y: f64) -> bool {
    // Precision.equals with its default one-ULP tolerance.
    if x.is_nan() || y.is_nan() {
        return false;
    }
    if x.is_sign_negative() == y.is_sign_negative() {
        x.to_bits().abs_diff(y.to_bits()) <= 1
    } else {
        x.abs().to_bits() + y.abs().to_bits() <= 1
    }
}

fn best(a: UnivariatePointValuePair, b: UnivariatePointValuePair) -> UnivariatePointValuePair {
    if a.value >= b.value { a } else { b }
}

/// Maximization with a bounded number of objective calls. The current
/// bracket can move on ties, while the best observed point remains the first.
pub fn maximize<E>(
    mut objective: impl FnMut(f64) -> Result<f64, E>,
    mut a: f64,
    mut b: f64,
    mut x: f64,
    relative_threshold: f64,
    absolute_threshold: f64,
    max_evaluations: usize,
) -> Result<UnivariatePointValuePair, BrentError<E>> {
    if relative_threshold < 2.0 * f64::EPSILON || absolute_threshold <= 0.0 {
        return Err(BrentError::Tolerance);
    }
    if a >= b {
        return Err(BrentError::Interval);
    }
    if x < a || x > b {
        return Err(BrentError::Guess);
    }
    let mut remaining = max_evaluations;
    let mut evaluate = |p| {
        remaining = remaining
            .checked_sub(1)
            .ok_or(BrentError::TooManyEvaluations)?;
        objective(p).map_err(BrentError::Objective)
    };
    let golden_section = 0.5 * (3.0 - 5.0_f64.sqrt());
    let (mut w, mut v) = (x, x);
    let (mut d, mut e) = (0.0_f64, 0.0_f64);
    let mut fx = -evaluate(x)?;
    let (mut fw, mut fv) = (fx, fx);
    let mut current = UnivariatePointValuePair {
        point: x,
        value: -fx,
    };
    let mut previous = current;
    let mut optimum = current;
    loop {
        let midpoint = 0.5 * (a + b);
        let tol = relative_threshold * x.abs() + absolute_threshold;
        if (x - midpoint).abs() <= 2.0 * tol - 0.5 * (b - a) {
            return Ok(best(optimum, best(previous, current)));
        }
        let mut parabolic = false;
        if e.abs() > tol {
            let r = (x - w) * (fx - fv);
            let mut q = (x - v) * (fx - fw);
            let mut p = (x - v) * q - (x - w) * r;
            q = 2.0 * (q - r);
            if q > 0.0 {
                p = -p;
            } else {
                q = -q;
            }
            let last = e;
            e = d;
            if p > q * (a - x) && p < q * (b - x) && p.abs() < (0.5 * q * last).abs() {
                d = p / q;
                let trial = x + d;
                if trial - a < 2.0 * tol || b - trial < 2.0 * tol {
                    d = if x <= midpoint { tol } else { -tol };
                }
                parabolic = true;
            }
        }
        if !parabolic {
            e = if x < midpoint { b - x } else { a - x };
            d = golden_section * e;
        }
        let u = if d.abs() < tol {
            if d >= 0.0 { x + tol } else { x - tol }
        } else {
            x + d
        };
        let fu = -evaluate(u)?;
        previous = current;
        current = UnivariatePointValuePair {
            point: u,
            value: -fu,
        };
        optimum = best(optimum, best(previous, current));
        if fu <= fx {
            if u < x {
                b = x;
            } else {
                a = x;
            }
            (v, fv) = (w, fw);
            (w, fw) = (x, fx);
            (x, fx) = (u, fu);
        } else {
            if u < x {
                a = u;
            } else {
                b = u;
            }
            if fu <= fw || equal(w, x) {
                (v, fv) = (w, fw);
                (w, fw) = (u, fu);
            } else if fu <= fv || equal(v, x) || equal(v, w) {
                (v, fv) = (u, fu);
            }
        }
    }
}
