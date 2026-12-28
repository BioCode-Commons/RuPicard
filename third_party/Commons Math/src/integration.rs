// Adapted in Rust from Apache Commons Math 3.6.1. See LICENSE.txt and NOTICE.txt.
//! Ordinary-precision Legendre rules used by GATK IntegrationUtils.
//! High-precision Legendre, Hermite, and the other quadrature families are separate.
use std::fmt;
use std::sync::{Arc, Mutex};

#[derive(Debug, Clone, Copy, PartialEq)]
pub enum GaussError {
    NotStrictlyPositive(i32),
    NonMonotonicSequence {
        index: usize,
        previous: f64,
        current: f64,
    },
}

// Commons Math formats numbers in the English diagnostic with at most three
// fractional digits. Keep the original f64s on the error for callers.
fn number(value: f64) -> String {
    if value.is_infinite() {
        return if value.is_sign_negative() {
            "-∞"
        } else {
            "∞"
        }
        .into();
    }
    let text = format!("{:.3}", value.abs());
    let (integer, fraction) = text.split_once('.').unwrap_or((&text, ""));
    let mut out = String::new();
    if value.is_sign_negative() {
        out.push('-');
    }
    for (i, ch) in integer.char_indices() {
        if i != 0 && (integer.len() - i).is_multiple_of(3) {
            out.push(',');
        }
        out.push(ch);
    }
    let fraction = fraction.trim_end_matches('0');
    if !fraction.is_empty() {
        out.push('.');
        out.push_str(fraction);
    }
    out
}

impl fmt::Display for GaussError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str("org.apache.commons.math3.exception.")?;
        match *self {
            Self::NotStrictlyPositive(n) => write!(
                f,
                "NotStrictlyPositiveException: number of points ({})",
                number(f64::from(n))
            ),
            Self::NonMonotonicSequence {
                index,
                previous,
                current,
            } => write!(
                f,
                "NonMonotonicSequenceException: points {} and {} are not strictly increasing ({} >= {})",
                number((index - 1) as f64),
                number(index as f64),
                number(previous),
                number(current)
            ),
        }
    }
}

impl std::error::Error for GaussError {}

#[derive(Debug)]
pub struct GaussIntegrator {
    points: Vec<f64>,
    weights: Vec<f64>,
}

impl GaussIntegrator {
    pub fn points(&self) -> &[f64] {
        &self.points
    }

    pub fn weights(&self) -> &[f64] {
        &self.weights
    }
}

#[derive(Default, Debug)]
pub struct GaussIntegratorFactory {
    // Entry i is the unscaled (i + 1)-point rule. Published rules are immutable.
    rules: Mutex<Vec<Arc<GaussIntegrator>>>,
}

impl GaussIntegratorFactory {
    pub const fn new() -> Self {
        Self {
            rules: Mutex::new(Vec::new()),
        }
    }

    fn get_rule(&self, count: i32) -> Result<Arc<GaussIntegrator>, GaussError> {
        if count <= 0 {
            return Err(GaussError::NotStrictlyPositive(count));
        }
        let count = count as usize;
        let mut rules = self.rules.lock().unwrap_or_else(|e| e.into_inner());
        while rules.len() < count {
            let next = match rules.last() {
                Some(previous) => compute_rule(&previous.points),
                None => GaussIntegrator {
                    points: vec![0.0],
                    weights: vec![2.0],
                },
            };
            rules.push(Arc::new(next));
        }
        Ok(Arc::clone(&rules[count - 1]))
    }

    /// GaussIntegratorFactory.legendre(count, lower, upper).
    pub fn legendre(
        &self,
        count: i32,
        lower: f64,
        upper: f64,
    ) -> Result<GaussIntegrator, GaussError> {
        let rule = self.get_rule(count)?;
        let scale = (upper - lower) / 2.0;
        let shift = lower + scale;
        let mut points = Vec::with_capacity(rule.points.len());
        let mut weights = Vec::with_capacity(rule.weights.len());
        for (&p, &w) in rule.points.iter().zip(&rule.weights) {
            let x = p * scale + shift;
            // GaussIntegrator checks the transformed points, not the bounds.
            if let Some(&previous) = points.last() {
                if x <= previous {
                    return Err(GaussError::NonMonotonicSequence {
                        index: points.len(),
                        previous,
                        current: x,
                    });
                }
            }
            points.push(x);
            weights.push(w * scale);
        }
        Ok(GaussIntegrator { points, weights })
    }
}

// Returns P_(n-1)(x) and P_n(x) in LegendreRuleFactory's operation order.
fn legendre_pair(n: usize, x: f64) -> (f64, f64) {
    let (mut previous, mut current) = (1.0, x);
    for j in 1..n {
        let next = ((2 * j + 1) as f64 * x * current - j as f64 * previous) / (j + 1) as f64;
        previous = current;
        current = next;
    }
    (previous, current)
}

fn compute_rule(previous: &[f64]) -> GaussIntegrator {
    let n = previous.len() + 1;
    let half = n / 2;
    let mut points = vec![0.0; n];
    let mut weights = vec![0.0; n];
    for i in 0..half {
        let mut a = if i == 0 { -1.0 } else { previous[i - 1] };
        let mut b = if half == 1 { 1.0 } else { previous[i] };
        let mut pa = legendre_pair(n, a).1;
        // Only the left endpoint's polynomial enters the bisection test.
        let (c, pc_previous, pc) = loop {
            let c = 0.5 * (a + b);
            let (pc_previous, pc) = legendre_pair(n, c);
            // c is in [-1, 1]. The positive neighbor gap equals Math.ulp(c).
            if b - a <= c.abs().next_up() - c.abs() {
                break (c, pc_previous, pc);
            }
            if pa * pc <= 0.0 {
                b = c;
            } else {
                a = c;
                pa = pc;
            }
        };
        let d = n as f64 * (pc_previous - c * pc);
        let weight = 2.0 * (1.0 - c * c) / (d * d);
        points[i] = c;
        points[n - 1 - i] = -c;
        weights[i] = weight;
        weights[n - 1 - i] = weight;
    }
    if n % 2 == 1 {
        let mut p = 1.0;
        for j in (1..n).step_by(2) {
            p = -(j as f64) * p / (j + 1) as f64;
        }
        let d = n as f64 * p;
        weights[half] = 2.0 / (d * d);
    }
    GaussIntegrator { points, weights }
}
