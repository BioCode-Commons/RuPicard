//! DLASCL, Reference-LAPACK/lapack 6ec7f2bc4ecf. See LICENSE.txt.

/// Scale a contiguous column (TYPE='G') using the safe intermediate
/// multipliers from DLASCL. Apply each multiplier in a separate pass.
pub(super) fn dlascl(mut from: f64, mut to: f64, a: &mut [f64]) -> Result<(), &'static str> {
    if from == 0.0 || from.is_nan() {
        return Err("DLASCL requires a nonzero, non-NaN CFROM.");
    }
    if to.is_nan() {
        return Err("DLASCL requires a non-NaN CTO.");
    }
    const SMALL: f64 = f64::MIN_POSITIVE;
    const BIG: f64 = 1.0 / SMALL;
    loop {
        let from1 = from * SMALL;
        let (mul, done) = if from1 == from {
            (to / from, true)
        } else {
            let to1 = to / BIG;
            if to1 == to {
                (to, true)
            } else if from1.abs() > to.abs() && to != 0.0 {
                from = from1;
                (SMALL, false)
            } else if to1.abs() > from.abs() {
                to = to1;
                (BIG, false)
            } else {
                let factor = to / from;
                if factor == 1.0 {
                    return Ok(());
                }
                (factor, true)
            }
        };
        for x in &mut *a {
            *x *= mul;
        }
        if done {
            return Ok(());
        }
    }
}
