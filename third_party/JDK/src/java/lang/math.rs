// Imported from BioCode-Commons/RuGATK 5ad05b3 staging/j1; relicensed MIT by the owner for RuPicard.
//! `java.lang.Math`: the exactly specified members that a Phase 1a J1 mapping row maps here
//! (B4J fix round, M3/M4): `abs(double)`, `abs(int)`, `ceil`, `floor`, `max` and `min` over
//! `double`, `int` and `long`, `round(double)` and `sqrt`.
//!
//! Overloads carry the Rust type of their arguments as a suffix (`abs_i32`, `abs_f64`, ...).
//! The native log10 path takes a processor-specific reciprocal estimator.
//!
//! NaN results (lead ruling L20): stock Java 17 returns different payloads for a signaling-NaN
//! argument of `ceil`, `floor`, `min` and `max` depending on the execution tier (interpreter or
//! JIT), so the payload of such a result is not a stable stock behaviour. The functions below
//! return some NaN; vectors compare these results as "both NaN". A Picard observation of their raw
//! bits (`Double.doubleToRawLongBits`) is audited per command.
#![allow(non_snake_case)]

pub use super::math_exp::{exp_f64, pow_two_f64};
pub use super::math_log10::{
    log_with_reciprocal, log10_with_reciprocal, pow_negative_halves_with_reciprocal,
};

/// `Math.abs(int)`: `abs(Integer.MIN_VALUE)` is `Integer.MIN_VALUE`.
#[inline]
pub fn abs_i32(a: i32) -> i32 {
    a.wrapping_abs()
}
/// `Math.abs(double)`: clears the sign bit.
#[inline]
pub fn abs_f64(a: f64) -> f64 {
    f64::from_bits(a.to_bits() & 0x7fff_ffff_ffff_ffff)
}

/// `Math.max(int, int)`.
#[inline]
pub fn max_i32(a: i32, b: i32) -> i32 {
    a.max(b)
}
/// `Math.min(int, int)`.
#[inline]
pub fn min_i32(a: i32, b: i32) -> i32 {
    a.min(b)
}
/// `Math.max(long, long)`.
#[inline]
pub fn max_i64(a: i64, b: i64) -> i64 {
    a.max(b)
}
/// `Math.min(long, long)`.
#[inline]
pub fn min_i64(a: i64, b: i64) -> i64 {
    a.min(b)
}

/// `Math.max(double, double)`: NaN if either argument is NaN (the first NaN argument is
/// returned); +0.0 is greater than -0.0.
#[inline]
pub fn max_f64(a: f64, b: f64) -> f64 {
    if a.is_nan() {
        return a;
    }
    if b.is_nan() {
        return b;
    }
    if a == 0.0 && b == 0.0 {
        return if a.is_sign_negative() { b } else { a };
    }
    if a >= b { a } else { b }
}
/// `Math.min(double, double)`: NaN if either argument is NaN (the first NaN argument is
/// returned); -0.0 is less than +0.0.
#[inline]
pub fn min_f64(a: f64, b: f64) -> f64 {
    if a.is_nan() {
        return a;
    }
    if b.is_nan() {
        return b;
    }
    if a == 0.0 && b == 0.0 {
        return if a.is_sign_negative() { a } else { b };
    }
    if a <= b { a } else { b }
}

/// `Math.floor(double)`.
#[inline]
pub fn floor_f64(a: f64) -> f64 {
    a.floor()
}
/// `Math.ceil(double)`.
#[inline]
pub fn ceil_f64(a: f64) -> f64 {
    a.ceil()
}

/// `Math.round(double)`: floor(a + 1/2) computed exactly, cast to `long`
/// (NaN gives 0; out-of-range values saturate).
pub fn round_f64(a: f64) -> i64 {
    if a.is_nan() {
        return 0;
    }
    let f = a.floor();
    // a - floor(a) is exact for every finite double.
    let r = if a - f >= 0.5 { f + 1.0 } else { f };
    r as i64
}

/// `Math.sqrt`: the IEEE 754 correctly rounded square root.
#[inline]
pub fn sqrt(a: f64) -> f64 {
    a.sqrt()
}
