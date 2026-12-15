// Imported from BioCode-Commons/RuGATK 5ad05b3 staging/j1; relicensed MIT by the owner for RuPicard.
//! JLS primitive operator semantics (JLS 15.17, 15.19, 5.1.3) that differ
//! from Rust's defaults: integer division and remainder (Java throws
//! `ArithmeticException` on a zero divisor and wraps `MIN / -1`), shift
//! distances (masked to 5 or 6 bits) and narrowing conversions.
#![allow(non_snake_case)]

use super::throwable::{JResult, JavaException};

fn div_by_zero() -> JavaException {
    JavaException::arithmetic("/ by zero")
}

/// `int / int`.
#[inline]
pub fn idiv(a: i32, b: i32) -> JResult<i32> {
    if b == 0 {
        Err(div_by_zero())
    } else {
        Ok(a.wrapping_div(b))
    }
}
/// `int % int`.
#[inline]
pub fn irem(a: i32, b: i32) -> JResult<i32> {
    if b == 0 {
        Err(div_by_zero())
    } else {
        Ok(a.wrapping_rem(b))
    }
}
/// `long / long`.
#[inline]
pub fn ldiv(a: i64, b: i64) -> JResult<i64> {
    if b == 0 {
        Err(div_by_zero())
    } else {
        Ok(a.wrapping_div(b))
    }
}
/// `long % long`.
#[inline]
pub fn lrem(a: i64, b: i64) -> JResult<i64> {
    if b == 0 {
        Err(div_by_zero())
    } else {
        Ok(a.wrapping_rem(b))
    }
}
/// `double % double` (truncated remainder, as C `fmod`).
#[inline]
pub fn drem(a: f64, b: f64) -> f64 {
    a % b
}
/// `float % float`.
#[inline]
pub fn frem(a: f32, b: f32) -> f32 {
    a % b
}

/// `int << n`.
#[inline]
pub fn ishl(a: i32, n: i32) -> i32 {
    a.wrapping_shl(n as u32)
}
/// `int >> n`.
#[inline]
pub fn ishr(a: i32, n: i32) -> i32 {
    a.wrapping_shr(n as u32)
}
/// `int >>> n`.
#[inline]
pub fn iushr(a: i32, n: i32) -> i32 {
    (a as u32).wrapping_shr(n as u32) as i32
}
/// `long << n`.
#[inline]
pub fn lshl(a: i64, n: i32) -> i64 {
    a.wrapping_shl(n as u32)
}
/// `long >> n`.
#[inline]
pub fn lshr(a: i64, n: i32) -> i64 {
    a.wrapping_shr(n as u32)
}
/// `long >>> n`.
#[inline]
pub fn lushr(a: i64, n: i32) -> i64 {
    (a as u64).wrapping_shr(n as u32) as i64
}

/// `(int) d`: truncation toward zero, NaN to 0, saturating (JLS 5.1.3).
#[inline]
pub fn d2i(d: f64) -> i32 {
    d as i32
}
/// `(long) d`.
#[inline]
pub fn d2l(d: f64) -> i64 {
    d as i64
}
/// `(int) f`.
#[inline]
pub fn f2i(f: f32) -> i32 {
    f as i32
}
/// `(long) f`.
#[inline]
pub fn f2l(f: f32) -> i64 {
    f as i64
}
/// `(float) d`: round to nearest-even.
#[inline]
pub fn d2f(d: f64) -> f32 {
    d as f32
}
/// `(double) l`: round to nearest-even.
#[inline]
pub fn l2d(l: i64) -> f64 {
    l as f64
}
/// `(float) l`: round to nearest-even (a single rounding).
#[inline]
pub fn l2f(l: i64) -> f32 {
    l as f32
}
/// `(float) i`.
#[inline]
pub fn i2f(i: i32) -> f32 {
    i as f32
}
/// `(char) i`.
#[inline]
pub fn i2c(i: i32) -> u16 {
    i as u16
}
/// `(short) i`.
#[inline]
pub fn i2s(i: i32) -> i16 {
    i as i16
}
/// `(byte) i`.
#[inline]
pub fn i2b(i: i32) -> i8 {
    i as i8
}
