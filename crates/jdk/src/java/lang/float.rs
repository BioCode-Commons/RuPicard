// Imported from BioCode-Commons/RuGATK 5ad05b3 staging/j1; relicensed MIT by the owner for RuPicard.
//! `java.lang.Float` (parsing, bit conversions, comparison).
//!
//! The grammar is the same as `Double.parseDouble` (see `Double.rs`); the
//! value is rounded once, directly from the literal, to `float`.
#![allow(non_snake_case)]

use super::double::{FloatLit, decimal_text, parse_literal, round_binary};
use super::j_str::JStr;
use super::throwable::JResult;

pub const POSITIVE_INFINITY: f32 = f32::INFINITY;
pub const NEGATIVE_INFINITY: f32 = f32::NEG_INFINITY;
/// `Float.NaN`, bits 0x7fc00000.
#[allow(non_upper_case_globals)]
pub const NaN: f32 = f32::NAN;
pub const MAX_VALUE: f32 = f32::MAX;
pub const MIN_NORMAL: f32 = f32::MIN_POSITIVE;
/// `Float.MIN_VALUE` = 2^-149.
pub const MIN_VALUE: f32 = 1.4e-45;
pub const MAX_EXPONENT: i32 = 127;
pub const MIN_EXPONENT: i32 = -126;
pub const SIZE: i32 = 32;
pub const BYTES: i32 = 4;

/// `Float.parseFloat(String)`; pass `None` for a null argument.
pub fn parseFloat<'a>(s: impl Into<Option<&'a JStr>>) -> JResult<f32> {
    Ok(match parse_literal(s.into())? {
        FloatLit::NaN => f32::NAN,
        FloatLit::Infinity { neg } => {
            if neg {
                f32::NEG_INFINITY
            } else {
                f32::INFINITY
            }
        }
        FloatLit::Decimal { neg, digits, exp10 } => {
            let mag = if digits.is_empty() || exp10 < -400 {
                0.0
            } else if exp10 > 400 {
                f32::INFINITY
            } else {
                decimal_text(&digits, exp10)
                    .parse::<f32>()
                    .expect("valid literal")
            };
            if neg { -mag } else { mag }
        }
        FloatLit::Hex {
            neg,
            mant,
            sticky,
            exp2,
        } => {
            let bits = round_binary(mant, sticky, exp2, 24, -149, 127) as u32;
            f32::from_bits(bits | if neg { 1u32 << 31 } else { 0 })
        }
    })
}

/// `Float.valueOf(String)`.
pub fn valueOf<'a>(s: impl Into<Option<&'a JStr>>) -> JResult<f32> {
    parseFloat(s)
}

/// `Float.floatToIntBits`: every NaN becomes 0x7fc00000.
#[inline]
pub fn floatToIntBits(f: f32) -> i32 {
    if f.is_nan() {
        0x7fc00000
    } else {
        f.to_bits() as i32
    }
}
#[inline]
pub fn floatToRawIntBits(f: f32) -> i32 {
    f.to_bits() as i32
}
#[inline]
pub fn intBitsToFloat(bits: i32) -> f32 {
    f32::from_bits(bits as u32)
}
#[inline]
pub fn isNaN(f: f32) -> bool {
    f.is_nan()
}
#[inline]
pub fn isInfinite(f: f32) -> bool {
    f.is_infinite()
}
#[inline]
pub fn isFinite(f: f32) -> bool {
    f.is_finite()
}
/// `Float.compare` (same total order as `Double.compare`).
#[inline]
pub fn compare(a: f32, b: f32) -> i32 {
    if a < b {
        return -1;
    }
    if a > b {
        return 1;
    }
    let (x, y) = (floatToIntBits(a), floatToIntBits(b));
    (x > y) as i32 - (x < y) as i32
}
#[inline]
pub fn hashCode(f: f32) -> i32 {
    floatToIntBits(f)
}
#[inline]
pub fn equals(a: f32, b: f32) -> bool {
    floatToIntBits(a) == floatToIntBits(b)
}
#[inline]
pub fn sum(a: f32, b: f32) -> f32 {
    a + b
}
pub fn max(a: f32, b: f32) -> f32 {
    super::math::max_f32(a, b)
}
pub fn min(a: f32, b: f32) -> f32 {
    super::math::min_f32(a, b)
}
