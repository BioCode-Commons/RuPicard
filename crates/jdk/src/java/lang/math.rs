// Imported from BioCode-Commons/RuGATK 5ad05b3 staging/j1; relicensed MIT by the owner for RuPicard.
//! `java.lang.Math`: the exactly specified subset.
//!
//! Overloads carry the Rust type of their arguments as a suffix
//! (`abs_i32`, `abs_f64`, `floorDiv_i64_i32`, ...). Transcendental functions
//! (log, exp, pow, ...) and `hypot` are JVM calls and are not here.
#![allow(non_snake_case)]

use super::throwable::{JResult, JavaException};

pub const E: f64 = std::f64::consts::E;
pub const PI: f64 = std::f64::consts::PI;

fn int_overflow() -> JavaException {
    JavaException::arithmetic("integer overflow")
}
fn long_overflow() -> JavaException {
    JavaException::arithmetic("long overflow")
}
fn div_by_zero() -> JavaException {
    JavaException::arithmetic("/ by zero")
}

// --------------------------------------------------------------------
// abs, min, max
// --------------------------------------------------------------------

/// `Math.abs(int)`: `abs(Integer.MIN_VALUE)` is `Integer.MIN_VALUE`.
#[inline]
pub fn abs_i32(a: i32) -> i32 {
    a.wrapping_abs()
}
#[inline]
pub fn abs_i64(a: i64) -> i64 {
    a.wrapping_abs()
}
/// `Math.abs(float)`: clears the sign bit.
#[inline]
pub fn abs_f32(a: f32) -> f32 {
    f32::from_bits(a.to_bits() & 0x7fff_ffff)
}
/// `Math.abs(double)`: clears the sign bit.
#[inline]
pub fn abs_f64(a: f64) -> f64 {
    f64::from_bits(a.to_bits() & 0x7fff_ffff_ffff_ffff)
}
/// `Math.absExact(int)`.
pub fn absExact_i32(a: i32) -> JResult<i32> {
    if a == i32::MIN {
        Err(JavaException::arithmetic("Overflow to represent absolute value of Integer.MIN_VALUE"))
    } else {
        Ok(a.abs())
    }
}
/// `Math.absExact(long)`.
pub fn absExact_i64(a: i64) -> JResult<i64> {
    if a == i64::MIN {
        Err(JavaException::arithmetic("Overflow to represent absolute value of Long.MIN_VALUE"))
    } else {
        Ok(a.abs())
    }
}

#[inline]
pub fn max_i32(a: i32, b: i32) -> i32 {
    a.max(b)
}
#[inline]
pub fn min_i32(a: i32, b: i32) -> i32 {
    a.min(b)
}
#[inline]
pub fn max_i64(a: i64, b: i64) -> i64 {
    a.max(b)
}
#[inline]
pub fn min_i64(a: i64, b: i64) -> i64 {
    a.min(b)
}

macro_rules! minmax {
    ($max:ident, $min:ident, $t:ty) => {
        /// `Math.max`: NaN if either argument is NaN (the first NaN argument
        /// is returned); +0.0 is greater than -0.0.
        #[inline]
        pub fn $max(a: $t, b: $t) -> $t {
            if a.is_nan() {
                return a;
            }
            if b.is_nan() {
                return b;
            }
            if a == 0.0 && b == 0.0 {
                return if a.is_sign_negative() { b } else { a };
            }
            if a >= b {
                a
            } else {
                b
            }
        }
        /// `Math.min`: NaN if either argument is NaN (the first NaN argument
        /// is returned); -0.0 is less than +0.0.
        #[inline]
        pub fn $min(a: $t, b: $t) -> $t {
            if a.is_nan() {
                return a;
            }
            if b.is_nan() {
                return b;
            }
            if a == 0.0 && b == 0.0 {
                return if a.is_sign_negative() { a } else { b };
            }
            if a <= b {
                a
            } else {
                b
            }
        }
    };
}
minmax!(max_f64, min_f64, f64);
minmax!(max_f32, min_f32, f32);

// --------------------------------------------------------------------
// Rounding
// --------------------------------------------------------------------

#[inline]
pub fn floor_f64(a: f64) -> f64 {
    a.floor()
}
#[inline]
pub fn ceil_f64(a: f64) -> f64 {
    a.ceil()
}
/// `Math.rint`: nearest integer value, ties to even. A NaN argument gives
/// that NaN quieted with the sign bit cleared, as HotSpot's interpreter, C1
/// and (usually) C2 code do; NaN payloads are not specified by Java SE.
#[inline]
pub fn rint_f64(a: f64) -> f64 {
    if a.is_nan() {
        return f64::from_bits((a.to_bits() & !(1u64 << 63)) | (1u64 << 51));
    }
    a.round_ties_even()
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

/// `Math.round(float)`: floor(a + 1/2) computed exactly, cast to `int`.
pub fn round_f32(a: f32) -> i32 {
    if a.is_nan() {
        return 0;
    }
    let f = a.floor();
    let r = if a - f >= 0.5 { f + 1.0 } else { f };
    r as i32
}

// --------------------------------------------------------------------
// floorDiv, floorMod and the *Exact family
// --------------------------------------------------------------------

macro_rules! floor_divmod {
    ($div:ident, $modf:ident, $t:ty) => {
        /// `Math.floorDiv`: quotient rounded toward negative infinity.
        pub fn $div(x: $t, y: $t) -> JResult<$t> {
            if y == 0 {
                return Err(div_by_zero());
            }
            let q = x.wrapping_div(y);
            if (x ^ y) < 0 && q.wrapping_mul(y) != x {
                Ok(q - 1)
            } else {
                Ok(q)
            }
        }
        /// `Math.floorMod`: `x - floorDiv(x, y) * y`, with the sign of `y`.
        pub fn $modf(x: $t, y: $t) -> JResult<$t> {
            if y == 0 {
                return Err(div_by_zero());
            }
            let r = x.wrapping_rem(y);
            if r != 0 && (r ^ y) < 0 {
                Ok(r + y)
            } else {
                Ok(r)
            }
        }
    };
}
floor_divmod!(floorDiv_i32, floorMod_i32, i32);
floor_divmod!(floorDiv_i64, floorMod_i64, i64);

/// `Math.floorDiv(long, int)`.
pub fn floorDiv_i64_i32(x: i64, y: i32) -> JResult<i64> {
    floorDiv_i64(x, y as i64)
}
/// `Math.floorMod(long, int)` (returns `int`).
pub fn floorMod_i64_i32(x: i64, y: i32) -> JResult<i32> {
    floorMod_i64(x, y as i64).map(|r| r as i32)
}

pub fn addExact_i32(x: i32, y: i32) -> JResult<i32> {
    x.checked_add(y).ok_or_else(int_overflow)
}
pub fn addExact_i64(x: i64, y: i64) -> JResult<i64> {
    x.checked_add(y).ok_or_else(long_overflow)
}
pub fn subtractExact_i32(x: i32, y: i32) -> JResult<i32> {
    x.checked_sub(y).ok_or_else(int_overflow)
}
pub fn subtractExact_i64(x: i64, y: i64) -> JResult<i64> {
    x.checked_sub(y).ok_or_else(long_overflow)
}
pub fn multiplyExact_i32(x: i32, y: i32) -> JResult<i32> {
    x.checked_mul(y).ok_or_else(int_overflow)
}
pub fn multiplyExact_i64(x: i64, y: i64) -> JResult<i64> {
    x.checked_mul(y).ok_or_else(long_overflow)
}
/// `Math.multiplyExact(long, int)`.
pub fn multiplyExact_i64_i32(x: i64, y: i32) -> JResult<i64> {
    multiplyExact_i64(x, y as i64)
}
pub fn incrementExact_i32(a: i32) -> JResult<i32> {
    a.checked_add(1).ok_or_else(int_overflow)
}
pub fn incrementExact_i64(a: i64) -> JResult<i64> {
    a.checked_add(1).ok_or_else(long_overflow)
}
pub fn decrementExact_i32(a: i32) -> JResult<i32> {
    a.checked_sub(1).ok_or_else(int_overflow)
}
pub fn decrementExact_i64(a: i64) -> JResult<i64> {
    a.checked_sub(1).ok_or_else(long_overflow)
}
pub fn negateExact_i32(a: i32) -> JResult<i32> {
    a.checked_neg().ok_or_else(int_overflow)
}
pub fn negateExact_i64(a: i64) -> JResult<i64> {
    a.checked_neg().ok_or_else(long_overflow)
}
/// `Math.toIntExact(long)`.
pub fn toIntExact(value: i64) -> JResult<i32> {
    i32::try_from(value).map_err(|_| int_overflow())
}
/// `Math.multiplyFull(int, int)`.
#[inline]
pub fn multiplyFull(x: i32, y: i32) -> i64 {
    x as i64 * y as i64
}
/// `Math.multiplyHigh(long, long)`: the high 64 bits of the 128-bit product.
#[inline]
pub fn multiplyHigh(x: i64, y: i64) -> i64 {
    ((x as i128 * y as i128) >> 64) as i64
}

// --------------------------------------------------------------------
// Sign, IEEE helpers
// --------------------------------------------------------------------

/// `Math.signum(double)`: ±1.0, or the argument itself for ±0.0 and NaN.
#[inline]
pub fn signum_f64(d: f64) -> f64 {
    if d == 0.0 || d.is_nan() {
        d
    } else {
        copySign_f64(1.0, d)
    }
}
#[inline]
pub fn signum_f32(f: f32) -> f32 {
    if f == 0.0 || f.is_nan() {
        f
    } else {
        copySign_f32(1.0, f)
    }
}
/// `Math.copySign`: the sign bit of `sign` is used as is, even for NaN.
#[inline]
pub fn copySign_f64(magnitude: f64, sign: f64) -> f64 {
    f64::from_bits((magnitude.to_bits() & !(1u64 << 63)) | (sign.to_bits() & (1u64 << 63)))
}
#[inline]
pub fn copySign_f32(magnitude: f32, sign: f32) -> f32 {
    f32::from_bits((magnitude.to_bits() & !(1u32 << 31)) | (sign.to_bits() & (1u32 << 31)))
}
/// `Math.sqrt`: the IEEE 754 correctly rounded square root.
#[inline]
pub fn sqrt(a: f64) -> f64 {
    a.sqrt()
}

/// `Math.getExponent(double)`: unbiased exponent; 1024 for NaN and
/// infinities, -1023 for zero and subnormals.
#[inline]
pub fn getExponent_f64(d: f64) -> i32 {
    (((d.to_bits() >> 52) & 0x7ff) as i32) - 1023
}
#[inline]
pub fn getExponent_f32(f: f32) -> i32 {
    (((f.to_bits() >> 23) & 0xff) as i32) - 127
}

/// `Math.ulp(double)`.
pub fn ulp_f64(d: f64) -> f64 {
    let e = getExponent_f64(d);
    if e == 1024 {
        return abs_f64(d);
    }
    if e == -1023 {
        return f64::from_bits(1);
    }
    let e = e - 52;
    if e >= -1022 {
        f64::from_bits(((e + 1023) as u64) << 52)
    } else {
        f64::from_bits(1u64 << (e + 1074))
    }
}
/// `Math.ulp(float)`.
pub fn ulp_f32(f: f32) -> f32 {
    let e = getExponent_f32(f);
    if e == 128 {
        return abs_f32(f);
    }
    if e == -127 {
        return f32::from_bits(1);
    }
    let e = e - 23;
    if e >= -126 {
        f32::from_bits(((e + 127) as u32) << 23)
    } else {
        f32::from_bits(1u32 << (e + 149))
    }
}

/// `Math.nextUp(double)`.
pub fn nextUp_f64(d: f64) -> f64 {
    if d.is_nan() || d == f64::INFINITY {
        return d;
    }
    let d = d + 0.0; // -0.0 becomes +0.0
    let b = d.to_bits();
    f64::from_bits(if d >= 0.0 { b + 1 } else { b - 1 })
}
/// `Math.nextDown(double)`.
pub fn nextDown_f64(d: f64) -> f64 {
    if d.is_nan() || d == f64::NEG_INFINITY {
        return d;
    }
    if d == 0.0 {
        return -f64::from_bits(1);
    }
    let b = d.to_bits();
    f64::from_bits(if d > 0.0 { b - 1 } else { b + 1 })
}
pub fn nextUp_f32(f: f32) -> f32 {
    if f.is_nan() || f == f32::INFINITY {
        return f;
    }
    let f = f + 0.0;
    let b = f.to_bits();
    f32::from_bits(if f >= 0.0 { b + 1 } else { b - 1 })
}
pub fn nextDown_f32(f: f32) -> f32 {
    if f.is_nan() || f == f32::NEG_INFINITY {
        return f;
    }
    if f == 0.0 {
        return -f32::from_bits(1);
    }
    let b = f.to_bits();
    f32::from_bits(if f > 0.0 { b - 1 } else { b + 1 })
}
/// `Math.nextAfter(double start, double direction)`.
pub fn nextAfter_f64(start: f64, direction: f64) -> f64 {
    if start > direction {
        if start != 0.0 {
            let b = start.to_bits();
            f64::from_bits(if start > 0.0 { b - 1 } else { b + 1 })
        } else {
            -f64::from_bits(1)
        }
    } else if start < direction {
        let s = start + 0.0;
        let b = s.to_bits();
        f64::from_bits(if s >= 0.0 { b + 1 } else { b - 1 })
    } else if start == direction {
        direction
    } else {
        start + direction // a NaN
    }
}

macro_rules! scalb_impl {
    ($name:ident, $t:ty, $u:ty, $p:expr, $bias:expr, $min_lsb:expr) => {
        /// `Math.scalb`: d x 2^scaleFactor, rounded once to nearest-even
        /// (only a subnormal result can be inexact). A NaN is returned
        /// quieted, as HotSpot does in every execution tier.
        pub fn $name(d: $t, scaleFactor: i32) -> $t {
            const W: u32 = <$u>::BITS;
            if d.is_nan() {
                // The JVM returns the NaN quieted (as a multiplication would).
                return <$t>::from_bits(d.to_bits() | (1 << ($p - 2)));
            }
            if d.is_infinite() || d == 0.0 {
                return d;
            }
            let bits = d.to_bits();
            let sign = bits & (1 << (W - 1));
            let biased = ((bits >> ($p - 1)) & ((1 << (W - $p)) - 1)) as i64;
            let frac = bits & ((1 << ($p - 1)) - 1);
            // d = m x 2^e exactly.
            let (m, e) = if biased == 0 {
                (frac as u128, $min_lsb)
            } else {
                ((frac | (1 << ($p - 1))) as u128, biased - $bias - ($p - 1))
            };
            let mag = super::double::round_binary(m, false, e + scaleFactor as i64, $p, $min_lsb, $bias);
            <$t>::from_bits(mag as $u | sign)
        }
    };
}
scalb_impl!(scalb_f64, f64, u64, 53, 1023, -1074);
scalb_impl!(scalb_f32, f32, u32, 24, 127, -149);
