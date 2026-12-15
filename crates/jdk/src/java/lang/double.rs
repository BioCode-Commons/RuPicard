// Imported from BioCode-Commons/RuGATK 5ad05b3 staging/j1; relicensed MIT by the owner for RuPicard.
//! `java.lang.Double` (parsing, bit conversions, comparison).
//!
//! `Double.toString` is not here: formatting doubles is done by the JVM.
//!
//! `parseDouble` follows the grammar in the `Double.valueOf(String)` Javadoc:
//! leading and trailing code units <= U+0020 are ignored (as by
//! `String.trim()`), then an optional sign and one of `NaN`, `Infinity`, a
//! decimal literal (`Digits . Digits? Exp? Suffix?`, `. Digits Exp? Suffix?`,
//! `Digits Exp? Suffix?`) or a hexadecimal literal (`0x HexDigits? [. HexDigits?] p Exp Suffix?`),
//! with ASCII digits only, no underscores, and an optional `f F d D` suffix.
//! The value is rounded once, to nearest-even, to the target format.
//!
//! Exception messages (observed black-box): `null` gives a
//! NullPointerException; an all-whitespace or empty string gives
//! `empty String`; a decimal literal whose leading run of digits and points
//! holds two or more points gives `multiple points`; anything else gives
//! `For input string: "<trimmed input>"`.
#![allow(non_snake_case)]

use super::j_str::JStr;
use super::throwable::{JResult, JavaException, NULL_POINTER_EXCEPTION};

pub const POSITIVE_INFINITY: f64 = f64::INFINITY;
pub const NEGATIVE_INFINITY: f64 = f64::NEG_INFINITY;
/// `Double.NaN`, bits 0x7ff8000000000000.
#[allow(non_upper_case_globals)]
pub const NaN: f64 = f64::NAN;
pub const MAX_VALUE: f64 = f64::MAX;
pub const MIN_NORMAL: f64 = f64::MIN_POSITIVE;
/// `Double.MIN_VALUE` = 2^-1074 (the smallest positive subnormal).
pub const MIN_VALUE: f64 = 4.9e-324;
pub const MAX_EXPONENT: i32 = 1023;
pub const MIN_EXPONENT: i32 = -1022;
pub const SIZE: i32 = 64;
pub const BYTES: i32 = 8;

// --------------------------------------------------------------------
// Literal grammar shared with Float
// --------------------------------------------------------------------

/// A syntactically valid floating-point literal, before rounding.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) enum FloatLit {
    NaN,
    Infinity {
        neg: bool,
    },
    /// value = 0.DIGITS x 10^exp10; `digits` has no leading or trailing
    /// zeros and is empty for zero.
    Decimal {
        neg: bool,
        digits: Vec<u8>,
        exp10: i64,
    },
    /// value = mant x 2^exp2, plus a nonzero fraction below the last bit of
    /// `mant` when `sticky`; `mant == 0` means zero.
    Hex {
        neg: bool,
        mant: u128,
        sticky: bool,
        exp2: i64,
    },
}

/// The NPE a null argument raises (a JDK 17 "helpful" message).
pub(crate) fn null_argument() -> JavaException {
    JavaException::new(
        NULL_POINTER_EXCEPTION,
        "Cannot invoke \"String.trim()\" because \"in\" is null",
    )
}

const EXP_CAP: i64 = 1_000_000_000_000;

#[inline]
fn is_digit(c: u16) -> bool {
    (b'0' as u16..=b'9' as u16).contains(&c)
}
#[inline]
fn hex_val(c: u16) -> Option<u32> {
    match c {
        0x30..=0x39 => Some((c - 0x30) as u32),
        0x41..=0x46 => Some((c - 0x41 + 10) as u32),
        0x61..=0x66 => Some((c - 0x61 + 10) as u32),
        _ => None,
    }
}

/// Parses `[+-]? Digits` (at least one digit) as a saturated exponent.
fn parse_exponent(u: &[u16], i: &mut usize) -> Option<i64> {
    let mut neg = false;
    if *i < u.len() && (u[*i] == b'+' as u16 || u[*i] == b'-' as u16) {
        neg = u[*i] == b'-' as u16;
        *i += 1;
    }
    let start = *i;
    let mut e: i64 = 0;
    while *i < u.len() && is_digit(u[*i]) {
        e = (e * 10 + (u[*i] - 0x30) as i64).min(EXP_CAP);
        *i += 1;
    }
    if *i == start {
        return None;
    }
    Some(if neg { -e } else { e })
}

/// Why a trimmed literal was rejected.
enum Reject {
    /// `For input string: "<trimmed input>"`.
    Generic,
    /// A second `.` inside the leading run of decimal digits and points:
    /// the JVM reports `multiple points` (observed black-box).
    MultiplePoints,
}

fn parse_body(u: &[u16]) -> Result<FloatLit, Reject> {
    let mut i = 0;
    let mut neg = false;
    if i < u.len() && (u[i] == b'+' as u16 || u[i] == b'-' as u16) {
        neg = u[i] == b'-' as u16;
        i += 1;
    }
    let rest = &u[i..];
    if rest.iter().copied().eq("NaN".encode_utf16()) {
        return Ok(FloatLit::NaN);
    }
    if rest.iter().copied().eq("Infinity".encode_utf16()) {
        return Ok(FloatLit::Infinity { neg });
    }
    let lit = if rest.len() >= 2
        && rest[0] == b'0' as u16
        && (rest[1] == b'x' as u16 || rest[1] == b'X' as u16)
    {
        i += 2;
        parse_hex(u, &mut i, neg).ok_or(Reject::Generic)?
    } else {
        let points = rest
            .iter()
            .take_while(|&&c| is_digit(c) || c == b'.' as u16)
            .filter(|&&c| c == b'.' as u16)
            .count();
        if points > 1 {
            return Err(Reject::MultiplePoints);
        }
        parse_decimal(u, &mut i, neg).ok_or(Reject::Generic)?
    };
    // Optional type suffix, then the end of input.
    if i < u.len() && matches!(u[i], 0x66 | 0x46 | 0x64 | 0x44) {
        i += 1;
    }
    if i != u.len() {
        return Err(Reject::Generic);
    }
    Ok(lit)
}

fn parse_decimal(u: &[u16], i: &mut usize, neg: bool) -> Option<FloatLit> {
    let int_start = *i;
    while *i < u.len() && is_digit(u[*i]) {
        *i += 1;
    }
    let int_end = *i;
    let mut frac_start = *i;
    let mut frac_end = *i;
    if *i < u.len() && u[*i] == b'.' as u16 {
        *i += 1;
        frac_start = *i;
        while *i < u.len() && is_digit(u[*i]) {
            *i += 1;
        }
        frac_end = *i;
    }
    if int_end == int_start && frac_end == frac_start {
        return None;
    }
    let mut exp: i64 = 0;
    if *i < u.len() && (u[*i] == b'e' as u16 || u[*i] == b'E' as u16) {
        *i += 1;
        exp = parse_exponent(u, i)?;
    }
    // Significant digits.
    let all = u[int_start..int_end]
        .iter()
        .chain(u[frac_start..frac_end].iter());
    let mut digits: Vec<u8> = Vec::new();
    let mut leading = 0i64; // zeros skipped before the first nonzero digit
    for &c in all {
        let d = (c - 0x30) as u8;
        if digits.is_empty() && d == 0 {
            leading += 1;
        } else {
            digits.push(d);
        }
    }
    while digits.last() == Some(&0) {
        digits.pop();
    }
    if digits.is_empty() {
        return Some(FloatLit::Decimal {
            neg,
            digits,
            exp10: 0,
        });
    }
    let int_len = (int_end - int_start) as i64;
    let exp10 = (int_len - leading).saturating_add(exp);
    Some(FloatLit::Decimal { neg, digits, exp10 })
}

fn parse_hex(u: &[u16], i: &mut usize, neg: bool) -> Option<FloatLit> {
    let int_start = *i;
    while *i < u.len() && hex_val(u[*i]).is_some() {
        *i += 1;
    }
    let int_end = *i;
    let mut frac_start = *i;
    let mut frac_end = *i;
    if *i < u.len() && u[*i] == b'.' as u16 {
        *i += 1;
        frac_start = *i;
        while *i < u.len() && hex_val(u[*i]).is_some() {
            *i += 1;
        }
        frac_end = *i;
    }
    if int_end == int_start && frac_end == frac_start {
        return None;
    }
    if !(*i < u.len() && (u[*i] == b'p' as u16 || u[*i] == b'P' as u16)) {
        return None;
    }
    *i += 1;
    let pexp = parse_exponent(u, i)?;
    let frac_len = (frac_end - frac_start) as i64;
    let mut mant: u128 = 0;
    let mut kept = 0u32;
    let mut dropped: i64 = 0;
    let mut sticky = false;
    for &c in u[int_start..int_end]
        .iter()
        .chain(u[frac_start..frac_end].iter())
    {
        let d = hex_val(c).unwrap();
        if kept == 0 && d == 0 {
            continue;
        }
        if kept < 30 {
            mant = (mant << 4) | d as u128;
            kept += 1;
        } else {
            dropped += 1;
            sticky |= d != 0;
        }
    }
    let exp2 = pexp - 4 * frac_len + 4 * dropped;
    Some(FloatLit::Hex {
        neg,
        mant,
        sticky,
        exp2,
    })
}

/// Trims and parses the literal; errors carry Java's exact exception.
pub(crate) fn parse_literal(s: Option<&JStr>) -> JResult<FloatLit> {
    let s = s.ok_or_else(null_argument)?;
    let t = s.trim();
    if t.isEmpty() {
        return Err(JavaException::number_format("empty String"));
    }
    parse_body(t.as_units()).map_err(|r| match r {
        Reject::Generic => JavaException::for_input_string(&t, None),
        Reject::MultiplePoints => JavaException::number_format("multiple points"),
    })
}

/// Rounds mant x 2^exp2 (+ sticky) to a binary format with `p` significand
/// bits, smallest exponent of the last place `min_lsb`, and exponent bias
/// `bias`. Returns the unsigned bit pattern.
#[allow(clippy::int_plus_one)] // imported code kept as verified; see status/B4J.md
pub(crate) fn round_binary(
    mant: u128,
    sticky: bool,
    exp2: i64,
    p: u32,
    min_lsb: i64,
    bias: i64,
) -> u64 {
    if mant == 0 {
        return 0;
    }
    let inf_bits = ((2 * bias + 1) as u64) << (p - 1);
    let len = 128 - mant.leading_zeros() as i64;
    let msb = exp2 + len - 1;
    if msb > bias {
        return inf_bits;
    }
    let mut lsb = std::cmp::max(msb - (p as i64 - 1), min_lsb);
    let shift = lsb - exp2;
    let mut m: u128;
    if shift <= 0 {
        m = mant << (-shift) as u32;
    } else if shift >= 128 {
        m = 0;
    } else {
        let q = mant >> shift as u32;
        let rem = mant & ((1u128 << shift as u32) - 1);
        let half = 1u128 << (shift as u32 - 1);
        let up = rem > half || (rem == half && (sticky || q & 1 == 1));
        m = q + up as u128;
    }
    if m == 1u128 << p {
        m >>= 1;
        lsb += 1;
    }
    if m == 0 {
        return 0;
    }
    let hidden = 1u128 << (p - 1);
    if m >= hidden {
        let biased = lsb + (p as i64 - 1) + bias;
        if biased >= 2 * bias + 1 {
            return inf_bits;
        }
        ((biased as u64) << (p - 1)) | (m - hidden) as u64
    } else {
        m as u64
    }
}

/// The decimal digits as a Rust float literal `0.DIGITSeEXP`, for exponents
/// where the value is neither certainly infinite nor certainly zero.
pub(crate) fn decimal_text(digits: &[u8], exp10: i64) -> String {
    let mut s = String::with_capacity(digits.len() + 24);
    s.push_str("0.");
    for &d in digits {
        s.push((b'0' + d) as char);
    }
    s.push('e');
    s.push_str(&exp10.to_string());
    s
}

/// `Double.parseDouble(String)`; pass `None` for a null argument.
pub fn parseDouble<'a>(s: impl Into<Option<&'a JStr>>) -> JResult<f64> {
    Ok(match parse_literal(s.into())? {
        FloatLit::NaN => f64::NAN,
        FloatLit::Infinity { neg } => {
            if neg {
                f64::NEG_INFINITY
            } else {
                f64::INFINITY
            }
        }
        FloatLit::Decimal { neg, digits, exp10 } => {
            let mag = if digits.is_empty() || exp10 < -400 {
                0.0
            } else if exp10 > 400 {
                f64::INFINITY
            } else {
                // Rust's float parsing is correctly rounded for any length.
                decimal_text(&digits, exp10)
                    .parse::<f64>()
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
            let bits = round_binary(mant, sticky, exp2, 53, -1074, 1023);
            f64::from_bits(bits | if neg { 1u64 << 63 } else { 0 })
        }
    })
}

/// `Double.valueOf(String)`.
pub fn valueOf<'a>(s: impl Into<Option<&'a JStr>>) -> JResult<f64> {
    parseDouble(s)
}

/// `Double.doubleToLongBits`: every NaN becomes 0x7ff8000000000000.
#[inline]
pub fn doubleToLongBits(d: f64) -> i64 {
    if d.is_nan() {
        0x7ff8000000000000
    } else {
        d.to_bits() as i64
    }
}
#[inline]
pub fn doubleToRawLongBits(d: f64) -> i64 {
    d.to_bits() as i64
}
#[inline]
pub fn longBitsToDouble(bits: i64) -> f64 {
    f64::from_bits(bits as u64)
}
#[inline]
pub fn isNaN(d: f64) -> bool {
    d.is_nan()
}
#[inline]
pub fn isInfinite(d: f64) -> bool {
    d.is_infinite()
}
#[inline]
pub fn isFinite(d: f64) -> bool {
    d.is_finite()
}
/// `Double.compare`: numeric order, with -0.0 < 0.0 and NaN above +Infinity
/// and equal to itself.
#[inline]
pub fn compare(a: f64, b: f64) -> i32 {
    if a < b {
        return -1;
    }
    if a > b {
        return 1;
    }
    let (x, y) = (doubleToLongBits(a), doubleToLongBits(b));
    (x > y) as i32 - (x < y) as i32
}
/// `Double.hashCode(double)`.
#[inline]
pub fn hashCode(d: f64) -> i32 {
    let b = doubleToLongBits(d);
    (b ^ ((b as u64) >> 32) as i64) as i32
}
/// `Double.equals` on two boxed values: equal `doubleToLongBits`.
#[inline]
pub fn equals(a: f64, b: f64) -> bool {
    doubleToLongBits(a) == doubleToLongBits(b)
}
#[inline]
pub fn sum(a: f64, b: f64) -> f64 {
    a + b
}
pub fn max(a: f64, b: f64) -> f64 {
    super::math::max_f64(a, b)
}
pub fn min(a: f64, b: f64) -> f64 {
    super::math::min_f64(a, b)
}
