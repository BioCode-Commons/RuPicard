// Imported from BioCode-Commons/RuGATK 5ad05b3 staging/j1; relicensed MIT by the owner for RuPicard.
//! `java.lang.Double` (parsing, formatting, bit conversions, comparison).
//!
//! The native decimal formatter follows Java 17 rounding and exponent conventions.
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
#[allow(clippy::int_plus_one)] // imported code, kept as verified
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

/// `Float.parseFloat(String)`. The literal is rounded once, straight to `float`.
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

/// `Double.valueOf(String)`.
pub fn valueOf<'a>(s: impl Into<Option<&'a JStr>>) -> JResult<f64> {
    parseDouble(s)
}

#[inline]
pub fn isNaN(d: f64) -> bool {
    d.is_nan()
}

/// `Double.toString`; the model is `java_behavior::decimal`.
pub fn toString(value: f64) -> String {
    let mut text = String::new();
    java_behavior::decimal::double_to_string(value, &mut text);
    text
}

/// `Float.toString`; the model is `java_behavior::decimal`.
pub fn floatToString(value: f32) -> String {
    let mut text = String::new();
    java_behavior::decimal::float_to_string(value, &mut text);
    text
}

#[cfg(test)]
mod tests {
    use super::{JStr, floatToString, parseFloat, toString};

    #[test]
    fn float_text_uses_single_precision_spacing() {
        for (raw, expected) in [
            (0, "0.0"),
            (0x80000000, "-0.0"),
            (1, "1.4E-45"),
            (2, "2.8E-45"),
            (0x007fffff, "1.1754942E-38"),
            (0x00800000, "1.17549435E-38"),
            (0x3dcccccd, "0.1"),
            (0x7f7fffff, "3.4028235E38"),
            (0x7f800000, "Infinity"),
            (0x7fc00001, "NaN"),
        ] {
            assert_eq!(floatToString(f32::from_bits(raw)), expected);
        }
    }

    #[test]
    fn float_literals_are_rounded_once() {
        for (text, bits) in [
            ("0.5f", 0x3f000000),
            (" 0x1p-1 ", 0x3f000000),
            ("1e-46", 0),
            ("-1e-46", 0x80000000),
            ("1.4E-45", 1),
            ("3.4028236e38", 0x7f800000),
            ("Infinity", 0x7f800000),
            // Just above the midpoint of two floats; the nearest double is the midpoint itself.
            ("1.00000005960464477540", 0x3f800001),
            ("0x1.0000010000000000000001p0", 0x3f800001),
        ] {
            assert_eq!(
                parseFloat(&JStr::from(text)).unwrap().to_bits(),
                bits,
                "{text}"
            );
        }
        assert!(parseFloat(&JStr::from("inf")).is_err());
    }

    #[test]
    fn ped_double_boundaries() {
        for (value, text) in [
            (f64::from_bits(1), "4.9E-324"),
            (2.0_f64.powi(62), "4.6116860184273879E18"),
            (1.0e23, "9.999999999999999E22"),
            (-0.0, "-0.0"),
            (f64::NEG_INFINITY, "-Infinity"),
            (0.001, "0.001"),
            (1.0e7, "1.0E7"),
        ] {
            assert_eq!(toString(value), text);
        }
    }
}
