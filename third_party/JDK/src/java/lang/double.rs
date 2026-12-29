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

/// Java Float.parseFloat shares Double's literal grammar but rounds directly
/// to the 24-bit significand, including at subnormal and halfway values.
pub fn parseFloat<'a>(s: impl Into<Option<&'a JStr>>) -> JResult<f32> {
    let (neg, magnitude) = match parse_literal(s.into())? {
        FloatLit::NaN => return Ok(f32::NAN),
        FloatLit::Infinity { neg } => (neg, f32::INFINITY),
        FloatLit::Decimal { neg, digits, exp10 } => {
            let value = if digits.is_empty() || exp10 < -50 {
                0.0
            } else if exp10 > 50 {
                f32::INFINITY
            } else {
                decimal_text(&digits, exp10)
                    .parse::<f32>()
                    .expect("valid literal")
            };
            (neg, value)
        }
        FloatLit::Hex {
            neg,
            mant,
            sticky,
            exp2,
        } => {
            let bits = round_binary(mant, sticky, exp2, 24, -149, 127);
            (neg, f32::from_bits(bits as u32))
        }
    };
    Ok(if neg { -magnitude } else { magnitude })
}

/// `Double.valueOf(String)`.
pub fn valueOf<'a>(s: impl Into<Option<&'a JStr>>) -> JResult<f64> {
    parseDouble(s)
}

#[inline]
pub fn isNaN(d: f64) -> bool {
    d.is_nan()
}

// RuPicard's native implementation for the Java 17 reference runtime.
pub use rendering::{double_text as toString, float_text as floatToString};
mod rendering {
    //! Decimal rendering for JDK 17 Double.toString and Float.toString.
    //!
    //! The Java 17 choice of decimal digits depends on both the distance to the
    //! adjacent representable values and the arithmetic used for the comparison.
    //! Work with an exact scaled numerator, denominator and half-spacing.
    use std::cmp::Ordering;

    // Even at the smallest subnormal the initial power of five is at most 5^324.
    // Fourteen limbs leave room for the decimal digit iterations and comparisons.
    #[derive(Clone)]
    struct Wide {
        limbs: [u64; 14],
        used: usize,
    }

    impl Wide {
        fn scaled(n: u64, twos: i32, mut fives: i32) -> Self {
            debug_assert!(n > 0 && twos >= 0 && fives >= 0);
            let mut x = Self {
                limbs: [0; 14],
                used: 1 + twos as usize / 64,
            };
            x.limbs[x.used - 1] = n;
            x.multiply(1u64 << (twos % 64));
            while fives > 0 {
                let k = fives.min(27);
                x.multiply(5u64.pow(k as u32));
                fives -= k;
            }
            x
        }

        fn multiply(&mut self, v: u64) {
            let mut carry = 0;
            for limb in &mut self.limbs[..self.used] {
                let value = *limb as u128 * v as u128 + carry;
                *limb = value as u64;
                carry = value >> 64;
            }
            if carry != 0 {
                self.limbs[self.used] = carry as u64;
                self.used += 1;
            }
        }

        fn compare(&self, other: &Self) -> Ordering {
            self.used.cmp(&other.used).then_with(|| {
                self.limbs[..self.used]
                    .iter()
                    .rev()
                    .cmp(other.limbs[..other.used].iter().rev())
            })
        }

        fn subtract(&mut self, other: &Self) {
            let mut borrow = false;
            for i in 0..self.used {
                let (n, b) = self.limbs[i].borrowing_sub(other.limbs[i], borrow);
                self.limbs[i] = n;
                borrow = b;
            }
            debug_assert!(!borrow);
            while self.used > 1 && self.limbs[self.used - 1] == 0 {
                self.used -= 1;
            }
        }
    }

    // Reproduce the signed narrow arithmetic of the 32- and 64-bit digit
    // loops. The arbitrary-precision loop includes an exact upper endpoint.
    fn endpoints(r: &Wide, s: &Wide, margin: &Wide, width: u32) -> (bool, bool) {
        if width == 0 {
            let mut gap = s.clone();
            gap.subtract(r);
            return (r.compare(margin).is_lt(), !gap.compare(margin).is_gt());
        }
        let signed = |x: u64| {
            if width == 32 {
                x as i32 as i64
            } else {
                x as i64
            }
        };
        let m = signed(margin.limbs[0].wrapping_mul(10));
        if m <= 0 {
            return (true, true);
        }
        let rem = r.limbs[0] * 10;
        let high = signed(rem.wrapping_add(m as u64)) > (s.limbs[0] * 10) as i64;
        (rem < m as u64, high)
    }

    fn five_bits(n: i32) -> i32 {
        if n == 0 {
            0
        } else if n > 27 {
            64
        } else {
            5u64.pow(n as u32).ilog2() as i32 + 1
        }
    }

    fn digits(bits: u64, input_precision: i32) -> (u64, i32) {
        let exponent = (bits >> 52) as i32;
        let frac = bits & ((1u64 << 52) - 1);
        let (m, b, precision) = if exponent == 0 {
            let p = frac.ilog2() as i32 + 1;
            (frac << (53 - p), p - 1075, p)
        } else {
            (frac | (1u64 << 52), exponent - 1023, input_precision)
        };
        let significant = 53 - m.trailing_zeros() as i32;
        let tiny = (significant - b - 1).max(0);
        if tiny == 0 && b <= 62 {
            let value = if b >= 52 {
                m << (b - 52)
            } else {
                m >> (52 - b)
            };
            // For integer significands that fit the signed-long path, JDK 17
            // discards whole decimal places and rounds the first discarded digit.
            let drop = (1u64 << (b - precision - 1).max(0)).ilog10();
            let divisor = 10u64.pow(drop);
            let rounded = (value + divisor / 2) / divisor;
            return (rounded, rounded.ilog10() as i32 + drop as i32);
        }

        // First-order log10 estimate about 1.5, corrected when the leading
        // quotient is zero. Keeping the JDK 17 estimate matters at powers of ten.
        let normalized = f64::from_bits((1023u64 << 52) | (m & ((1u64 << 52) - 1)));
        let mut e = ((normalized - 1.5) * 0.289529654
            + 0.176091259
            + f64::from(b) * std::f64::consts::LOG10_2)
            .floor() as i32;
        let n5 = (-e).max(0);
        let d5 = e.max(0);
        let n2 = n5 + tiny + b;
        let d2 = d5 + tiny;
        let m2 = n2 - precision - i32::from(significant == 1);
        let n2 = n2 - significant + 1;
        let common = n2.min(d2).min(m2);
        let (n2, d2, m2) = (n2 - common, d2 - common, m2 - common);
        let mut numerator = Wide::scaled(m >> m.trailing_zeros(), n2, n5);
        let denominator = Wide::scaled(1, d2, d5);
        let mut margin = Wide::scaled(1, m2, n5);
        let bound = (significant + n2 + five_bits(n5)).max(d2 + 1 + five_bits(d5 + 1));
        let width = if bound < 32 {
            32
        } else if bound < 64 {
            64
        } else {
            0
        };
        let mut decimal = 0u64;
        let mut places = 0u32;
        let mut first = true;
        loop {
            let mut digit = 0;
            while !numerator.compare(&denominator).is_lt() {
                numerator.subtract(&denominator);
                digit += 1;
            }
            debug_assert!(digit < 10);
            let (low, high) = endpoints(&numerator, &denominator, &margin, width);
            if first && digit == 0 && !high {
                e -= 1;
            } else {
                decimal = decimal * 10 + digit;
                places += 1;
            }
            if (low || high) && (!first || (-3..8).contains(&e)) {
                numerator.multiply(2);
                let cmp = numerator.compare(&denominator);
                if high && (!low || cmp.is_gt() || (cmp.is_eq() && decimal & 1 != 0)) {
                    decimal += 1;
                    if decimal == 10u64.pow(places) {
                        e += 1;
                    }
                }
                return (decimal, e);
            }
            numerator.multiply(10);
            margin.multiply(10);
            first = false;
        }
    }

    pub fn double_text(v: f64) -> String {
        render(v, 53)
    }

    pub fn float_text(v: f32) -> String {
        // Widening preserves the value, but the spacing for a Java Float
        // is set by its original significand, including subnormal inputs.
        let bits = v.abs().to_bits();
        let precision = if bits < 1 << 23 {
            32 - bits.leading_zeros() as i32
        } else {
            24
        };
        render(f64::from(v), precision)
    }

    fn render(v: f64, precision: i32) -> String {
        if v.is_nan() {
            return "NaN".into();
        }
        let sign = if v.is_sign_negative() { "-" } else { "" };
        if v.is_infinite() {
            return format!("{sign}Infinity");
        }
        if v == 0.0 {
            return format!("{sign}0.0");
        }
        let (significand, exponent) = digits(v.abs().to_bits(), precision);
        let s = significand.to_string();
        let s = s.trim_end_matches('0');
        if !(-3..7).contains(&exponent) {
            let rest = if s.len() == 1 { "0" } else { &s[1..] };
            format!("{sign}{}.{rest}E{exponent}", &s[..1])
        } else if exponent < 0 {
            format!("{sign}0.{}{s}", "0".repeat((-exponent - 1) as usize))
        } else {
            let point = (exponent + 1) as usize;
            if point >= s.len() {
                format!("{sign}{s}{}.0", "0".repeat(point - s.len()))
            } else {
                format!("{sign}{}.{}", &s[..point], &s[point..])
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::{floatToString, toString};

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
