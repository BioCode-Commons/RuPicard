// Imported from BioCode-Commons/RuGATK 5ad05b3 staging/j1; relicensed MIT by the owner for RuPicard.
//! `java.lang.Long`, plus the radix conversion helpers shared by
//! `Integer`, `Short` and `Byte`.
#![allow(non_snake_case)]

use super::character as Character;
use super::j_str::JStr;
use super::throwable::{JResult, JavaException};

pub const MIN_VALUE: i64 = i64::MIN;
pub const MAX_VALUE: i64 = i64::MAX;
pub const SIZE: i32 = 64;
pub const BYTES: i32 = 8;

const DIGITS: &[u8; 36] = b"0123456789abcdefghijklmnopqrstuvwxyz";

/// Digits of the unsigned magnitude `m` in `radix` (2..=36), most significant first.
pub(crate) fn unsigned_digits(mut m: u64, radix: u32, out: &mut Vec<u8>) {
    let start = out.len();
    if m == 0 {
        out.push(b'0');
        return;
    }
    let r = radix as u64;
    while m != 0 {
        out.push(DIGITS[(m % r) as usize]);
        m /= r;
    }
    out[start..].reverse();
}

#[inline]
pub(crate) fn effective_radix(radix: i32) -> u32 {
    if (Character::MIN_RADIX..=Character::MAX_RADIX).contains(&radix) {
        radix as u32
    } else {
        10
    }
}

/// Signed text of `i` in `radix` (an out-of-range radix means 10).
pub(crate) fn signed_to_string(i: i64, radix: i32) -> JStr {
    let r = effective_radix(radix);
    let mut b = Vec::with_capacity(66);
    if i < 0 {
        b.push(b'-');
    }
    unsigned_digits(i.unsigned_abs(), r, &mut b);
    ascii(b)
}

pub(crate) fn ascii(b: Vec<u8>) -> JStr {
    JStr::from_units(b.into_iter().map(|c| c as u16).collect())
}

pub(crate) fn unsigned_to_string(m: u64, radix: i32) -> JStr {
    let mut b = Vec::with_capacity(64);
    unsigned_digits(m, effective_radix(radix), &mut b);
    ascii(b)
}

/// The shared grammar of `Integer.parseInt` / `Long.parseLong`: an optional
/// `-` or `+`, then one or more `Character.digit(c, radix)` digits, with the
/// value in `[min, max]`.
pub(crate) fn parse_signed(s: Option<&JStr>, radix: i32, min: i64, max: i64) -> JResult<i64> {
    let s = match s {
        None => return Err(JavaException::number_format("Cannot parse null string")),
        Some(s) => s,
    };
    if radix < Character::MIN_RADIX {
        return Err(JavaException::number_format(format!(
            "radix {} less than Character.MIN_RADIX",
            radix
        )));
    }
    if radix > Character::MAX_RADIX {
        return Err(JavaException::number_format(format!(
            "radix {} greater than Character.MAX_RADIX",
            radix
        )));
    }
    let bad = || JavaException::for_input_string(s, Some(radix));
    let u = s.as_units();
    if u.is_empty() {
        return Err(bad());
    }
    let mut i = 0;
    let mut negative = false;
    if u[0] == b'-' as u16 {
        negative = true;
        i = 1;
    } else if u[0] == b'+' as u16 {
        i = 1;
    }
    if i == u.len() {
        return Err(bad());
    }
    // Accumulate the magnitude; i128 cannot overflow before the range check fires.
    let limit: i128 = if negative {
        -(min as i128)
    } else {
        max as i128
    };
    let mut acc: i128 = 0;
    for &c in &u[i..] {
        let d = Character::digit(c, radix);
        if d < 0 {
            return Err(bad());
        }
        acc = acc * radix as i128 + d as i128;
        if acc > limit {
            return Err(bad());
        }
    }
    Ok(if negative { -acc } else { acc } as i64)
}

/// `Long.toString(long)`.
pub fn toString(i: i64) -> JStr {
    signed_to_string(i, 10)
}
/// `Long.toString(long, int radix)`.
pub fn toString_radix(i: i64, radix: i32) -> JStr {
    signed_to_string(i, radix)
}
/// `Long.toUnsignedString(long)`.
pub fn toUnsignedString(i: i64) -> JStr {
    unsigned_to_string(i as u64, 10)
}
/// `Long.toUnsignedString(long, int radix)`.
pub fn toUnsignedString_radix(i: i64, radix: i32) -> JStr {
    unsigned_to_string(i as u64, radix)
}
pub fn toHexString(i: i64) -> JStr {
    unsigned_to_string(i as u64, 16)
}
pub fn toOctalString(i: i64) -> JStr {
    unsigned_to_string(i as u64, 8)
}
pub fn toBinaryString(i: i64) -> JStr {
    unsigned_to_string(i as u64, 2)
}

/// `Long.parseLong(String)`; pass `None` for a null argument.
pub fn parseLong<'a>(s: impl Into<Option<&'a JStr>>) -> JResult<i64> {
    parse_signed(s.into(), 10, MIN_VALUE, MAX_VALUE)
}
/// `Long.parseLong(String, int radix)`.
pub fn parseLong_radix<'a>(s: impl Into<Option<&'a JStr>>, radix: i32) -> JResult<i64> {
    parse_signed(s.into(), radix, MIN_VALUE, MAX_VALUE)
}
/// `Long.valueOf(String)` (same accepted grammar and messages as `parseLong`).
pub fn valueOf<'a>(s: impl Into<Option<&'a JStr>>) -> JResult<i64> {
    parseLong(s)
}
/// `Long.valueOf(String, int radix)`.
pub fn valueOf_radix<'a>(s: impl Into<Option<&'a JStr>>, radix: i32) -> JResult<i64> {
    parseLong_radix(s, radix)
}

#[inline]
pub fn compare(x: i64, y: i64) -> i32 {
    (x > y) as i32 - (x < y) as i32
}
#[inline]
pub fn compareUnsigned(x: i64, y: i64) -> i32 {
    compare(x.wrapping_add(MIN_VALUE), y.wrapping_add(MIN_VALUE))
}
#[inline]
pub fn signum(i: i64) -> i32 {
    i.signum() as i32
}
#[inline]
pub fn bitCount(i: i64) -> i32 {
    i.count_ones() as i32
}
#[inline]
pub fn highestOneBit(i: i64) -> i64 {
    if i == 0 {
        0
    } else {
        ((1u64 << 63) >> i.leading_zeros()) as i64
    }
}
#[inline]
#[allow(clippy::manual_isolate_lowest_one)] // imported code kept as verified; see status/B4J.md
pub fn lowestOneBit(i: i64) -> i64 {
    i & i.wrapping_neg()
}
#[inline]
pub fn numberOfLeadingZeros(i: i64) -> i32 {
    i.leading_zeros() as i32
}
#[inline]
pub fn numberOfTrailingZeros(i: i64) -> i32 {
    i.trailing_zeros() as i32
}
#[inline]
pub fn reverse(i: i64) -> i64 {
    i.reverse_bits()
}
#[inline]
pub fn reverseBytes(i: i64) -> i64 {
    i.swap_bytes()
}
/// `Long.rotateLeft(long, int distance)`: only the low six bits of `distance` count.
#[inline]
pub fn rotateLeft(i: i64, distance: i32) -> i64 {
    i.rotate_left((distance & 63) as u32)
}
#[inline]
pub fn rotateRight(i: i64, distance: i32) -> i64 {
    i.rotate_right((distance & 63) as u32)
}
#[inline]
pub fn hashCode(i: i64) -> i32 {
    (i ^ ((i as u64) >> 32) as i64) as i32
}
#[inline]
pub fn sum(a: i64, b: i64) -> i64 {
    a.wrapping_add(b)
}
#[inline]
pub fn max(a: i64, b: i64) -> i64 {
    a.max(b)
}
#[inline]
pub fn min(a: i64, b: i64) -> i64 {
    a.min(b)
}
/// `Long.divideUnsigned`.
pub fn divideUnsigned(dividend: i64, divisor: i64) -> JResult<i64> {
    if divisor == 0 {
        return Err(JavaException::arithmetic("/ by zero"));
    }
    Ok(((dividend as u64) / (divisor as u64)) as i64)
}
/// `Long.remainderUnsigned`.
pub fn remainderUnsigned(dividend: i64, divisor: i64) -> JResult<i64> {
    if divisor == 0 {
        return Err(JavaException::arithmetic("/ by zero"));
    }
    Ok(((dividend as u64) % (divisor as u64)) as i64)
}
