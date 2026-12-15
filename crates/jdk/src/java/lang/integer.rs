// Imported from BioCode-Commons/RuGATK 5ad05b3 staging/j1; relicensed MIT by the owner for RuPicard.
//! `java.lang.Integer`.
#![allow(non_snake_case)]

use super::j_str::JStr;
use super::long::{parse_signed, signed_to_string, unsigned_to_string};
use super::throwable::{JResult, JavaException};

pub const MIN_VALUE: i32 = i32::MIN;
pub const MAX_VALUE: i32 = i32::MAX;
pub const SIZE: i32 = 32;
pub const BYTES: i32 = 4;

/// `Integer.toString(int)`.
pub fn toString(i: i32) -> JStr {
    signed_to_string(i as i64, 10)
}
/// `Integer.toString(int, int radix)`; an out-of-range radix means 10.
pub fn toString_radix(i: i32, radix: i32) -> JStr {
    signed_to_string(i as i64, radix)
}
/// `Integer.toUnsignedString(int)`.
pub fn toUnsignedString(i: i32) -> JStr {
    unsigned_to_string(i as u32 as u64, 10)
}
/// `Integer.toUnsignedString(int, int radix)`.
pub fn toUnsignedString_radix(i: i32, radix: i32) -> JStr {
    unsigned_to_string(i as u32 as u64, radix)
}
pub fn toHexString(i: i32) -> JStr {
    unsigned_to_string(i as u32 as u64, 16)
}
pub fn toOctalString(i: i32) -> JStr {
    unsigned_to_string(i as u32 as u64, 8)
}
pub fn toBinaryString(i: i32) -> JStr {
    unsigned_to_string(i as u32 as u64, 2)
}

/// `Integer.parseInt(String)`; pass `None` for a null argument.
pub fn parseInt<'a>(s: impl Into<Option<&'a JStr>>) -> JResult<i32> {
    parse_signed(s.into(), 10, MIN_VALUE as i64, MAX_VALUE as i64).map(|v| v as i32)
}
/// `Integer.parseInt(String, int radix)`.
pub fn parseInt_radix<'a>(s: impl Into<Option<&'a JStr>>, radix: i32) -> JResult<i32> {
    parse_signed(s.into(), radix, MIN_VALUE as i64, MAX_VALUE as i64).map(|v| v as i32)
}
/// `Integer.valueOf(String)`.
pub fn valueOf<'a>(s: impl Into<Option<&'a JStr>>) -> JResult<i32> {
    parseInt(s)
}
/// `Integer.valueOf(String, int radix)`.
pub fn valueOf_radix<'a>(s: impl Into<Option<&'a JStr>>, radix: i32) -> JResult<i32> {
    parseInt_radix(s, radix)
}

#[inline]
pub fn compare(x: i32, y: i32) -> i32 {
    (x > y) as i32 - (x < y) as i32
}
#[inline]
pub fn compareUnsigned(x: i32, y: i32) -> i32 {
    compare(x.wrapping_add(MIN_VALUE), y.wrapping_add(MIN_VALUE))
}
#[inline]
pub fn signum(i: i32) -> i32 {
    i.signum()
}
#[inline]
pub fn bitCount(i: i32) -> i32 {
    i.count_ones() as i32
}
#[inline]
pub fn highestOneBit(i: i32) -> i32 {
    if i == 0 {
        0
    } else {
        ((1u32 << 31) >> i.leading_zeros()) as i32
    }
}
#[inline]
#[allow(clippy::manual_isolate_lowest_one)] // imported code kept as verified; see status/B4J.md
pub fn lowestOneBit(i: i32) -> i32 {
    i & i.wrapping_neg()
}
#[inline]
pub fn numberOfLeadingZeros(i: i32) -> i32 {
    i.leading_zeros() as i32
}
#[inline]
pub fn numberOfTrailingZeros(i: i32) -> i32 {
    i.trailing_zeros() as i32
}
#[inline]
pub fn reverse(i: i32) -> i32 {
    i.reverse_bits()
}
#[inline]
pub fn reverseBytes(i: i32) -> i32 {
    i.swap_bytes()
}
/// `Integer.rotateLeft(int, int distance)`: only the low five bits of `distance` count.
#[inline]
pub fn rotateLeft(i: i32, distance: i32) -> i32 {
    i.rotate_left((distance & 31) as u32)
}
#[inline]
pub fn rotateRight(i: i32, distance: i32) -> i32 {
    i.rotate_right((distance & 31) as u32)
}
#[inline]
pub fn hashCode(i: i32) -> i32 {
    i
}
#[inline]
pub fn sum(a: i32, b: i32) -> i32 {
    a.wrapping_add(b)
}
#[inline]
pub fn max(a: i32, b: i32) -> i32 {
    a.max(b)
}
#[inline]
pub fn min(a: i32, b: i32) -> i32 {
    a.min(b)
}
#[inline]
pub fn toUnsignedLong(i: i32) -> i64 {
    i as u32 as i64
}
pub fn divideUnsigned(dividend: i32, divisor: i32) -> JResult<i32> {
    if divisor == 0 {
        return Err(JavaException::arithmetic("/ by zero"));
    }
    Ok(((dividend as u32) / (divisor as u32)) as i32)
}
pub fn remainderUnsigned(dividend: i32, divisor: i32) -> JResult<i32> {
    if divisor == 0 {
        return Err(JavaException::arithmetic("/ by zero"));
    }
    Ok(((dividend as u32) % (divisor as u32)) as i32)
}
