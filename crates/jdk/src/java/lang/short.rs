// Imported from BioCode-Commons/RuGATK 5ad05b3 staging/j1; relicensed MIT by the owner for RuPicard.
//! `java.lang.Short`.
#![allow(non_snake_case)]

use super::j_str::JStr;
use super::long::{parse_signed, signed_to_string};
use super::throwable::{JResult, JavaException};

pub const MIN_VALUE: i16 = i16::MIN;
pub const MAX_VALUE: i16 = i16::MAX;
pub const SIZE: i32 = 16;
pub const BYTES: i32 = 2;

/// `Short.toString(i16)`.
pub fn toString(v: i16) -> JStr {
    signed_to_string(v as i64, 10)
}

/// `Short.parseShort(String, int radix)`: `Integer.parseInt` (whose exceptions
/// propagate unchanged), then a range check.
pub fn parseShort_radix<'a>(s: impl Into<Option<&'a JStr>>, radix: i32) -> JResult<i16> {
    let s = s.into();
    let i = parse_signed(s, radix, i32::MIN as i64, i32::MAX as i64)?;
    if i < MIN_VALUE as i64 || i > MAX_VALUE as i64 {
        let mut m = JStr::from("Value out of range. Value:\"");
        m.push_jstr(s.expect("parsed"));
        m.push_str(&format!("\" Radix:{}", radix));
        return Err(JavaException::number_format(m));
    }
    Ok(i as i16)
}
/// `Short.parseShort(String)`.
pub fn parseShort<'a>(s: impl Into<Option<&'a JStr>>) -> JResult<i16> {
    parseShort_radix(s, 10)
}
/// `Short.valueOf(String)`.
pub fn valueOf<'a>(s: impl Into<Option<&'a JStr>>) -> JResult<i16> {
    parseShort_radix(s, 10)
}
/// `Short.valueOf(String, int radix)`.
pub fn valueOf_radix<'a>(s: impl Into<Option<&'a JStr>>, radix: i32) -> JResult<i16> {
    parseShort_radix(s, radix)
}
/// `Short.compare(x, y)` = `x - y`.
#[inline]
pub fn compare(x: i16, y: i16) -> i32 {
    x as i32 - y as i32
}
#[inline]
pub fn hashCode(v: i16) -> i32 {
    v as i32
}
#[inline]
pub fn toUnsignedInt(v: i16) -> i32 {
    v as u16 as i32
}
#[inline]
pub fn toUnsignedLong(v: i16) -> i64 {
    v as u16 as i64
}
#[inline]
pub fn reverseBytes(v: i16) -> i16 {
    v.swap_bytes()
}
#[inline]
pub fn compareUnsigned(x: i16, y: i16) -> i32 {
    toUnsignedInt(x) - toUnsignedInt(y)
}
