// Imported from BioCode-Commons/RuGATK 5ad05b3 staging/j1; relicensed MIT by the owner for RuPicard.
//! `java.lang.Byte`.
#![allow(non_snake_case)]

use super::j_str::JStr;
use super::long::{parse_signed, signed_to_string};
use super::throwable::{JResult, JavaException};

pub const MIN_VALUE: i8 = i8::MIN;
pub const MAX_VALUE: i8 = i8::MAX;
pub const SIZE: i32 = 8;
pub const BYTES: i32 = 1;

/// `Byte.toString(i8)`.
pub fn toString(v: i8) -> JStr {
    signed_to_string(v as i64, 10)
}

/// `Byte.parseByte(String, int radix)`: `Integer.parseInt` (whose exceptions
/// propagate unchanged), then a range check.
pub fn parseByte_radix<'a>(s: impl Into<Option<&'a JStr>>, radix: i32) -> JResult<i8> {
    let s = s.into();
    let i = parse_signed(s, radix, i32::MIN as i64, i32::MAX as i64)?;
    if i < MIN_VALUE as i64 || i > MAX_VALUE as i64 {
        let mut m = JStr::from("Value out of range. Value:\"");
        m.push_jstr(s.expect("parsed"));
        m.push_str(&format!("\" Radix:{}", radix));
        return Err(JavaException::number_format(m));
    }
    Ok(i as i8)
}
/// `Byte.parseByte(String)`.
pub fn parseByte<'a>(s: impl Into<Option<&'a JStr>>) -> JResult<i8> {
    parseByte_radix(s, 10)
}
/// `Byte.valueOf(String)`.
pub fn valueOf<'a>(s: impl Into<Option<&'a JStr>>) -> JResult<i8> {
    parseByte_radix(s, 10)
}
/// `Byte.valueOf(String, int radix)`.
pub fn valueOf_radix<'a>(s: impl Into<Option<&'a JStr>>, radix: i32) -> JResult<i8> {
    parseByte_radix(s, radix)
}
/// `Byte.compare(x, y)` = `x - y`.
#[inline]
pub fn compare(x: i8, y: i8) -> i32 {
    x as i32 - y as i32
}
#[inline]
pub fn hashCode(v: i8) -> i32 {
    v as i32
}
#[inline]
pub fn toUnsignedInt(v: i8) -> i32 {
    v as u8 as i32
}
#[inline]
pub fn toUnsignedLong(v: i8) -> i64 {
    v as u8 as i64
}
#[inline]
pub fn compareUnsigned(x: i8, y: i8) -> i32 {
    toUnsignedInt(x) - toUnsignedInt(y)
}
