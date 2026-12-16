// Imported from BioCode-Commons/RuGATK 5ad05b3 staging/j1; relicensed MIT by the owner for RuPicard.
//! `java.lang.Integer`.
#![allow(non_snake_case)]

use super::j_str::JStr;
use super::long::{parse_signed, signed_to_string};
use super::throwable::JResult;

pub(crate) const MIN_VALUE: i32 = i32::MIN;
pub(crate) const MAX_VALUE: i32 = i32::MAX;

/// `Integer.toString(int)`.
pub fn toString(i: i32) -> JStr {
    signed_to_string(i as i64, 10)
}

/// `Integer.parseInt(String)`; pass `None` for a null argument.
pub fn parseInt<'a>(s: impl Into<Option<&'a JStr>>) -> JResult<i32> {
    parse_signed(s.into(), 10, MIN_VALUE as i64, MAX_VALUE as i64).map(|v| v as i32)
}

#[inline]
pub fn compare(x: i32, y: i32) -> i32 {
    (x > y) as i32 - (x < y) as i32
}
#[inline]
pub fn sum(a: i32, b: i32) -> i32 {
    a.wrapping_add(b)
}
