// Imported from BioCode-Commons/RuGATK 5ad05b3 staging/j1; relicensed MIT by the owner for RuPicard.
//! JLS primitive narrowing conversion semantics (JLS 5.1.3).
#![allow(non_snake_case)]

/// `(int) d`: truncation toward zero, NaN to 0, saturating (JLS 5.1.3).
#[inline]
pub fn d2i(d: f64) -> i32 {
    d as i32
}
/// `(long) d`.
#[inline]
pub fn d2l(d: f64) -> i64 {
    d as i64
}
/// `(int) f`.
#[inline]
pub fn f2i(f: f32) -> i32 {
    f as i32
}
/// `(long) f`.
#[inline]
pub fn f2l(f: f32) -> i64 {
    f as i64
}
/// `(float) d`: round to nearest-even.
#[inline]
pub fn d2f(d: f64) -> f32 {
    d as f32
}
/// `(float) l`: round to nearest-even (a single rounding).
#[inline]
pub fn l2f(l: i64) -> f32 {
    l as f32
}
/// `(short) i`.
#[inline]
pub fn i2s(i: i32) -> i16 {
    i as i16
}
/// `(byte) i`.
#[inline]
pub fn i2b(i: i32) -> i8 {
    i as i8
}
