// Imported from BioCode-Commons/RuGATK 5ad05b3 staging/j2; relicensed MIT by the owner for RuPicard.
//! `Object.hashCode` and `Object.equals` as seen by hash-based collections.
//!
//! [`JavaHash`] gives the `hashCode()` that Java computes for the same value, and [`JavaEq`]
//! gives `equals()`. Both follow the Java SE 17 API specification:
//! - `Integer.hashCode()` is the value; `Short`, `Byte` and `Character` likewise (char as an unsigned
//!   16-bit value).
//! - `Long.hashCode()` is `(int)(value ^ (value >>> 32))`.
//! - `Double.hashCode()` is the `Long` hash of `doubleToLongBits(value)`: every NaN is collapsed to
//!   the canonical `0x7ff8000000000000L`, and `-0.0` and `0.0` differ. `Double.equals` compares
//!   `doubleToLongBits`, so all NaNs are equal to each other and `-0.0 != 0.0`.
//! - `Float` is the same with `floatToIntBits` (canonical NaN `0x7fc00000`).
//! - `Boolean.hashCode()` is 1231 for true and 1237 for false.
//! - `String.hashCode()` is `s[0]*31^(n-1) + ... + s[n-1]` over the UTF-16 code units, in `int`
//!   arithmetic.
//! - A `null` key (here `None`) hashes to 0, as `HashMap` treats it.
//!
//! GATK classes with their own `hashCode` implement [`JavaHash`] directly, or are wrapped in
//! [`WithHash`], which carries a hash supplied by the caller.
#![allow(non_snake_case)]

/// `Object.hashCode()` of the Java value this Rust value stands for.
pub trait JavaHash {
    fn java_hash(&self) -> i32;
}

/// `Object.equals(Object)` between two values of the same Java class.
pub trait JavaEq {
    fn java_equals(&self, other: &Self) -> bool;
}

/// `String.hashCode()` over a sequence of UTF-16 code units.
pub fn string_hash_utf16<I: IntoIterator<Item = u16>>(units: I) -> i32 {
    let mut h: i32 = 0;
    for u in units {
        h = h.wrapping_mul(31).wrapping_add(u as i32);
    }
    h
}

/// `Long.hashCode(long)`.
pub fn long_hash(v: i64) -> i32 {
    (v ^ ((v as u64) >> 32) as i64) as i32
}

/// `Double.doubleToLongBits(double)`: raw bits with every NaN collapsed to `0x7ff8000000000000`.
pub fn double_to_long_bits(v: f64) -> i64 {
    if v.is_nan() {
        0x7ff8_0000_0000_0000
    } else {
        v.to_bits() as i64
    }
}

/// `Float.floatToIntBits(float)`: raw bits with every NaN collapsed to `0x7fc00000`.
pub fn float_to_int_bits(v: f32) -> i32 {
    if v.is_nan() {
        0x7fc0_0000
    } else {
        v.to_bits() as i32
    }
}

impl JavaHash for i32 {
    fn java_hash(&self) -> i32 {
        *self
    }
}
impl JavaHash for i16 {
    fn java_hash(&self) -> i32 {
        *self as i32
    }
}
impl JavaHash for i8 {
    fn java_hash(&self) -> i32 {
        *self as i32
    }
}
impl JavaHash for u16 {
    /// `Character.hashCode()` for a UTF-16 code unit.
    fn java_hash(&self) -> i32 {
        *self as i32
    }
}
impl JavaHash for i64 {
    fn java_hash(&self) -> i32 {
        long_hash(*self)
    }
}
impl JavaHash for f64 {
    fn java_hash(&self) -> i32 {
        long_hash(double_to_long_bits(*self))
    }
}
impl JavaHash for f32 {
    fn java_hash(&self) -> i32 {
        float_to_int_bits(*self)
    }
}
impl JavaHash for bool {
    fn java_hash(&self) -> i32 {
        if *self { 1231 } else { 1237 }
    }
}
impl JavaHash for char {
    /// `Character.hashCode()`. A Java `char` is one UTF-16 unit; a supplementary `char` here is
    /// hashed as its code point, which is what `Integer` code point keys would give. Use `u16` for
    /// exact `Character` semantics on surrogates.
    fn java_hash(&self) -> i32 {
        *self as u32 as i32
    }
}
impl JavaHash for str {
    fn java_hash(&self) -> i32 {
        string_hash_utf16(self.encode_utf16())
    }
}
impl JavaHash for String {
    fn java_hash(&self) -> i32 {
        self.as_str().java_hash()
    }
}
impl JavaHash for [u16] {
    /// `String.hashCode()` of the string with these UTF-16 code units.
    fn java_hash(&self) -> i32 {
        string_hash_utf16(self.iter().copied())
    }
}
impl<T: JavaHash + ?Sized> JavaHash for &T {
    fn java_hash(&self) -> i32 {
        (**self).java_hash()
    }
}
impl<T: JavaHash + ?Sized> JavaHash for Box<T> {
    fn java_hash(&self) -> i32 {
        (**self).java_hash()
    }
}
impl<T: JavaHash + ?Sized> JavaHash for std::rc::Rc<T> {
    fn java_hash(&self) -> i32 {
        (**self).java_hash()
    }
}
impl<T: JavaHash + ?Sized> JavaHash for std::sync::Arc<T> {
    fn java_hash(&self) -> i32 {
        (**self).java_hash()
    }
}
impl<T: JavaHash> JavaHash for Option<T> {
    /// `None` is a `null` key, which `HashMap` hashes to 0.
    fn java_hash(&self) -> i32 {
        match self {
            Some(v) => v.java_hash(),
            None => 0,
        }
    }
}

macro_rules! eq_by_partial_eq {
    ($($t:ty),*) => {$(
        impl JavaEq for $t {
            fn java_equals(&self, other: &Self) -> bool {
                self == other
            }
        }
    )*};
}
eq_by_partial_eq!(
    i8,
    i16,
    i32,
    i64,
    u16,
    u32,
    u64,
    usize,
    bool,
    char,
    str,
    String,
    [u16]
);

impl JavaEq for f64 {
    /// `Double.equals`: compares `doubleToLongBits`.
    fn java_equals(&self, other: &Self) -> bool {
        double_to_long_bits(*self) == double_to_long_bits(*other)
    }
}
impl JavaEq for f32 {
    /// `Float.equals`: compares `floatToIntBits`.
    fn java_equals(&self, other: &Self) -> bool {
        float_to_int_bits(*self) == float_to_int_bits(*other)
    }
}
impl<T: JavaEq + ?Sized> JavaEq for &T {
    fn java_equals(&self, other: &Self) -> bool {
        (**self).java_equals(*other)
    }
}
impl<T: JavaEq + ?Sized> JavaEq for Box<T> {
    fn java_equals(&self, other: &Self) -> bool {
        (**self).java_equals(other)
    }
}
impl<T: JavaEq + ?Sized> JavaEq for std::rc::Rc<T> {
    fn java_equals(&self, other: &Self) -> bool {
        (**self).java_equals(other)
    }
}
impl<T: JavaEq + ?Sized> JavaEq for std::sync::Arc<T> {
    fn java_equals(&self, other: &Self) -> bool {
        (**self).java_equals(other)
    }
}
impl<T: JavaEq> JavaEq for Option<T> {
    fn java_equals(&self, other: &Self) -> bool {
        match (self, other) {
            (Some(a), Some(b)) => a.java_equals(b),
            (None, None) => true,
            _ => false,
        }
    }
}

/// A key whose `hashCode()` is supplied by the caller (for GATK classes whose `hashCode` is ported
/// separately). Equality is the wrapped value's `JavaEq`; the caller must keep the hash consistent
/// with it, as Java requires.
#[derive(Clone, Debug)]
pub struct WithHash<T> {
    pub hash: i32,
    pub value: T,
}

impl<T> WithHash<T> {
    pub fn new(hash: i32, value: T) -> Self {
        WithHash { hash, value }
    }
}
impl<T> JavaHash for WithHash<T> {
    fn java_hash(&self) -> i32 {
        self.hash
    }
}
impl<T: JavaEq> JavaEq for WithHash<T> {
    fn java_equals(&self, other: &Self) -> bool {
        self.value.java_equals(&other.value)
    }
}

// B4J addition (an integration item of RuGATK's handoff): a J1 string is a J2 key.
impl JavaHash for crate::java::lang::j_str::JStr {
    /// `String.hashCode()`.
    fn java_hash(&self) -> i32 {
        self.hashCode()
    }
}
impl JavaEq for crate::java::lang::j_str::JStr {
    /// `String.equals(Object)` with a `String` argument: equal code units.
    fn java_equals(&self, other: &Self) -> bool {
        self.as_units() == other.as_units()
    }
}
