// Imported from BioCode-Commons/RuGATK 5ad05b3 staging/j2; relicensed MIT by the owner for RuPicard.
//! `Object.hashCode` and `Object.equals` as seen by hash-based collections.
//!
//! [`JavaHash`] gives the `hashCode()` that Java computes for the same value, and [`JavaEq`]
//! gives `equals()`. Both follow the Java SE 17 API specification:
//! - `Integer.hashCode()` is the value.
//! - `String.hashCode()` is `s[0]*31^(n-1) + ... + s[n-1]` over the UTF-16 code units, in `int`
//!   arithmetic.
//! - A `null` key (here `None`) hashes to 0, as `HashMap` treats it.
//!
//! Picard classes with their own `hashCode` implement [`JavaHash`] directly in their port.
//!
//! Only the key classes of the Phase 1a J2 rows are implemented here (`Integer`, `String`); the
//! RuGATK impls for `Byte`, `Short`, `Character`, `Long`, `Float`, `Double` and `Boolean` were
//! removed in the B4J fix round (Astra M3/M4).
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
pub(crate) fn string_hash_utf16<I: IntoIterator<Item = u16>>(units: I) -> i32 {
    let mut h: i32 = 0;
    for u in units {
        h = h.wrapping_mul(31).wrapping_add(u as i32);
    }
    h
}

impl JavaHash for i32 {
    fn java_hash(&self) -> i32 {
        *self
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

// Written out (B4J fix round 3, lead ruling L24: no macro in the jdk crate emits impl items).
impl JavaEq for i32 {
    fn java_equals(&self, other: &Self) -> bool {
        self == other
    }
}
impl JavaEq for str {
    fn java_equals(&self, other: &Self) -> bool {
        self == other
    }
}
impl JavaEq for String {
    fn java_equals(&self, other: &Self) -> bool {
        self == other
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
