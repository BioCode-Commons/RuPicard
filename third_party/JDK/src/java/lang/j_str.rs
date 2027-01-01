// Imported from BioCode-Commons/RuGATK 5ad05b3 staging/j1; relicensed MIT by the owner for RuPicard.
//! `java.lang.String` as a sequence of UTF-16 code units.
//!
//! [`JStr`] holds exactly what a Java `String` holds, including lone
//! surrogates. Indexes and lengths are Java `int`s (`i32`) so that negative
//! and out-of-range arguments behave as in Java. Methods keep their Java
//! names; overloads carry a suffix naming the parameter shape.
//!
//! Exception messages that depend on the JVM's compact-string coder (for
//! example `charAt`) follow the default `-XX:+CompactStrings` behaviour: a
//! string whose code units are all <= U+00FF is Latin-1 coded, any other
//! string is UTF-16 coded.
#![allow(non_snake_case)]

use std::fmt;

use super::character as Character;
use super::throwable::{JResult, JavaException, STRING_INDEX_OUT_OF_BOUNDS_EXCEPTION};

/// A Java string: a sequence of UTF-16 code units.
#[derive(Clone, Default, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct JStr {
    v: Vec<u16>,
}

/// A lone surrogate prevented conversion to a Rust `String`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct LoneSurrogate {
    /// Index of the offending code unit.
    pub index: usize,
    pub unit: u16,
}

impl fmt::Display for LoneSurrogate {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            f,
            "lone surrogate U+{:04X} at index {}",
            self.unit, self.index
        )
    }
}
impl std::error::Error for LoneSurrogate {}

fn sioobe(msg: String) -> JavaException {
    JavaException::new(STRING_INDEX_OUT_OF_BOUNDS_EXCEPTION, msg)
}

impl JStr {
    // ----------------------------------------------------------------
    // Construction and conversion
    // ----------------------------------------------------------------

    pub const fn new() -> Self {
        JStr { v: Vec::new() }
    }

    pub fn from_units(v: Vec<u16>) -> Self {
        JStr { v }
    }

    pub fn from_slice(v: &[u16]) -> Self {
        JStr { v: v.to_vec() }
    }

    pub fn as_units(&self) -> &[u16] {
        &self.v
    }

    pub fn into_units(self) -> Vec<u16> {
        self.v
    }

    /// Lossless conversion to a Rust `String`; fails on a lone surrogate.
    pub fn to_rust_string(&self) -> Result<String, LoneSurrogate> {
        let mut out = String::with_capacity(self.v.len());
        for (i, r) in char::decode_utf16(self.v.iter().copied()).enumerate() {
            match r {
                Ok(c) => out.push(c),
                Err(e) => {
                    // decode_utf16 yields one item per scalar; recompute the unit index.
                    let idx = self.unit_index_of_scalar(i);
                    return Err(LoneSurrogate {
                        index: idx,
                        unit: e.unpaired_surrogate(),
                    });
                }
            }
        }
        Ok(out)
    }

    fn unit_index_of_scalar(&self, scalar: usize) -> usize {
        let mut i = 0usize;
        let mut k = 0usize;
        while i < self.v.len() {
            if k == scalar {
                return i;
            }
            if Character::isHighSurrogate(self.v[i])
                && i + 1 < self.v.len()
                && Character::isLowSurrogate(self.v[i + 1])
            {
                i += 2;
            } else {
                i += 1;
            }
            k += 1;
        }
        i
    }

    /// Conversion to a Rust `String`, replacing lone surrogates with U+FFFD.
    pub fn to_string_lossy(&self) -> String {
        String::from_utf16_lossy(&self.v)
    }

    pub fn push_str(&mut self, s: &str) {
        self.v.extend(s.encode_utf16());
    }

    pub fn push_jstr(&mut self, s: &JStr) {
        self.v.extend_from_slice(&s.v);
    }

    pub fn push_unit(&mut self, c: u16) {
        self.v.push(c);
    }

    /// Appends `String.valueOf(x)`, i.e. Java's `s + x`.
    pub fn push_value<T: JavaValueOf + ?Sized>(&mut self, x: &T) {
        x.append_java_string(self);
    }

    /// Java `s + x` for any supported operand (`s` itself is never null here).
    pub fn plus<T: JavaValueOf + ?Sized>(&self, x: &T) -> JStr {
        let mut r = self.clone();
        x.append_java_string(&mut r);
        r
    }

    /// `String.valueOf(int)`.
    pub fn valueOf_int(i: i32) -> JStr {
        JStr::from(i.to_string())
    }

    /// Whether every code unit is <= U+00FF (the JVM stores it Latin-1 coded).
    fn is_latin1(&self) -> bool {
        self.v.iter().all(|&c| c <= 0xFF)
    }

    // ----------------------------------------------------------------
    // java.lang.String API
    // ----------------------------------------------------------------

    #[inline]
    pub fn length(&self) -> i32 {
        self.v.len() as i32
    }

    #[inline]
    pub fn isEmpty(&self) -> bool {
        self.v.is_empty()
    }

    /// `charAt(int)`.
    pub fn charAt(&self, index: i32) -> JResult<u16> {
        if index >= 0 && (index as usize) < self.v.len() {
            Ok(self.v[index as usize])
        } else if self.is_latin1() {
            Err(sioobe(format!("String index out of range: {}", index)))
        } else {
            Err(sioobe(format!("index {}, length {}", index, self.v.len())))
        }
    }

    /// `substring(int beginIndex)`.
    pub fn substring(&self, begin: i32) -> JResult<JStr> {
        self.substring_range(begin, self.length())
    }

    /// `substring(int beginIndex, int endIndex)`.
    pub fn substring_range(&self, begin: i32, end: i32) -> JResult<JStr> {
        let len = self.length();
        if begin < 0 || begin > end || end > len {
            return Err(sioobe(format!(
                "begin {}, end {}, length {}",
                begin, end, len
            )));
        }
        Ok(JStr::from_slice(&self.v[begin as usize..end as usize]))
    }

    /// `indexOf(int ch)`.
    pub fn indexOf_char(&self, ch: i32) -> i32 {
        self.indexOf_char_from(ch, 0)
    }

    /// `indexOf(int ch, int fromIndex)`.
    #[allow(clippy::needless_range_loop)] // imported code kept as verified; see status/B4J.md
    fn indexOf_char_from(&self, ch: i32, from: i32) -> i32 {
        let n = self.v.len();
        let from = if from < 0 { 0 } else { from as usize };
        if from >= n {
            return -1;
        }
        if Character::isBmpCodePoint(ch) {
            let c = ch as u16;
            for i in from..n {
                if self.v[i] == c {
                    return i as i32;
                }
            }
        } else if Character::isValidCodePoint(ch) {
            let (h, l) = (Character::highSurrogate(ch), Character::lowSurrogate(ch));
            for i in from..n.saturating_sub(1) {
                if self.v[i] == h && self.v[i + 1] == l {
                    return i as i32;
                }
            }
        }
        -1
    }

    /// `lastIndexOf(int ch)`.
    pub fn lastIndexOf_char(&self, ch: i32) -> i32 {
        self.lastIndexOf_char_from(ch, self.length() - 1)
    }

    /// `lastIndexOf(int ch, int fromIndex)`.
    fn lastIndexOf_char_from(&self, ch: i32, from: i32) -> i32 {
        let n = self.v.len() as i64;
        if from < 0 || n == 0 {
            return -1;
        }
        let start = std::cmp::min(from as i64, n - 1) as usize;
        if Character::isBmpCodePoint(ch) {
            let c = ch as u16;
            for i in (0..=start).rev() {
                if self.v[i] == c {
                    return i as i32;
                }
            }
        } else if Character::isValidCodePoint(ch) {
            let (h, l) = (Character::highSurrogate(ch), Character::lowSurrogate(ch));
            let start = std::cmp::min(start, self.v.len().saturating_sub(2));
            if self.v.len() < 2 {
                return -1;
            }
            for i in (0..=start).rev() {
                if self.v[i] == h && self.v[i + 1] == l {
                    return i as i32;
                }
            }
        }
        -1
    }

    #[inline]
    fn region_eq(&self, at: usize, other: &[u16]) -> bool {
        at + other.len() <= self.v.len() && &self.v[at..at + other.len()] == other
    }

    /// `indexOf(String str)`.
    fn indexOf(&self, s: &JStr) -> i32 {
        self.indexOf_from(s, 0)
    }

    /// `indexOf(String str, int fromIndex)`: the smallest k with
    /// `k >= min(fromIndex, length())` and `startsWith(str, k)`, or -1.
    fn indexOf_from(&self, s: &JStr, from: i32) -> i32 {
        let n = self.v.len() as i64;
        let m = s.v.len() as i64;
        let lo = std::cmp::max(0, std::cmp::min(from as i64, n));
        let mut k = lo;
        while k + m <= n {
            if self.region_eq(k as usize, &s.v) {
                return k as i32;
            }
            k += 1;
        }
        -1
    }

    /// `contains(CharSequence)`.
    pub fn contains(&self, s: &JStr) -> bool {
        self.indexOf(s) >= 0
    }

    /// `startsWith(String prefix)`.
    pub fn startsWith(&self, prefix: &JStr) -> bool {
        self.startsWith_offset(prefix, 0)
    }

    /// `startsWith(String prefix, int toffset)`.
    fn startsWith_offset(&self, prefix: &JStr, toffset: i32) -> bool {
        if toffset < 0 || toffset as i64 > self.v.len() as i64 - prefix.v.len() as i64 {
            return false;
        }
        self.region_eq(toffset as usize, &prefix.v)
    }

    /// `endsWith(String suffix)`.
    pub fn endsWith(&self, suffix: &JStr) -> bool {
        self.startsWith_offset(suffix, self.length() - suffix.length())
    }

    /// `equals(Object)` with a String or null argument.
    #[allow(clippy::unnecessary_map_or)] // imported code kept as verified; see status/B4J.md
    pub fn equals(&self, other: Option<&JStr>) -> bool {
        other.map_or(false, |o| self.v == o.v)
    }

    /// `hashCode()`: s[0]*31^(n-1) + ... + s[n-1], in int arithmetic.
    pub fn hashCode(&self) -> i32 {
        let mut h: i32 = 0;
        for &c in &self.v {
            h = h.wrapping_mul(31).wrapping_add(c as i32);
        }
        h
    }

    /// `equalsIgnoreCase(String)`; `None` when a JVM case-mapping call is needed.
    pub fn equalsIgnoreCase(&self, other: Option<&JStr>) -> Option<bool> {
        let o = match other {
            None => return Some(false),
            Some(o) => o,
        };
        if o.v.len() != self.v.len() {
            return Some(false);
        }
        for (&a, &b) in self.v.iter().zip(o.v.iter()) {
            if a != b && Character::fold_latin1(a)? != Character::fold_latin1(b)? {
                return Some(false);
            }
        }
        Some(true)
    }

    /// `toUpperCase(Locale.ROOT)` (and `toUpperCase()` under a non-Turkic
    /// default locale) for pure-ASCII strings; `None` otherwise (JVM call).
    pub fn toUpperCase_ascii(&self) -> Option<JStr> {
        self.v
            .iter()
            .map(|&c| Character::toUpperCase(c))
            .collect::<Option<Vec<u16>>>()
            .map(JStr::from_units)
    }

    /// `trim()`: strips leading and trailing code units <= U+0020.
    pub fn trim(&self) -> JStr {
        let v = &self.v;
        let mut a = 0;
        let mut b = v.len();
        while a < b && v[a] <= 0x20 {
            a += 1;
        }
        while b > a && v[b - 1] <= 0x20 {
            b -= 1;
        }
        JStr::from_slice(&v[a..b])
    }
}

/// Operands of the Phase 1a string-concatenation recipes (`StringConcatFactory`, J1 rows):
/// `int`, `long`, `byte`, `char` (`u16`), `String` and `Integer`/`Long` boxes, where a null
/// operand (`None`) gives `"null"`. Not `String.valueOf(Object)`, which is not a J1 member.
pub trait JavaValueOf {
    fn append_java_string(&self, out: &mut JStr);
}

impl JavaValueOf for i32 {
    fn append_java_string(&self, out: &mut JStr) {
        out.push_str(&self.to_string());
    }
}
impl JavaValueOf for i64 {
    fn append_java_string(&self, out: &mut JStr) {
        out.push_str(&self.to_string());
    }
}
impl JavaValueOf for i8 {
    fn append_java_string(&self, out: &mut JStr) {
        out.push_str(&self.to_string());
    }
}
/// Java `char`.
impl JavaValueOf for u16 {
    fn append_java_string(&self, out: &mut JStr) {
        out.push_unit(*self);
    }
}
impl JavaValueOf for JStr {
    fn append_java_string(&self, out: &mut JStr) {
        out.push_jstr(self);
    }
}
impl JavaValueOf for str {
    fn append_java_string(&self, out: &mut JStr) {
        out.push_str(self);
    }
}
/// A nullable String: `None` is `"null"`.
impl<T: JavaValueOf> JavaValueOf for Option<T> {
    fn append_java_string(&self, out: &mut JStr) {
        match self {
            Some(x) => x.append_java_string(out),
            None => out.push_str("null"),
        }
    }
}
impl<T: JavaValueOf + ?Sized> JavaValueOf for &T {
    fn append_java_string(&self, out: &mut JStr) {
        (**self).append_java_string(out)
    }
}

impl From<&str> for JStr {
    fn from(s: &str) -> Self {
        JStr {
            v: s.encode_utf16().collect(),
        }
    }
}
impl From<String> for JStr {
    fn from(s: String) -> Self {
        JStr::from(s.as_str())
    }
}
impl From<&String> for JStr {
    fn from(s: &String) -> Self {
        JStr::from(s.as_str())
    }
}
impl From<Vec<u16>> for JStr {
    fn from(v: Vec<u16>) -> Self {
        JStr { v }
    }
}
impl From<&[u16]> for JStr {
    fn from(v: &[u16]) -> Self {
        JStr { v: v.to_vec() }
    }
}
impl TryFrom<&JStr> for String {
    type Error = LoneSurrogate;
    fn try_from(s: &JStr) -> Result<String, LoneSurrogate> {
        s.to_rust_string()
    }
}
impl PartialEq<str> for JStr {
    fn eq(&self, other: &str) -> bool {
        self.v.iter().copied().eq(other.encode_utf16())
    }
}
impl PartialEq<&str> for JStr {
    fn eq(&self, other: &&str) -> bool {
        self == *other
    }
}

/// Lossy display (lone surrogates shown as U+FFFD).
impl fmt::Display for JStr {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        for r in char::decode_utf16(self.v.iter().copied()) {
            fmt::Write::write_char(f, r.unwrap_or('\u{FFFD}'))?;
        }
        Ok(())
    }
}

/// Debug shows a quoted string with lone surrogates as `\u{DXXX}`.
impl fmt::Debug for JStr {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str("\"")?;
        for r in char::decode_utf16(self.v.iter().copied()) {
            match r {
                Ok(c) => write!(f, "{}", c.escape_debug())?,
                Err(e) => write!(f, "\\u{{{:04X}}}", e.unpaired_surrogate())?,
            }
        }
        f.write_str("\"")
    }
}
