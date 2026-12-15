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
use super::throwable::{
    JResult, JavaException, JdkUnsupported, STRING_INDEX_OUT_OF_BOUNDS_EXCEPTION,
};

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

    /// `String.join(CharSequence delimiter, Iterable elements)` and
    /// `String.join(CharSequence delimiter, CharSequence... elements)`; a null element (`None`)
    /// contributes `"null"`. The caller owns the collection and passes it as a slice (B4J fix
    /// round 3, Astra r3 #4/#5): an `Iterable` is collected at the call site, exactly once.
    ///
    /// Stock Java 17 throws `OutOfMemoryError` whatever the heap when the result's compact-string
    /// byte length (code units, doubled if any unit of the delimiter or the elements is above
    /// U+00FF) exceeds `Integer.MAX_VALUE - 2` (black-box probe, Temurin 17.0.21.1; B4J fix round
    /// M2). That is a strict failure here ([`JdkUnsupported::StringTooLong`], exit 70), found in
    /// one pass over the slice with checked arithmetic that allocates nothing, before the result
    /// is built. Below the limit, a JVM can still run out of heap; heap exhaustion is not modelled.
    pub fn join(delimiter: &JStr, elements: &[Option<&JStr>]) -> Result<JStr, JdkUnsupported> {
        let units = match join_units(delimiter, elements) {
            Some(u) => u,
            None => return Err(JdkUnsupported::StringTooLong.raise()),
        };
        let mut r = Vec::with_capacity(units);
        for (i, p) in elements.iter().enumerate() {
            if i > 0 {
                r.extend_from_slice(&delimiter.v);
            }
            r.extend_from_slice(p.map_or(JOIN_NULL, |s| s.as_units()));
        }
        debug_assert_eq!(r.len(), units);
        Ok(JStr { v: r })
    }
}

const JOIN_NULL: &[u16] = &[b'n' as u16, b'u' as u16, b'l' as u16, b'l' as u16];
/// The largest compact-string byte length `String.join` produces on Temurin 17.
const JOIN_MAX_BYTES: u64 = (i32::MAX - 2) as u64;

/// The code-unit length of `String.join(delimiter, parts)`, or `None` when its compact-string byte
/// length would exceed [`JOIN_MAX_BYTES`]. One pass, checked arithmetic, allocates nothing, stops
/// as soon as the units alone are over the limit.
fn join_units(delimiter: &JStr, parts: &[Option<&JStr>]) -> Option<usize> {
    let d = delimiter.v.len() as u64;
    let (mut units, mut wide) = (0u64, false);
    for (i, p) in parts.iter().enumerate() {
        let u = p.map_or(JOIN_NULL, |s| s.as_units());
        if i > 0 {
            units = units.checked_add(d)?;
        }
        units = units.checked_add(u.len() as u64)?;
        if units > JOIN_MAX_BYTES {
            return None;
        }
        wide = wide || u.iter().any(|&c| c > 0xFF);
    }
    wide = wide || (parts.len() > 1 && !delimiter.is_latin1());
    let bytes = if wide { units.checked_mul(2)? } else { units };
    if bytes > JOIN_MAX_BYTES {
        return None;
    }
    usize::try_from(units).ok()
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

#[cfg(test)]
mod tests {
    use super::*;

    fn j(s: &str) -> JStr {
        JStr::from(s)
    }

    /// Astra M2: `String.join("a".repeat(65536), Collections.nCopies(32769, ""))` is 2^31 Latin-1
    /// bytes; Java 17 throws OutOfMemoryError at once. Here a strict failure, before allocating.
    #[test]
    fn join_over_the_vm_limit_is_strict() {
        let before = JdkUnsupported::StringTooLong.occurrences();
        let d = JStr::from_units(vec![b'a' as u16; 65536]);
        let e = JStr::new();
        assert_eq!(
            JStr::join(&d, &vec![Some(&e); 32769]),
            Err(JdkUnsupported::StringTooLong)
        );
        assert_eq!(JdkUnsupported::StringTooLong.occurrences(), before + 1);
        // UTF-16: 2^30 units are 2^31 bytes.
        let w = JStr::from_units(vec![0x100; 32768]);
        assert_eq!(
            JStr::join(&w, &vec![Some(&e); 32769]),
            Err(JdkUnsupported::StringTooLong)
        );
    }

    /// The exact boundary (Astra r2 nit 12): Latin-1 `Integer.MAX_VALUE - 2` bytes is the largest
    /// length Java 17 builds; `MAX_VALUE - 1` and `MAX_VALUE` throw. UTF-16: 1,073,741,822 units
    /// (2,147,483,644 bytes) build, 1,073,741,823 (2,147,483,646 bytes) do not.
    #[test]
    fn join_length_boundary() {
        let d = JStr::from_units(vec![b'a' as u16; 65536]);
        let e = JStr::new();
        let len = |last: usize, n: usize| {
            let l = JStr::from_units(vec![b'b' as u16; last]);
            // n gaps of 65536 delimiter units, then one element of `last` units
            let mut v = vec![Some(&e); n];
            v.push(Some(&l));
            join_units(&d, &v)
        };
        // 65536 * 32767 = 2147418112; + 65533 = 2147483645 = MAX - 2
        assert_eq!(len(65533, 32767), Some(2_147_483_645));
        assert_eq!(len(65534, 32767), None); // MAX - 1 = 2147483646
        assert_eq!(len(65535, 32767), None); // MAX
        let w = JStr::from_units(vec![0x100]);
        let a = JStr::from_units(vec![b'a' as u16; 1 << 20]);
        let wide = |extra: usize| {
            let t = JStr::from_units(vec![b'a' as u16; extra]);
            // 1023 * 2^20 + 1022 delimiters... built as elements of 2^20 units joined by one wide unit
            let mut v = vec![Some(&a); 1023];
            v.push(Some(&t));
            join_units(&w, &v)
        };
        // units = 1023 * 2^20 + 1023 (delimiters) + extra
        let base = 1023 * (1 << 20) + 1023;
        assert_eq!(wide(1_073_741_822 - base), Some(1_073_741_822));
        assert_eq!(wide(1_073_741_823 - base), None);
    }

    #[test]
    fn join_values() {
        let d = j(", ");
        let a = j("a");
        assert_eq!(JStr::join(&d, &[]).unwrap(), j(""));
        assert_eq!(JStr::join(&d, &[Some(&a)]).unwrap(), j("a"));
        assert_eq!(
            JStr::join(&d, &[Some(&a), None, Some(&a)]).unwrap(),
            j("a, null, a")
        );
        // A wide delimiter with a single element does not widen the result (probe JoinProbe3).
        let w = JStr::from_units(vec![0x100]);
        assert_eq!(JStr::join(&w, &[Some(&a)]).unwrap(), a);
    }

    /// Astra r3 #5: an iterator whose clones share state (here a `Cell`) used to lose its element
    /// to the length pass. The caller now collects it once into the slice; nothing is lost.
    #[test]
    fn join_of_a_shared_state_iterator_keeps_every_element() {
        let a = j("a");
        let slot = std::cell::Cell::new(Some(&a));
        let parts: Vec<Option<&JStr>> = std::iter::from_fn(|| slot.take().map(Some)).collect();
        assert_eq!(JStr::join(&j(","), &parts).unwrap(), j("a"));
    }
}
