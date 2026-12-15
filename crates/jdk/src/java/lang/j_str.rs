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
    JResult, JavaException, NeedsJvm, ILLEGAL_ARGUMENT_EXCEPTION, OUT_OF_MEMORY_ERROR,
    STRING_INDEX_OUT_OF_BOUNDS_EXCEPTION,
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
        write!(f, "lone surrogate U+{:04X} at index {}", self.unit, self.index)
    }
}
impl std::error::Error for LoneSurrogate {}

fn sioobe(msg: String) -> JavaException {
    JavaException::new(STRING_INDEX_OUT_OF_BOUNDS_EXCEPTION, msg)
}

#[inline]
fn is_regex_meta(c: u16) -> bool {
    matches!(c, 0x5C /* \ */ | 0x5E /* ^ */ | 0x24 /* $ */ | 0x2E /* . */ | 0x7C /* | */
        | 0x3F /* ? */ | 0x2A /* * */ | 0x2B /* + */ | 0x28 /* ( */ | 0x29 /* ) */
        | 0x5B /* [ */ | 0x7B /* { */)
}

impl JStr {
    // ----------------------------------------------------------------
    // Construction and conversion
    // ----------------------------------------------------------------

    pub const fn new() -> Self {
        JStr { v: Vec::new() }
    }

    pub fn with_capacity(n: usize) -> Self {
        JStr { v: Vec::with_capacity(n) }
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
                    return Err(LoneSurrogate { index: idx, unit: e.unpaired_surrogate() });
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

    /// Lossless byte form: WTF-8 (UTF-8, with each lone surrogate encoded as a
    /// three-byte sequence). Valid strings give plain UTF-8.
    pub fn to_wtf8(&self) -> Vec<u8> {
        let mut out = Vec::with_capacity(self.v.len());
        self.encode_utf8_into(&mut out, None);
        out
    }

    /// Inverse of [`JStr::to_wtf8`]; `None` if `b` is not WTF-8 (a surrogate
    /// pair encoded as two three-byte sequences is rejected, as WTF-8 requires).
    pub fn from_wtf8(b: &[u8]) -> Option<JStr> {
        let mut v = Vec::with_capacity(b.len());
        let mut i = 0;
        let mut prev_high = false;
        while i < b.len() {
            let c0 = b[i] as u32;
            let (cp, n) = if c0 < 0x80 {
                (c0, 1)
            } else if c0 & 0xE0 == 0xC0 {
                if i + 1 >= b.len() || b[i + 1] & 0xC0 != 0x80 {
                    return None;
                }
                let cp = ((c0 & 0x1F) << 6) | (b[i + 1] as u32 & 0x3F);
                if cp < 0x80 {
                    return None;
                }
                (cp, 2)
            } else if c0 & 0xF0 == 0xE0 {
                if i + 2 >= b.len() || b[i + 1] & 0xC0 != 0x80 || b[i + 2] & 0xC0 != 0x80 {
                    return None;
                }
                let cp = ((c0 & 0x0F) << 12) | ((b[i + 1] as u32 & 0x3F) << 6) | (b[i + 2] as u32 & 0x3F);
                if cp < 0x800 {
                    return None;
                }
                (cp, 3)
            } else if c0 & 0xF8 == 0xF0 {
                if i + 3 >= b.len()
                    || b[i + 1] & 0xC0 != 0x80
                    || b[i + 2] & 0xC0 != 0x80
                    || b[i + 3] & 0xC0 != 0x80
                {
                    return None;
                }
                let cp = ((c0 & 0x07) << 18)
                    | ((b[i + 1] as u32 & 0x3F) << 12)
                    | ((b[i + 2] as u32 & 0x3F) << 6)
                    | (b[i + 3] as u32 & 0x3F);
                if !(0x10000..=0x10FFFF).contains(&cp) {
                    return None;
                }
                (cp, 4)
            } else {
                return None;
            };
            if (0xDC00..=0xDFFF).contains(&cp) && prev_high {
                return None; // would re-pair: not WTF-8
            }
            prev_high = (0xD800..=0xDBFF).contains(&cp);
            if cp >= 0x10000 {
                v.push(Character::highSurrogate(cp as i32));
                v.push(Character::lowSurrogate(cp as i32));
            } else {
                v.push(cp as u16);
            }
            i += n;
        }
        Some(JStr { v })
    }

    /// `getBytes(StandardCharsets.UTF_8)`: lone surrogates become `?` (0x3F).
    pub fn getBytes_UTF_8(&self) -> Vec<u8> {
        let mut out = Vec::with_capacity(self.v.len());
        self.encode_utf8_into(&mut out, Some(b'?'));
        out
    }

    fn encode_utf8_into(&self, out: &mut Vec<u8>, lone: Option<u8>) {
        let v = &self.v;
        let mut i = 0;
        while i < v.len() {
            let c = v[i] as u32;
            let cp;
            if Character::isHighSurrogate(v[i]) && i + 1 < v.len() && Character::isLowSurrogate(v[i + 1]) {
                cp = Character::toCodePoint(v[i], v[i + 1]) as u32;
                i += 2;
            } else {
                if Character::isSurrogate(v[i]) {
                    if let Some(r) = lone {
                        out.push(r);
                        i += 1;
                        continue;
                    }
                }
                cp = c;
                i += 1;
            }
            if cp < 0x80 {
                out.push(cp as u8);
            } else if cp < 0x800 {
                out.push(0xC0 | (cp >> 6) as u8);
                out.push(0x80 | (cp & 0x3F) as u8);
            } else if cp < 0x10000 {
                out.push(0xE0 | (cp >> 12) as u8);
                out.push(0x80 | ((cp >> 6) & 0x3F) as u8);
                out.push(0x80 | (cp & 0x3F) as u8);
            } else {
                out.push(0xF0 | (cp >> 18) as u8);
                out.push(0x80 | ((cp >> 12) & 0x3F) as u8);
                out.push(0x80 | ((cp >> 6) & 0x3F) as u8);
                out.push(0x80 | (cp & 0x3F) as u8);
            }
        }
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

    /// `String.valueOf(x)` for int, long, short, byte, char (`u16`), boolean,
    /// String and null (`Option::None` gives `"null"`).
    pub fn valueOf<T: JavaValueOf + ?Sized>(x: &T) -> JStr {
        let mut r = JStr::new();
        x.append_java_string(&mut r);
        r
    }

    /// Whether every code unit is <= U+00FF (the JVM stores it Latin-1 coded).
    pub fn is_latin1(&self) -> bool {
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

    /// `codePointAt(int)`.
    pub fn codePointAt(&self, index: i32) -> JResult<i32> {
        if index < 0 || index as usize >= self.v.len() {
            return Err(sioobe(format!("index {}, length {}", index, self.v.len())));
        }
        let i = index as usize;
        let c = self.v[i];
        if Character::isHighSurrogate(c) && i + 1 < self.v.len() && Character::isLowSurrogate(self.v[i + 1]) {
            Ok(Character::toCodePoint(c, self.v[i + 1]))
        } else {
            Ok(c as i32)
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
            return Err(sioobe(format!("begin {}, end {}, length {}", begin, end, len)));
        }
        Ok(JStr::from_slice(&self.v[begin as usize..end as usize]))
    }

    /// `indexOf(int ch)`.
    pub fn indexOf_char(&self, ch: i32) -> i32 {
        self.indexOf_char_from(ch, 0)
    }

    /// `indexOf(int ch, int fromIndex)`.
    pub fn indexOf_char_from(&self, ch: i32, from: i32) -> i32 {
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
    pub fn lastIndexOf_char_from(&self, ch: i32, from: i32) -> i32 {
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
    pub fn indexOf(&self, s: &JStr) -> i32 {
        self.indexOf_from(s, 0)
    }

    /// `indexOf(String str, int fromIndex)`: the smallest k with
    /// `k >= min(fromIndex, length())` and `startsWith(str, k)`, or -1.
    pub fn indexOf_from(&self, s: &JStr, from: i32) -> i32 {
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

    /// `lastIndexOf(String str)`.
    pub fn lastIndexOf(&self, s: &JStr) -> i32 {
        self.lastIndexOf_from(s, self.length())
    }

    /// `lastIndexOf(String str, int fromIndex)`: the largest k with
    /// `k <= min(fromIndex, length())` and `startsWith(str, k)`, or -1.
    pub fn lastIndexOf_from(&self, s: &JStr, from: i32) -> i32 {
        let n = self.v.len() as i64;
        let m = s.v.len() as i64;
        let mut k = std::cmp::min(std::cmp::min(from as i64, n), n - m);
        while k >= 0 {
            if self.region_eq(k as usize, &s.v) {
                return k as i32;
            }
            k -= 1;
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
    pub fn startsWith_offset(&self, prefix: &JStr, toffset: i32) -> bool {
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

    /// `compareTo(String)`: difference of the first differing code units,
    /// else the difference of the lengths.
    pub fn compareTo(&self, other: &JStr) -> i32 {
        for (a, b) in self.v.iter().zip(other.v.iter()) {
            if a != b {
                return *a as i32 - *b as i32;
            }
        }
        self.length() - other.length()
    }

    /// `compareToIgnoreCase(String)`. `None` when the answer needs case
    /// mapping outside Latin-1 (a JVM call): that is, when the first unequal
    /// code unit pair that decides the result involves a unit above U+00FF.
    pub fn compareToIgnoreCase(&self, other: &JStr) -> Option<i32> {
        for (&a, &b) in self.v.iter().zip(other.v.iter()) {
            if a != b {
                let fa = Character::fold_latin1(a)?;
                let fb = Character::fold_latin1(b)?;
                if fa != fb {
                    return Some(fa as i32 - fb as i32);
                }
            }
        }
        Some(self.length() - other.length())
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
        self.v.iter().map(|&c| Character::toUpperCase(c)).collect::<Option<Vec<u16>>>().map(JStr::from_units)
    }

    /// `toLowerCase(Locale.ROOT)` for pure-ASCII strings; `None` otherwise.
    pub fn toLowerCase_ascii(&self) -> Option<JStr> {
        self.v.iter().map(|&c| Character::toLowerCase(c)).collect::<Option<Vec<u16>>>().map(JStr::from_units)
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

    /// `strip()`: strips leading and trailing `Character.isWhitespace` code points.
    pub fn strip(&self) -> JStr {
        let (a, b) = self.strip_bounds();
        JStr::from_slice(&self.v[a..b])
    }

    /// `stripLeading()`.
    pub fn stripLeading(&self) -> JStr {
        let (a, _) = self.strip_bounds();
        JStr::from_slice(&self.v[a..])
    }

    /// `stripTrailing()`.
    pub fn stripTrailing(&self) -> JStr {
        let v = &self.v;
        let mut b = v.len();
        while b > 0 && Character::isWhitespace(v[b - 1]) {
            b -= 1;
        }
        JStr::from_slice(&v[..b])
    }

    // No whitespace code point is a surrogate or supplementary, so testing
    // single code units is the same as testing code points.
    fn strip_bounds(&self) -> (usize, usize) {
        let v = &self.v;
        let mut a = 0;
        let mut b = v.len();
        while a < b && Character::isWhitespace(v[a]) {
            a += 1;
        }
        while b > a && Character::isWhitespace(v[b - 1]) {
            b -= 1;
        }
        (a, b)
    }

    /// `isBlank()`.
    pub fn isBlank(&self) -> bool {
        self.v.iter().all(|&c| Character::isWhitespace(c))
    }

    /// `concat(String)` (the argument must be non-null in Java).
    pub fn concat(&self, s: &JStr) -> JStr {
        let mut r = JStr::with_capacity(self.v.len() + s.v.len());
        r.v.extend_from_slice(&self.v);
        r.v.extend_from_slice(&s.v);
        r
    }

    /// `repeat(int count)`.
    pub fn repeat(&self, count: i32) -> JResult<JStr> {
        if count < 0 {
            return Err(JavaException::new(ILLEGAL_ARGUMENT_EXCEPTION, format!("count is negative: {}", count)));
        }
        let bytes_per_unit: i64 = if self.is_latin1() { 1 } else { 2 };
        if self.v.len() as i64 * count as i64 * bytes_per_unit > i32::MAX as i64 {
            return Err(JavaException::new(OUT_OF_MEMORY_ERROR, "Required length exceeds implementation limit"));
        }
        let mut r = JStr::with_capacity(self.v.len() * count as usize);
        for _ in 0..count {
            r.v.extend_from_slice(&self.v);
        }
        Ok(r)
    }

    /// `String.join(CharSequence delimiter, CharSequence... elements)`;
    /// a null element (`None`) contributes `"null"`.
    pub fn join_nullable<'a, I>(delimiter: &JStr, elements: I) -> JStr
    where
        I: IntoIterator<Item = Option<&'a JStr>>,
    {
        let mut r = JStr::new();
        for (i, e) in elements.into_iter().enumerate() {
            if i > 0 {
                r.push_jstr(delimiter);
            }
            match e {
                Some(s) => r.push_jstr(s),
                None => r.push_str("null"),
            }
        }
        r
    }

    /// `String.join` over non-null elements.
    pub fn join<'a, I>(delimiter: &JStr, elements: I) -> JStr
    where
        I: IntoIterator<Item = &'a JStr>,
    {
        Self::join_nullable(delimiter, elements.into_iter().map(Some))
    }

    /// `split(String regex)` = `split(regex, 0)`.
    pub fn split(&self, regex: &JStr) -> Result<Vec<JStr>, NeedsJvm> {
        self.split_limit(regex, 0)
    }

    /// `split(String regex, int limit)` for regexes that denote a literal
    /// string: a non-empty sequence of characters other than
    /// `\ ^ $ . | ? * + ( ) [ {` and surrogates, where `\` followed by an ASCII
    /// character that is neither a letter nor a digit stands for that
    /// character. Any other regex returns [`NeedsJvm`].
    pub fn split_limit(&self, regex: &JStr, limit: i32) -> Result<Vec<JStr>, NeedsJvm> {
        let lit = literal_of_regex(regex).ok_or(NeedsJvm("String.split with a non-literal regex"))?;
        Ok(self.split_literal(&lit, limit))
    }

    /// `Pattern.split` semantics for the literal (non-empty) delimiter `lit`.
    pub fn split_literal(&self, lit: &[u16], limit: i32) -> Vec<JStr> {
        assert!(!lit.is_empty());
        let v = &self.v;
        let m = lit.len();
        let mut parts: Vec<JStr> = Vec::new();
        let mut index = 0usize;
        let mut applied: i64 = 0;
        let mut k = 0usize;
        while k + m <= v.len() {
            if limit > 0 && applied == limit as i64 - 1 {
                break;
            }
            if v[k] == lit[0] && &v[k..k + m] == lit {
                parts.push(JStr::from_slice(&v[index..k]));
                index = k + m;
                applied += 1;
                k += m;
            } else {
                k += 1;
            }
        }
        if applied == 0 {
            return vec![self.clone()];
        }
        parts.push(JStr::from_slice(&v[index..]));
        if limit == 0 {
            while parts.last().map_or(false, |p| p.isEmpty()) {
                parts.pop();
            }
        }
        parts
    }
}

/// The literal string a regex denotes, if it is a plain literal (see
/// [`JStr::split_limit`]).
pub fn literal_of_regex(regex: &JStr) -> Option<Vec<u16>> {
    let r = regex.as_units();
    let mut out = Vec::with_capacity(r.len());
    let mut i = 0;
    while i < r.len() {
        let c = r[i];
        if Character::isSurrogate(c) {
            return None;
        }
        if c == b'\\' as u16 {
            let d = *r.get(i + 1)?;
            let ascii_alnum = d < 0x80 && (d as u8).is_ascii_alphanumeric();
            if d >= 0x80 || ascii_alnum {
                return None;
            }
            out.push(d);
            i += 2;
            continue;
        }
        if is_regex_meta(c) {
            return None;
        }
        out.push(c);
        i += 1;
    }
    if out.is_empty() {
        None
    } else {
        Some(out)
    }
}

/// Types whose `String.valueOf` text Rust can produce exactly.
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
impl JavaValueOf for i16 {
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
impl JavaValueOf for bool {
    fn append_java_string(&self, out: &mut JStr) {
        out.push_str(if *self { "true" } else { "false" });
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
        JStr { v: s.encode_utf16().collect() }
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
