// Imported from BioCode-Commons/RuGATK 5ad05b3 staging/j1; relicensed MIT by the owner for RuPicard.
//! `java.lang.Long`, plus the radix conversion helpers shared by
//! `Integer`, `Short` and `Byte`.
#![allow(non_snake_case)]

use super::character as Character;
use super::j_str::JStr;
use super::throwable::{JResult, JavaException};

const DIGITS: &[u8; 36] = b"0123456789abcdefghijklmnopqrstuvwxyz";

/// Digits of the unsigned magnitude `m` in `radix` (2..=36), most significant first.
pub(crate) fn unsigned_digits(mut m: u64, radix: u32, out: &mut Vec<u8>) {
    let start = out.len();
    if m == 0 {
        out.push(b'0');
        return;
    }
    let r = radix as u64;
    while m != 0 {
        out.push(DIGITS[(m % r) as usize]);
        m /= r;
    }
    out[start..].reverse();
}

#[inline]
pub(crate) fn effective_radix(radix: i32) -> u32 {
    if (Character::MIN_RADIX..=Character::MAX_RADIX).contains(&radix) {
        radix as u32
    } else {
        10
    }
}

/// Signed text of `i` in `radix` (an out-of-range radix means 10).
pub(crate) fn signed_to_string(i: i64, radix: i32) -> JStr {
    let r = effective_radix(radix);
    let mut b = Vec::with_capacity(66);
    if i < 0 {
        b.push(b'-');
    }
    unsigned_digits(i.unsigned_abs(), r, &mut b);
    ascii(b)
}

pub(crate) fn ascii(b: Vec<u8>) -> JStr {
    JStr::from_units(b.into_iter().map(|c| c as u16).collect())
}

/// The shared grammar of `Integer.parseInt` / `Long.parseLong`: an optional
/// `-` or `+`, then one or more `Character.digit(c, radix)` digits, with the
/// value in `[min, max]`.
pub(crate) fn parse_signed(s: Option<&JStr>, radix: i32, min: i64, max: i64) -> JResult<i64> {
    let s = match s {
        None => return Err(JavaException::number_format("Cannot parse null string")),
        Some(s) => s,
    };
    if radix < Character::MIN_RADIX {
        return Err(JavaException::number_format(format!(
            "radix {} less than Character.MIN_RADIX",
            radix
        )));
    }
    if radix > Character::MAX_RADIX {
        return Err(JavaException::number_format(format!(
            "radix {} greater than Character.MAX_RADIX",
            radix
        )));
    }
    let bad = || JavaException::for_input_string(s, Some(radix));
    let u = s.as_units();
    if u.is_empty() {
        return Err(bad());
    }
    let mut i = 0;
    let mut negative = false;
    if u[0] == b'-' as u16 {
        negative = true;
        i = 1;
    } else if u[0] == b'+' as u16 {
        i = 1;
    }
    if i == u.len() {
        return Err(bad());
    }
    // Accumulate the magnitude; i128 cannot overflow before the range check fires.
    let limit: i128 = if negative {
        -(min as i128)
    } else {
        max as i128
    };
    let mut acc: i128 = 0;
    for &c in &u[i..] {
        let d = Character::digit(c, radix);
        if d < 0 {
            return Err(bad());
        }
        acc = acc * radix as i128 + d as i128;
        if acc > limit {
            return Err(bad());
        }
    }
    Ok(if negative { -acc } else { acc } as i64)
}

/// Long.parseLong(String) uses base ten and the full signed 64-bit range.
pub fn parseLong<'a>(s: impl Into<Option<&'a JStr>>) -> JResult<i64> {
    parse_signed(s.into(), 10, i64::MIN, i64::MAX)
}

#[inline]
pub fn compare(x: i64, y: i64) -> i32 {
    (x > y) as i32 - (x < y) as i32
}
