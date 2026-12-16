//! Service family 4, Functions (docs/B4-MATH-FAMILY.md of the verify worktree):
//! the JVM's math, and pure helpers of the JDK, HTSJDK and Commons that are
//! never rewritten in Rust. Java side: `org.rupicard.boot.svc.Family4`.
//!
//! Most operations take a list of items and have no effect in Java, so a port
//! may ask for items that stock has not reached yet. What stock's code throws at
//! an item comes back with the results before it ([`Results`]); the port raises
//! it where stock gets to that item, and never if stock doesn't.

use rupicard_boundary::batch::Caps;
use rupicard_boundary::channel::{Answer, Channel, Fault, Transport};
use rupicard_boundary::token::Token;
use rupicard_boundary::wire::{JavaString, Reader, WireError, Writer};
use std::borrow::Borrow;

/// The family number.
pub const SERVICE: u8 = 4;

/// `Pattern` and the methods of `String` that take a regex.
pub const OP_REGEX: u8 = 3;
/// `CigarUtil.softClipEndOfRead`. Number 8 is reserved (L140, L176).
pub const OP_CIGAR_CLIP: u8 = 9;

/// What stock's code gave for a list of items.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Results<R> {
    /// One result for each item up to the first at which stock's code threw.
    pub values: Vec<R>,
    /// What it threw at the item after `values`; None if it did all of them.
    /// The items behind that one were not looked at. Raise it as
    /// `Fault::Thrown` where stock gets to the item, or release the token.
    pub thrown: Option<Token>,
}

impl<R> Results<R> {
    /// All results, or the Throwable at once: for a place where stock does
    /// nothing else between the items.
    pub fn all(self) -> Result<Vec<R>, Fault> {
        match self.thrown {
            Some(t) => Err(Fault::Thrown(t)),
            None => Ok(self.values),
        }
    }
}

/// How many of `items` go into the next request: at least one.
fn cut<I>(caps: &Caps, items: &[I], size: impl Fn(&I) -> usize) -> usize {
    let mut bytes = 0usize;
    let mut n = 0;
    for i in items.iter().take(caps.records as usize) {
        bytes = bytes.saturating_add(size(i));
        if n > 0 && bytes > caps.bytes as usize {
            break;
        }
        n += 1;
    }
    n
}

/// An operation without a state on `items`, in requests within the caps.
/// `write` writes a whole request for some of them, `read` one result. A
/// Throwable without an item (a regex that doesn't compile) is the error.
fn list<T: Transport, I, R>(
    ch: &mut Channel<T>,
    caps: &Caps,
    op: u8,
    items: &[I],
    size: impl Fn(&I) -> usize,
    write: impl Fn(&mut Writer, &[I]) -> Result<(), WireError>,
    read: impl Fn(&mut Reader<'_>) -> Result<R, WireError>,
) -> Result<Results<R>, Fault> {
    let mut values = Vec::with_capacity(items.len());
    while values.len() < items.len() {
        let rest = &items[values.len()..];
        let part = &rest[..cut(caps, rest, &size)];
        let Some(thrown) = request(ch, op, part, &write, &read, &mut values)? else {
            continue;
        };
        let before = match thrown.context {
            None if op == OP_REGEX => return Err(Fault::Thrown(thrown)),
            None => {
                return Err(Fault::Internal(format!(
                    "{SERVICE}.{op} raised without an item"
                )));
            }
            Some(k) if (k as usize) < part.len() => &part[..k as usize],
            Some(k) => {
                return Err(Fault::Internal(format!(
                    "{SERVICE}.{op} raised at item {k} of {}",
                    part.len()
                )));
            }
        };
        if !before.is_empty() && request(ch, op, before, &write, &read, &mut values)?.is_some() {
            return Err(Fault::Internal(format!(
                "{SERVICE}.{op} raised at item {} and then before it",
                before.len()
            )));
        }
        return Ok(Results {
            values,
            thrown: Some(thrown),
        });
    }
    Ok(Results {
        values,
        thrown: None,
    })
}

/// One request: its results go to `values`, or the Throwable comes back.
fn request<T: Transport, I, R>(
    ch: &mut Channel<T>,
    op: u8,
    part: &[I],
    write: impl Fn(&mut Writer, &[I]) -> Result<(), WireError>,
    read: impl Fn(&mut Reader<'_>) -> Result<R, WireError>,
    values: &mut Vec<R>,
) -> Result<Option<Token>, Fault> {
    write(ch.req(), part)?;
    match ch.call(SERVICE, op, 0)? {
        Answer::Ok(mut r) => {
            for _ in part {
                values.push(read(&mut r)?);
            }
            r.end()?;
            Ok(None)
        }
        Answer::Thrown(t) => Ok(Some(t)),
        Answer::Need { session, .. } => Err(Fault::Internal(format!(
            "{SERVICE}.{op} answered NEED_INPUT for session {session}"
        ))),
    }
}

/// The largest size of a string in a request.
fn text_size<S: Borrow<JavaString>>(s: Option<&S>) -> usize {
    5 + 2 * s.map_or(0, |s| s.borrow().len())
}

fn put_text<S: Borrow<JavaString>>(w: &mut Writer, s: Option<&S>) -> Result<(), WireError> {
    match s {
        Some(s) => w.java(s.borrow())?,
        None => w.i32(-1),
    };
    Ok(())
}

/// A list with a count of its own; -1 is None.
fn read_list<R>(
    r: &mut Reader<'_>,
    item: impl Fn(&mut Reader<'_>) -> Result<R, WireError>,
) -> Result<Option<Vec<R>>, WireError> {
    let mut ahead = r.clone();
    if ahead.i32()? == -1 {
        *r = ahead;
        return Ok(None);
    }
    let n = r.count(4)?;
    (0..n).map(|_| item(r)).collect::<Result<_, _>>().map(Some)
}

fn read_strings(r: &mut Reader<'_>) -> Result<Vec<JavaString>, WireError> {
    read_list(r, |r| r.java())?.ok_or_else(|| WireError("a null list of strings".into()))
}

const MATCHES: u8 = 0;
const GROUPS: u8 = 1;
const SPLIT_LIMIT: u8 = 2;
const REPLACE_ALL: u8 = 3;
const SPLIT: u8 = 4;

/// The groups of a match, group 0 first. A group that took no part is None.
pub type Groups = Vec<Option<JavaString>>;

/// `Pattern.compile(regex)`, for the place where stock compiles a pattern before
/// it has a text. Java keeps the last eight, so [`matches`] and [`groups`] don't
/// compile it again.
pub fn compile<T: Transport>(ch: &mut Channel<T>, regex: &str) -> Result<(), Fault> {
    ch.req().u8(MATCHES).str(regex)?.i32(0);
    Ok(ch.call_ok(SERVICE, OP_REGEX, 0)?.end()?)
}

/// `Pattern.compile(regex).matcher(text).matches()`. A regex that doesn't compile
/// is the error; a null text is a NullPointerException at its place.
pub fn matches<T: Transport, S: Borrow<JavaString>>(
    ch: &mut Channel<T>,
    caps: &Caps,
    regex: &str,
    texts: &[Option<S>],
) -> Result<Results<bool>, Fault> {
    regex_list(ch, caps, MATCHES, regex, texts, |r| r.bool())
}

/// The same, then `Matcher.group(i)` for every group; None where the text
/// doesn't match.
pub fn groups<T: Transport, S: Borrow<JavaString>>(
    ch: &mut Channel<T>,
    caps: &Caps,
    regex: &str,
    texts: &[Option<S>],
) -> Result<Results<Option<Groups>>, Fault> {
    regex_list(ch, caps, GROUPS, regex, texts, |r| {
        read_list(r, |r| r.java_opt())
    })
}

fn regex_list<T: Transport, S: Borrow<JavaString>, R>(
    ch: &mut Channel<T>,
    caps: &Caps,
    what: u8,
    regex: &str,
    texts: &[Option<S>],
    read: impl Fn(&mut Reader<'_>) -> Result<R, WireError>,
) -> Result<Results<R>, Fault> {
    list(
        ch,
        caps,
        OP_REGEX,
        texts,
        |t| text_size(t.as_ref()),
        |w, part| {
            w.u8(what).str(regex)?.count(part.len())?;
            part.iter().try_for_each(|t| put_text(w, t.as_ref()))
        },
        read,
    )
}

/// `text.split(regex)`, or `text.split(regex, limit)`. A regex that doesn't
/// compile raises at the first text, as in stock.
pub fn split<T: Transport, S: Borrow<JavaString>>(
    ch: &mut Channel<T>,
    caps: &Caps,
    regex: &str,
    limit: Option<i32>,
    texts: &[S],
) -> Result<Results<Vec<JavaString>>, Fault> {
    list(
        ch,
        caps,
        OP_REGEX,
        texts,
        |t| text_size(Some(t)),
        |w, part| {
            match limit {
                Some(n) => w.u8(SPLIT_LIMIT).str(regex)?.i32(n),
                None => w.u8(SPLIT).str(regex)?,
            };
            w.count(part.len())?;
            part.iter().try_for_each(|t| put_text(w, Some(t)))
        },
        read_strings,
    )
}

/// `text.replaceAll(regex, replacement)`.
pub fn replace_all<T: Transport, S: Borrow<JavaString>>(
    ch: &mut Channel<T>,
    caps: &Caps,
    regex: &str,
    replacement: &str,
    texts: &[S],
) -> Result<Results<JavaString>, Fault> {
    list(
        ch,
        caps,
        OP_REGEX,
        texts,
        |t| text_size(Some(t)),
        |w, part| {
            w.u8(REPLACE_ALL)
                .str(regex)?
                .str(replacement)?
                .count(part.len())?;
            part.iter().try_for_each(|t| put_text(w, Some(t)))
        },
        |r| r.java(),
    )
}

/// An element of a CIGAR: the length and the operator's number in BAM.
pub type CigarElement = (i32, u8);

/// `CigarUtil.softClipEndOfRead(from, elements)`. An operator is 0 to 8 and a
/// length not negative.
pub fn soft_clip_ends<T: Transport, C: AsRef<[CigarElement]>>(
    ch: &mut Channel<T>,
    caps: &Caps,
    reads: &[(i32, C)],
) -> Result<Results<Vec<CigarElement>>, Fault> {
    list(
        ch,
        caps,
        OP_CIGAR_CLIP,
        reads,
        |(_, c)| 8 + 5 * c.as_ref().len(),
        |w, part| {
            w.count(part.len())?;
            for (from, cigar) in part {
                w.i32(*from).count(cigar.as_ref().len())?;
                for (length, operator) in cigar.as_ref() {
                    w.i32(*length).u8(*operator);
                }
            }
            Ok(())
        },
        |r| {
            let n = r.count(5)?;
            (0..n).map(|_| Ok((r.i32()?, r.u8()?))).collect()
        },
    )
}
