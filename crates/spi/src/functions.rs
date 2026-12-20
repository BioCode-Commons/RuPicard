//! Service family 4, Functions (docs/B4-MATH-FAMILY.md of the verify worktree):
//! the JVM's math, and pure helpers of the JDK, HTSJDK and Commons that are
//! still served by the bridge. Sampling and permutations execute locally. Java side: `org.rupicard.boot.svc.Family4`.
//!
//! Most operations take a list of items and have no effect in Java, so a port
//! may ask for items that stock has not reached yet. What stock's code throws at
//! an item comes back with the results before it ([`Results`]); the port raises
//! it where stock gets to that item, and never if stock doesn't.

use crate::runtime;
use commons_math::distribution::BinomialDistribution;
use commons_math::error::MathError;
use commons_math::random::{MersenneTwister, RandomGenerator, Well19937c};
use rupicard_boundary::batch::Caps;
use rupicard_boundary::channel::{Answer, Channel, Fault, Transport};
use rupicard_boundary::token::Token;
use rupicard_boundary::value::Value;
use rupicard_boundary::wire::{JavaString, Reader, WireError, Writer};
use std::borrow::Borrow;

/// The family number.
pub const SERVICE: u8 = 4;

/// `Math.exp`, `log`, `log10`, `log1p` and `pow`.
pub const OP_MATH: u8 = 0;
/// Helpers whose arguments and results have a fixed width.
pub const OP_COLUMNS: u8 = 1;
/// Helpers on strings and byte arrays.
pub const OP_TEXT: u8 = 2;
/// `Pattern` and the methods of `String` that take a regex.
pub const OP_REGEX: u8 = 3;
/// `Objects.hash`.
pub const OP_HASH: u8 = 4;
/// The iteration order of a hash map or set.
pub const OP_ORDER: u8 = 5;
// Operations 6 and 7 are retired. Both streams are native Rust.
/// `CigarUtil.softClipEndOfRead`. Number 8 is reserved (L140, L176).
pub const OP_CIGAR_CLIP: u8 = 9;
/// `MessageDigest`.
pub const OP_DIGEST: u8 = 10;
/// The iteration orders of many small hash maps and sets at once.
pub const OP_ORDERS: u8 = 11;
/// `Random.nextGaussian`.
pub const OP_GAUSSIAN: u8 = 12;
/// Batched float and double quotients for HTSJDK numeric metrics.
pub const OP_METRIC_RATIOS: u8 = 13;
/// Batched percentages of integer counts.
pub const OP_PERCENT_RATIOS: u8 = 14;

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

fn bytes_size<B: AsRef<[u8]>>(b: Option<&B>) -> usize {
    4 + b.map_or(0, |b| b.as_ref().len())
}

fn put_bytes<B: AsRef<[u8]>>(w: &mut Writer, b: Option<&B>) -> Result<(), WireError> {
    match b {
        Some(b) => w.count(b.as_ref().len())?.bytes(b.as_ref()),
        None => w.i32(-1),
    };
    Ok(())
}

/// A byte string; length -1 is None.
fn read_bytes(r: &mut Reader<'_>) -> Result<Option<Vec<u8>>, WireError> {
    let mut ahead = r.clone();
    if ahead.i32()? == -1 {
        *r = ahead;
        return Ok(None);
    }
    let n = r.count(1)?;
    Ok(Some(r.bytes(n)?.to_vec()))
}

fn put_f64(w: &mut Writer, d: f64) {
    w.i64(d.to_bits() as i64);
}

fn read_f64(r: &mut Reader<'_>) -> Result<f64, WireError> {
    Ok(f64::from_bits(r.i64()? as u64))
}

/// The handle that an operation on an object answers: the one it was asked
/// with, or a new one.
fn read_handle(r: &mut Reader<'_>, asked: i64) -> Result<i64, Fault> {
    match r.i64()? {
        h if h > 0 && (asked == 0 || asked == h) => Ok(h),
        h => Err(Fault::Internal(format!("handle {h} for handle {asked}"))),
    }
}

/// RELEASE for an object that may not have been made yet.
fn release<T: Transport>(ch: &mut Channel<T>, handle: i64) -> Result<(), Fault> {
    if handle == 0 {
        return Ok(());
    }
    runtime::release(ch, handle)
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

/// A helper from a string to a string.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum TextToText {
    /// `SequenceUtil.reverseComplement`.
    ReverseComplement = 0,
    /// `StringUtil.reverseString`.
    ReverseString = 1,
    /// `SequenceUtil.getSamReadNameFromFastqHeader`.
    FastqReadName = 2,
    /// `IOUtil.makeFileNameSafe`.
    FileNameSafe = 3,
    /// `StringUtil.asEmptyIfNull`.
    EmptyIfNull = 4,
    /// `String.toUpperCase()`, in the JVM's locale. No text may be None.
    ToUpperCase = 5,
}

/// A helper from a string to bytes.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum TextToBytes {
    /// `StringUtil.stringToBytes`.
    StringToBytes = 6,
    /// `SAMUtils.fastqToPhred(String)`. Also for a read whose bytes the kernel
    /// refuses: ask with the same bytes as Latin-1 text (L197).
    FastqToPhred = 7,
    /// `String.getBytes()`, in the JVM's charset. No text may be None.
    GetBytes = 20,
}

/// A helper from bytes to a string.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum BytesToText {
    /// `SAMUtils.phredToFastq(byte[])`.
    PhredToFastq = 8,
    /// `StringUtil.bytesToString(byte[])`.
    BytesToString = 9,
}

/// A conversion that stock does in place; the result is the changed copy.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum BytesToBytes {
    /// `SolexaQualityConverter.convertSolexaQualityCharsToPhredBinary`.
    SolexaToPhred = 10,
    /// `SolexaQualityConverter.convertSolexa_1_3_QualityCharsToPhredBinary`.
    Solexa13ToPhred = 11,
}

/// A test of a string.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum TextTest {
    /// `StringUtil.isBlank`.
    IsBlank = 14,
    /// `StringUtils.isNotBlank` of Commons.
    IsNotBlank = 15,
    /// `IOUtil.hasBlockCompressedExtension(Path)`, for the path's text.
    BlockCompressedName = 19,
}

const GC: u8 = 12;
const TRIM_POINT: u8 = 13;
const EQUALS_IGNORE_CASE: u8 = 16;
const REPEAT: u8 = 17;
const JOIN: u8 = 18;
const INTS_TO_STRING: u8 = 21;
const VALIDATE_ARG: u8 = 22;

/// A call of TEXT for each item.
fn text_list<T: Transport, I, R>(
    ch: &mut Channel<T>,
    caps: &Caps,
    call: u8,
    items: &[I],
    size: impl Fn(&I) -> usize,
    put: impl Fn(&mut Writer, &I) -> Result<(), WireError>,
    read: impl Fn(&mut Reader<'_>) -> Result<R, WireError>,
) -> Result<Results<R>, Fault> {
    list(
        ch,
        caps,
        OP_TEXT,
        items,
        size,
        |w, part| {
            w.u8(call).count(part.len())?;
            part.iter().try_for_each(|i| put(w, i))
        },
        read,
    )
}

/// `call(text)` for each text. None is a Java null, as in the result.
pub fn texts<T: Transport, S: Borrow<JavaString>>(
    ch: &mut Channel<T>,
    caps: &Caps,
    call: TextToText,
    texts: &[Option<S>],
) -> Result<Results<Option<JavaString>>, Fault> {
    text_list(
        ch,
        caps,
        call as u8,
        texts,
        |t| text_size(t.as_ref()),
        |w, t| put_text(w, t.as_ref()),
        |r| r.java_opt(),
    )
}

/// `call(text)` for each text.
pub fn text_bytes<T: Transport, S: Borrow<JavaString>>(
    ch: &mut Channel<T>,
    caps: &Caps,
    call: TextToBytes,
    texts: &[Option<S>],
) -> Result<Results<Option<Vec<u8>>>, Fault> {
    text_list(
        ch,
        caps,
        call as u8,
        texts,
        |t| text_size(t.as_ref()),
        |w, t| put_text(w, t.as_ref()),
        read_bytes,
    )
}

/// `call(text)` for each text.
pub fn text_tests<T: Transport, S: Borrow<JavaString>>(
    ch: &mut Channel<T>,
    caps: &Caps,
    call: TextTest,
    texts: &[Option<S>],
) -> Result<Results<bool>, Fault> {
    text_list(
        ch,
        caps,
        call as u8,
        texts,
        |t| text_size(t.as_ref()),
        |w, t| put_text(w, t.as_ref()),
        |r| r.bool(),
    )
}

/// `call(bytes)` for each byte array.
pub fn bytes_texts<T: Transport, B: AsRef<[u8]>>(
    ch: &mut Channel<T>,
    caps: &Caps,
    call: BytesToText,
    arrays: &[Option<B>],
) -> Result<Results<Option<JavaString>>, Fault> {
    bytes_list(ch, caps, call as u8, arrays, |r| r.java_opt())
}

/// `call(bytes)` for each byte array.
pub fn bytes_bytes<T: Transport, B: AsRef<[u8]>>(
    ch: &mut Channel<T>,
    caps: &Caps,
    call: BytesToBytes,
    arrays: &[Option<B>],
) -> Result<Results<Option<Vec<u8>>>, Fault> {
    bytes_list(ch, caps, call as u8, arrays, read_bytes)
}

/// `SequenceUtil.calculateGc(bases)` for each array of bases.
pub fn gc_fractions<T: Transport, B: AsRef<[u8]>>(
    ch: &mut Channel<T>,
    caps: &Caps,
    bases: &[Option<B>],
) -> Result<Results<f64>, Fault> {
    bytes_list(ch, caps, GC, bases, read_f64)
}

fn bytes_list<T: Transport, B: AsRef<[u8]>, R>(
    ch: &mut Channel<T>,
    caps: &Caps,
    call: u8,
    arrays: &[Option<B>],
    read: impl Fn(&mut Reader<'_>) -> Result<R, WireError>,
) -> Result<Results<R>, Fault> {
    text_list(
        ch,
        caps,
        call,
        arrays,
        |b| bytes_size(b.as_ref()),
        |w, b| put_bytes(w, b.as_ref()),
        read,
    )
}

/// `TrimmingUtil.findQualityTrimPoint(qualities, quality)`.
pub fn trim_points<T: Transport, B: AsRef<[u8]>>(
    ch: &mut Channel<T>,
    caps: &Caps,
    reads: &[(Option<B>, i32)],
) -> Result<Results<i32>, Fault> {
    text_list(
        ch,
        caps,
        TRIM_POINT,
        reads,
        |(b, _)| 4 + bytes_size(b.as_ref()),
        |w, (b, quality)| {
            put_bytes(w, b.as_ref())?;
            w.i32(*quality);
            Ok(())
        },
        |r| r.i32(),
    )
}

/// `a.equalsIgnoreCase(b)`.
pub fn equals_ignore_case<T: Transport, S: Borrow<JavaString>>(
    ch: &mut Channel<T>,
    caps: &Caps,
    pairs: &[(S, Option<S>)],
) -> Result<Vec<bool>, Fault> {
    text_list(
        ch,
        caps,
        EQUALS_IGNORE_CASE,
        pairs,
        |(a, b)| text_size(Some(a)) + text_size(b.as_ref()),
        |w, (a, b)| {
            put_text(w, Some(a))?;
            put_text(w, b.as_ref())
        },
        |r| r.bool(),
    )?
    .all()
}

/// `StringUtils.repeat(text, times)` of Commons.
pub fn repeat<T: Transport, S: Borrow<JavaString>>(
    ch: &mut Channel<T>,
    caps: &Caps,
    texts: &[(Option<S>, i32)],
) -> Result<Vec<Option<JavaString>>, Fault> {
    text_list(
        ch,
        caps,
        REPEAT,
        texts,
        |(t, _)| 4 + text_size(t.as_ref()),
        |w, (t, times)| {
            put_text(w, t.as_ref())?;
            w.i32(*times);
            Ok(())
        },
        |r| r.java_opt(),
    )?
    .all()
}

/// `CollectionUtil.join(texts, separator)`, which is no plain join: no separator
/// follows as long as the result is empty.
pub fn join<T: Transport, S: Borrow<JavaString>>(
    ch: &mut Channel<T>,
    caps: &Caps,
    lists: &[(Vec<Option<S>>, Option<S>)],
) -> Result<Vec<JavaString>, Fault> {
    text_list(
        ch,
        caps,
        JOIN,
        lists,
        |(l, s)| 4 + text_size(s.as_ref()) + l.iter().map(|t| text_size(t.as_ref())).sum::<usize>(),
        |w, (l, s)| {
            w.count(l.len())?;
            for t in l {
                put_text(w, t.as_ref())?;
            }
            put_text(w, s.as_ref())
        },
        |r| r.java(),
    )?
    .all()
}

/// `StringUtil.intValuesToString(int[])`.
pub fn ints_to_string<T: Transport, N: AsRef<[i32]>>(
    ch: &mut Channel<T>,
    caps: &Caps,
    arrays: &[N],
) -> Result<Vec<JavaString>, Fault> {
    text_list(
        ch,
        caps,
        INTS_TO_STRING,
        arrays,
        |a| 4 + 4 * a.as_ref().len(),
        |w, a| {
            w.count(a.as_ref().len())?;
            for v in a.as_ref() {
                w.i32(*v);
            }
            Ok(())
        },
        |r| r.java(),
    )?
    .all()
}

/// What `ValidationUtils.validateArg(false, message)` throws. The port tests the
/// condition and makes the message only when it is false, as stock's Supplier
/// does; then it raises this.
pub fn validate_arg_failure<T: Transport>(
    ch: &mut Channel<T>,
    message: Option<&JavaString>,
) -> Fault {
    let w = ch.req();
    w.u8(VALIDATE_ARG).i32(1);
    if let Err(e) = put_text(w, message) {
        return e.into();
    }
    match ch.call_ok(SERVICE, OP_TEXT, 0) {
        Err(f) => f,
        Ok(_) => Fault::Internal("validateArg(false, ...) threw nothing".into()),
    }
}

/// A hash container of stock's code; the number is the capacity given to its
/// constructor, None for the constructor without one.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Container {
    /// `java.util.HashMap`.
    HashMap(Option<i32>),
    /// `java.util.HashSet`.
    HashSet(Option<i32>),
    /// `CollectionUtil.DefaultingMap` with a default value.
    DefaultingMap,
}

/// A key of a hash container.
#[derive(Clone, Debug, PartialEq)]
pub enum Key {
    /// Null, a string, or a boxed boolean, character or number.
    Value(Value),
    /// Picard Gene, with contig, bounds, strand and name.
    Gene(JavaString, i32, i32, bool, JavaString),
    /// Gene.Transcript equality fields, in Picard constructor order.
    Transcript(JavaString, [i32; 4]),
    /// The seven equality fields of a FingerprintIdDetails carrier.
    FingerprintId(Box<[Value; 7]>),
    /// An object of a Picard class that Rust holds: `id` names it (equal objects
    /// have the same), `hash` is what its `hashCode` gives.
    Ticket {
        /// Its name.
        id: i32,
        /// Its hash code.
        hash: i32,
    },
}

impl Key {
    fn size(&self) -> usize {
        match self {
            Key::Value(v) => 1 + value_size(v),
            Key::Ticket { .. } => 9,
            Key::Gene(seq, _, _, _, name) => 18 + 2 * (seq.0.len() + name.0.len()),
            Key::Transcript(name, _) => 21 + 2 * name.0.len(),
            Key::FingerprintId(fields) => 5 + fields.iter().map(value_size).sum::<usize>(),
        }
    }

    fn write(&self, w: &mut Writer) -> Result<(), WireError> {
        match self {
            Key::Value(v) => v.write(w.bool(false)),
            Key::FingerprintId(fields) => Value::write_all(fields.as_ref(), w.u8(2)),
            Key::Gene(seq, start, end, negative, name) => {
                w.u8(3)
                    .java(seq)?
                    .i32(*start)
                    .i32(*end)
                    .bool(*negative)
                    .java(name)?;
                Ok(())
            }
            Key::Transcript(name, coords) => {
                w.u8(4).java(name)?;
                for c in coords {
                    w.i32(*c);
                }
                Ok(())
            }
            Key::Ticket { id, hash } => {
                w.bool(true).i32(*id).i32(*hash);
                Ok(())
            }
        }
    }
}

/// What stock's code does with a container.
#[derive(Clone, Debug, PartialEq)]
pub enum Step {
    /// `put` or `add`, also of a key that is there.
    Put(Key),
    /// `remove`, also of a key that isn't there.
    Remove(Key),
}

/// The iteration order of a hash container. Every step since its creation must
/// be given, removed keys too: the table's size and its tree bins depend on them
/// (L140.3).
#[derive(Debug)]
pub struct Order {
    container: Container,
    handle: i64,
}

impl Order {
    /// A new, empty container.
    pub fn new(container: Container) -> Order {
        Order {
            container,
            handle: 0,
        }
    }

    /// Does the steps, then answers for each key in iteration order the number of
    /// the step that brought it, counted from 0 over the life of the container.
    pub fn after<T: Transport>(
        &mut self,
        ch: &mut Channel<T>,
        caps: &Caps,
        steps: &[Step],
    ) -> Result<Vec<i32>, Fault> {
        let mut rest = steps;
        loop {
            let n = cut(caps, rest, |s| match s {
                Step::Put(k) | Step::Remove(k) => 1 + k.size(),
            });
            let (part, behind) = rest.split_at(n);
            rest = behind;
            if let Some(order) = self.steps(ch, part, rest.is_empty())? {
                return Ok(order);
            }
        }
    }

    fn steps<T: Transport>(
        &mut self,
        ch: &mut Channel<T>,
        steps: &[Step],
        last: bool,
    ) -> Result<Option<Vec<i32>>, Fault> {
        let w = ch.req();
        if self.handle == 0 {
            let (kind, capacity) = match self.container {
                Container::HashMap(n) => (0, n),
                Container::HashSet(n) => (1, n),
                Container::DefaultingMap => (2, None),
            };
            w.u8(kind).i32(capacity.unwrap_or(-1));
        }
        w.bool(last).count(steps.len())?;
        for s in steps {
            let (step, key) = match s {
                Step::Put(k) => (0, k),
                Step::Remove(k) => (1, k),
            };
            key.write(w.u8(step))?;
        }
        let mut r = ch.call_ok(SERVICE, OP_ORDER, self.handle)?;
        self.handle = read_handle(&mut r, self.handle)?;
        let order = if last {
            let n = r.count(4)?;
            Some((0..n).map(|_| r.i32()).collect::<Result<_, _>>()?)
        } else {
            None
        };
        r.end()?;
        Ok(order)
    }

    /// Frees Java's object.
    pub fn release<T: Transport>(self, ch: &mut Channel<T>) -> Result<(), Fault> {
        release(ch, self.handle)
    }
}

/// A container of a [`History`].
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Slot(i32);

/// A key of a [`History`]: what [`orders`] answers.
pub type Place = i32;

/// The argument of a copy or a bulk call of a [`History`].
#[derive(Clone, Copy, Debug)]
pub enum Source<'a> {
    /// A list of keys; a key may be there twice.
    List(&'a [Place]),
    /// Another container, or an unmodifiable view of it.
    Container(Slot),
}

/// What stock's code does with a few small hash maps and sets, from their
/// creation to the moment at which it walks them: every step, as for [`Order`].
/// For containers that live longer, or that the port asks several times, there
/// is [`Order`].
#[derive(Clone, Debug, Default)]
pub struct History {
    keys: Vec<Key>,
    steps: Vec<u8>,
    count: usize,
    slots: i32,
    asked: Vec<Slot>,
}

impl History {
    /// No keys and no containers yet.
    pub fn new() -> History {
        History::default()
    }

    /// Names a key for the steps: 0 for the first one, then 1, and so on.
    pub fn key(&mut self, key: Key) -> Place {
        self.keys.push(key);
        self.keys.len() as Place - 1
    }

    /// `new HashMap<>()`, or with a capacity.
    pub fn map(&mut self, capacity: Option<i32>) -> Slot {
        self.step(0).int(capacity.unwrap_or(-1)).slot()
    }

    /// `new HashSet<>()`, or with a capacity.
    pub fn set(&mut self, capacity: Option<i32>) -> Slot {
        self.step(1).int(capacity.unwrap_or(-1)).slot()
    }

    /// `new HashMap<>(from)` of a map, `new HashSet<>(from)` of a set or a list.
    pub fn copy(&mut self, from: Source<'_>) -> Slot {
        self.step(2).source(from).slot()
    }

    /// `list.stream().collect(Collectors.toMap(k -> k, ...))`; no key twice.
    pub fn to_map(&mut self, list: &[Place]) -> Slot {
        self.step(3).list(list).slot()
    }

    /// HTSJDK DefaultingMap, injecting a value for each missing key.
    pub fn defaulting_map(&mut self, list: &[Place]) -> Slot {
        self.step(9).list(list).slot()
    }

    /// Order of the keys after `list.stream().collect(Collectors.groupingBy(k -> k))`.
    pub fn grouping_by(&mut self, list: &[Place]) -> Slot {
        self.step(8).list(list).slot()
    }

    /// `put` or `add`, also of a key that is there.
    pub fn put(&mut self, to: Slot, key: Place) {
        self.step(4).int(to.0).int(key);
    }

    /// `map.computeIfAbsent(key, k -> nonNullValue)`.
    pub fn compute_if_absent(&mut self, to: Slot, key: Place) {
        self.step(10).int(to.0).int(key);
    }

    /// `remove`, also of a key that isn't there.
    pub fn remove(&mut self, from: Slot, key: Place) {
        self.step(5).int(from.0).int(key);
    }

    /// `addAll` of a set, or `putAll` of a map; its source is a map then.
    pub fn put_all(&mut self, to: Slot, from: Source<'_>) {
        self.step(6).int(to.0).source(from);
    }

    /// `removeAll` of a set.
    pub fn remove_all(&mut self, set: Slot, what: Source<'_>) {
        self.step(7).int(set.0).source(what);
    }

    /// Asks for the order that the container has after ALL steps.
    pub fn ask(&mut self, container: Slot) {
        self.asked.push(container);
    }

    fn step(&mut self, step: u8) -> &mut History {
        self.count += 1;
        self.steps.push(step);
        self
    }

    fn int(&mut self, i: i32) -> &mut History {
        // the wire's byte order, see Writer::i32
        self.steps.extend_from_slice(&i.to_le_bytes());
        self
    }

    fn list(&mut self, list: &[Place]) -> &mut History {
        self.int(list.len() as i32);
        list.iter().fold(self, |h, k| h.int(*k))
    }

    fn source(&mut self, from: Source<'_>) -> &mut History {
        match from {
            Source::List(l) => {
                self.steps.push(0);
                self.list(l)
            }
            Source::Container(c) => {
                self.steps.push(1);
                self.int(c.0)
            }
        }
    }

    fn slot(&mut self) -> Slot {
        self.slots += 1;
        Slot(self.slots - 1)
    }

    fn size(&self) -> usize {
        12 + self.keys.iter().map(Key::size).sum::<usize>()
            + self.steps.len()
            + 4 * self.asked.len()
    }

    fn write(&self, w: &mut Writer) -> Result<(), WireError> {
        w.count(self.keys.len())?;
        self.keys.iter().try_for_each(|k| k.write(w))?;
        w.count(self.count)?.bytes(&self.steps);
        w.count(self.asked.len())?;
        self.asked.iter().for_each(|s| {
            w.i32(s.0);
        });
        Ok(())
    }
}

/// For each history, and for each container that it asks for, the keys in
/// iteration order. Of keys that are equal it is always the first.
pub fn orders<T: Transport>(
    ch: &mut Channel<T>,
    caps: &Caps,
    histories: &[History],
) -> Result<Vec<Vec<Vec<Place>>>, Fault> {
    // the answer doesn't say which history a container belongs to
    let mut asked = histories.iter().map(|h| h.asked.len());
    let mut flat = Vec::with_capacity(histories.len());
    let mut rest = histories;
    while !rest.is_empty() {
        let (part, behind) = rest.split_at(cut(caps, rest, History::size));
        rest = behind;
        let w = ch.req();
        w.count(part.len())?;
        part.iter().try_for_each(|h| h.write(w))?;
        let mut r = ch.call_ok(SERVICE, OP_ORDERS, 0)?;
        for n in asked.by_ref().take(part.len()) {
            let mut of_one = Vec::with_capacity(n);
            for _ in 0..n {
                let keys = r.count(4)?;
                of_one.push((0..keys).map(|_| r.i32()).collect::<Result<_, _>>()?);
            }
            flat.push(of_one);
        }
        r.end()?;
    }
    Ok(flat)
}

/// `new Random(seed)`, of which stock takes nothing but `nextGaussian()`.
#[derive(Debug)]
pub struct Gaussians {
    seed: i64,
    handle: i64,
}

impl Gaussians {
    /// Java makes the generator with the first numbers.
    pub fn new(seed: i64) -> Gaussians {
        Gaussians { seed, handle: 0 }
    }

    /// The next `count` numbers.
    pub fn next<T: Transport>(
        &mut self,
        ch: &mut Channel<T>,
        caps: &Caps,
        count: usize,
    ) -> Result<Vec<f64>, Fault> {
        let at_once = (caps.records as usize).min(caps.bytes as usize / 8).max(1);
        let mut draws = Vec::with_capacity(count);
        while draws.len() < count {
            let n = at_once.min(count - draws.len());
            let w = ch.req();
            if self.handle == 0 {
                w.i64(self.seed);
            }
            w.count(n)?;
            let mut r = ch.call_ok(SERVICE, OP_GAUSSIAN, self.handle)?;
            self.handle = read_handle(&mut r, self.handle)?;
            for _ in 0..n {
                draws.push(read_f64(&mut r)?);
            }
            r.end()?;
        }
        Ok(draws)
    }

    /// Frees Java's object.
    pub fn release<T: Transport>(self, ch: &mut Channel<T>) -> Result<(), Fault> {
        release(ch, self.handle)
    }
}

/// The size of a value that can be hashed, or more.
fn value_size(v: &Value) -> usize {
    match v {
        Value::Str(s) => 6 + 2 * s.len(),
        _ => 9,
    }
}

/// `Objects.hash(values...)` for each list of values: null, strings and boxed
/// booleans, characters and numbers.
pub fn hashes<T: Transport, L: AsRef<[Value]>>(
    ch: &mut Channel<T>,
    caps: &Caps,
    lists: &[L],
) -> Result<Vec<i32>, Fault> {
    list(
        ch,
        caps,
        OP_HASH,
        lists,
        |l| 4 + l.as_ref().iter().map(value_size).sum::<usize>(),
        |w, part| {
            w.count(part.len())?;
            part.iter()
                .try_for_each(|l| Value::write_all(l.as_ref(), w))
        },
        |r| r.i32(),
    )?
    .all()
}

/// A function of `Math` with one argument.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Function {
    /// `Math.exp`.
    Exp = 0,
    /// `Math.log`.
    Log = 1,
    /// `Math.log10`.
    Log10 = 2,
    /// `Math.log1p`.
    Log1p = 3,
    /// Math.sin.
    Sin = 5,
    /// Math.cos.
    Cos = 6,
    /// Math.atan.
    Atan = 7,
    /// Math.tan.
    Tan = 8,
    /// Math.sqrt.
    Sqrt = 9,
    /// `Math.round(double)` widened to double for metrics.
    Round = 28,
}

const POW: u8 = 4;
const TWO_COLUMNS: u8 = 0;
const CONSTANT_BASE: u8 = 1;
const CONSTANT_EXPONENT: u8 = 2;

/// `function(x)` for each x.
pub fn math<T: Transport>(
    ch: &mut Channel<T>,
    caps: &Caps,
    function: Function,
    x: &[f64],
) -> Result<Vec<f64>, Fault> {
    math_list(ch, caps, x, |w| {
        w.u8(function as u8);
    })
}

/// `Math.pow(base, x)` for each x.
pub fn pow_of<T: Transport>(
    ch: &mut Channel<T>,
    caps: &Caps,
    base: f64,
    x: &[f64],
) -> Result<Vec<f64>, Fault> {
    math_list(ch, caps, x, |w| put_f64(w.u8(POW).u8(CONSTANT_BASE), base))
}

/// `Math.pow(x, exponent)` for each x.
pub fn pow_to<T: Transport>(
    ch: &mut Channel<T>,
    caps: &Caps,
    x: &[f64],
    exponent: f64,
) -> Result<Vec<f64>, Fault> {
    math_list(ch, caps, x, |w| {
        put_f64(w.u8(POW).u8(CONSTANT_EXPONENT), exponent);
    })
}

fn math_list<T: Transport>(
    ch: &mut Channel<T>,
    caps: &Caps,
    x: &[f64],
    head: impl Fn(&mut Writer),
) -> Result<Vec<f64>, Fault> {
    list(
        ch,
        caps,
        OP_MATH,
        x,
        |_| 8,
        |w, part| {
            head(w);
            w.count(part.len())?;
            part.iter().for_each(|v| put_f64(w, *v));
            Ok(())
        },
        read_f64,
    )?
    .all()
}

/// `Math.pow(x, y)` for each pair.
pub fn pow<T: Transport>(
    ch: &mut Channel<T>,
    caps: &Caps,
    pairs: &[(f64, f64)],
) -> Result<Vec<f64>, Fault> {
    list(
        ch,
        caps,
        OP_MATH,
        pairs,
        |_| 16,
        |w, part| {
            w.u8(POW).u8(TWO_COLUMNS).count(part.len())?;
            part.iter().for_each(|(x, _)| put_f64(w, *x));
            part.iter().for_each(|(_, y)| put_f64(w, *y));
            Ok(())
        },
        read_f64,
    )?
    .all()
}

const PHRED_SCORE: u8 = 0;
const ERROR_PROBABILITY: u8 = 1;
const CYCLE: u8 = 2;
const END: u8 = 3;
const BISULFITE_BASES_EQUAL: u8 = 4;
const UPPER_CASE: u8 = 5;

/// A call of COLUMNS; `put` writes the columns of some items.
fn column_list<T: Transport, I, R>(
    ch: &mut Channel<T>,
    caps: &Caps,
    (call, width): (u8, usize),
    items: &[I],
    put: impl Fn(&mut Writer, &[I]),
    read: impl Fn(&mut Reader<'_>) -> Result<R, WireError>,
) -> Result<Results<R>, Fault> {
    list(
        ch,
        caps,
        OP_COLUMNS,
        items,
        |_| width,
        |w, part| {
            put(w.u8(call).count(part.len())?, part);
            Ok(())
        },
        read,
    )
}

/// `QualityUtil.getErrorProbabilityFromPhredScore(score)`. It raises outside 0
/// to 100, so ask once for all of these and keep the table.
pub fn error_probabilities<T: Transport>(
    ch: &mut Channel<T>,
    caps: &Caps,
    scores: &[i32],
) -> Result<Results<f64>, Fault> {
    let put = |w: &mut Writer, part: &[i32]| {
        for s in part {
            w.i32(*s);
        }
    };
    column_list(ch, caps, (ERROR_PROBABILITY, 4), scores, put, read_f64)
}

/// `QualityUtil.getPhredScoreFromErrorProbability(probability)`.
pub fn phred_scores<T: Transport>(
    ch: &mut Channel<T>,
    caps: &Caps,
    probabilities: &[f64],
) -> Result<Vec<i32>, Fault> {
    let put = |w: &mut Writer, part: &[f64]| part.iter().for_each(|p| put_f64(w, *p));
    column_list(ch, caps, (PHRED_SCORE, 8), probabilities, put, |r| r.i32())?.all()
}

/// `CoordMath.getCycle(negative, read length, index)`. Ask once for each strand
/// and read length and keep the table.
pub fn cycles<T: Transport>(
    ch: &mut Channel<T>,
    caps: &Caps,
    bases: &[(bool, i32, i32)],
) -> Result<Vec<i32>, Fault> {
    let put = |w: &mut Writer, part: &[(bool, i32, i32)]| {
        for (negative, _, _) in part {
            w.bool(*negative);
        }
        for (_, length, _) in part {
            w.i32(*length);
        }
        for (_, _, index) in part {
            w.i32(*index);
        }
    };
    column_list(ch, caps, (CYCLE, 9), bases, put, |r| r.i32())?.all()
}

/// `CoordMath.getEnd(start, length)`.
pub fn ends<T: Transport>(
    ch: &mut Channel<T>,
    caps: &Caps,
    blocks: &[(i32, i32)],
) -> Result<Vec<i32>, Fault> {
    let put = |w: &mut Writer, part: &[(i32, i32)]| {
        for (start, _) in part {
            w.i32(*start);
        }
        for (_, length) in part {
            w.i32(*length);
        }
    };
    column_list(ch, caps, (END, 8), blocks, put, |r| r.i32())?.all()
}

/// `SequenceUtil.bisulfiteBasesEqual(negative, read base, reference base)`. Ask
/// once for all of them and keep the table.
pub fn bisulfite_bases_equal<T: Transport>(
    ch: &mut Channel<T>,
    caps: &Caps,
    bases: &[(bool, u8, u8)],
) -> Result<Vec<bool>, Fault> {
    let put = |w: &mut Writer, part: &[(bool, u8, u8)]| {
        for (negative, _, _) in part {
            w.bool(*negative);
        }
        for (_, read, _) in part {
            w.u8(*read);
        }
        for (_, _, reference) in part {
            w.u8(*reference);
        }
    };
    let width = (BISULFITE_BASES_EQUAL, 3);
    column_list(ch, caps, width, bases, put, |r| r.bool())?.all()
}

/// `StringUtil.toUpperCase(byte)`. Ask once for all 256 and keep the table.
pub fn upper_case<T: Transport>(
    ch: &mut Channel<T>,
    caps: &Caps,
    bytes: &[u8],
) -> Result<Vec<u8>, Fault> {
    let put = |w: &mut Writer, part: &[u8]| {
        w.bytes(part);
    };
    column_list(ch, caps, (UPPER_CASE, 1), bytes, put, |r| r.u8())?.all()
}

/// A Commons Math 3.6.1 binomial stream. Validation stays deferred until the
/// first sample request, even when the caller requests zero draws.
#[derive(Debug)]
pub struct Binomial {
    distribution: Result<BinomialDistribution, MathError>,
    rng: Box<Well19937c>,
    pending: Option<MathError>,
}

fn sampling_error(error: MathError) -> Fault {
    Fault::InvalidInput(error.to_string())
}

impl Binomial {
    pub fn new(seed: i64, trials: i32, p: f64) -> Self {
        Self {
            distribution: BinomialDistribution::new(trials, p),
            rng: Box::new(Well19937c::from_i64(seed)),
            pending: None,
        }
    }
    /// Return the completed prefix before reporting a later draw's error.
    pub fn sample<T: Transport>(
        &mut self,
        ch: &mut Channel<T>,
        caps: &Caps,
        count: usize,
    ) -> Result<Vec<i32>, Fault> {
        ch.flush()?;
        let distribution = self.distribution.map_err(sampling_error)?;
        if let Some(error) = self.pending.take() {
            return Err(sampling_error(error));
        }
        let n = count.min(caps.records as usize);
        let mut samples = Vec::with_capacity(n);
        for _ in 0..n {
            match distribution.sample(&mut *self.rng) {
                Ok(value) => samples.push(value),
                Err(error) if samples.is_empty() => return Err(sampling_error(error)),
                Err(error) => {
                    self.pending = Some(error);
                    break;
                }
            }
        }
        Ok(samples)
    }
    pub fn release<T: Transport>(self, _ch: &mut Channel<T>) -> Result<(), Fault> {
        Ok(())
    }
}

/// Permutations own their state locally. Java int and long seeds are distinct.
#[derive(Debug)]
pub struct Permutations {
    rng: Box<MersenneTwister>,
}
impl Permutations {
    pub fn new(seed: i64) -> Self {
        Self {
            rng: Box::new(MersenneTwister::from_i64(seed)),
        }
    }
    /// Original CalculateFingerprintMetrics uses this overload with 42.
    pub fn from_i32(seed: i32) -> Self {
        Self {
            rng: Box::new(MersenneTwister::from_i32(seed)),
        }
    }
    pub fn next<T: Transport>(
        &mut self,
        ch: &mut Channel<T>,
        _caps: &Caps,
        (n, k): (i32, i32),
        times: usize,
    ) -> Result<Vec<Vec<i32>>, Fault> {
        if times == 0 {
            return Ok(Vec::new());
        }
        ch.flush()?;
        (0..times)
            .map(|_| self.rng.next_permutation(n, k).map_err(sampling_error))
            .collect()
    }
    pub fn release<T: Transport>(self, _ch: &mut Channel<T>) -> Result<(), Fault> {
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use rupicard_boundary::batch::Requested;
    struct NoJvm;
    impl Transport for NoJvm {
        fn call(&mut self, _: u8, _: u8, _: i64, _: &[u8], _: &mut [u8]) -> Result<i64, String> {
            panic!("unexpected JVM call")
        }
    }
    fn caps() -> Caps {
        Caps {
            requested: Requested::Default,
            records: 3,
            bytes: 64,
        }
    }
    #[test]
    fn binomial_is_independent_of_batch_size() {
        let mut ch = Channel::new(NoJvm);
        let mut small = Binomial::new(51, 40, 0.25);
        let mut single = Binomial::new(51, 40, 0.25);
        let cap = caps();
        let large = Caps { records: 16, ..cap };
        let mut draws = Vec::new();
        for n in [9, 6, 3] {
            draws.extend(small.sample(&mut ch, &cap, n).unwrap());
        }
        assert_eq!(draws.len(), 9);
        assert_eq!(draws, single.sample(&mut ch, &large, 9).unwrap());
        assert!(matches!(
            Binomial::new(0, -1, 0.5).sample(&mut ch, &cap, 0),
            Err(Fault::InvalidInput(_))
        ));
        small.release(&mut ch).unwrap();
        single.release(&mut ch).unwrap();
    }
    #[test]
    fn no_draw_on_validation_error() {
        let mut ch = Channel::new(NoJvm);
        let mut p = Permutations::from_i32(42);
        let cap = caps();
        assert!(p.next(&mut ch, &cap, (3, 4), 0).unwrap().is_empty());
        assert!(matches!(
            p.next(&mut ch, &cap, (3, 4), 1),
            Err(Fault::InvalidInput(_))
        ));
        assert_eq!(
            p.next(&mut ch, &cap, (3, 3), 2).unwrap(),
            [vec![2, 1, 0], vec![1, 0, 2]]
        );
        p.release(&mut ch).unwrap();
    }
}

/// A `MessageDigest`.
#[derive(Debug)]
pub struct Digest {
    handle: i64,
}

impl Digest {
    /// `MessageDigest.getInstance(algorithm)`.
    pub fn new<T: Transport>(ch: &mut Channel<T>, algorithm: &str) -> Result<Digest, Fault> {
        ch.req().str(algorithm)?.i32(0);
        let (handle, texts) = Digest::answer(ch, 0)?;
        if !texts.is_empty() {
            return Err(Fault::Internal("a digest of nothing".into()));
        }
        Ok(Digest { handle })
    }

    /// Its handle.
    pub fn handle(&self) -> i64 {
        self.handle
    }

    /// For each sequence `reset()`, `update(sequence)` and `new BigInteger(1,
    /// digest()).toString(16)`, which has no leading zeros: Picard adds them
    /// itself. A long sequence goes to Java in pieces.
    pub fn hash<T: Transport, B: AsRef<[u8]>>(
        &self,
        ch: &mut Channel<T>,
        caps: &Caps,
        sequences: &[B],
    ) -> Result<Vec<JavaString>, Fault> {
        let most = (caps.bytes as usize).max(1);
        let pieces: Vec<(bool, &[u8])> = sequences
            .iter()
            .flat_map(|s| {
                let s = s.as_ref();
                let n = s.len().div_ceil(most).max(1);
                (0..n).map(move |i| {
                    let to = s.len().min((i + 1) * most);
                    (i + 1 == n, &s[i * most..to])
                })
            })
            .collect();
        let mut texts = Vec::with_capacity(sequences.len());
        let mut rest = &pieces[..];
        while !rest.is_empty() {
            let (part, behind) = rest.split_at(cut(caps, rest, |(_, b)| 5 + b.len()));
            rest = behind;
            let w = ch.req();
            w.count(part.len())?;
            for (last, b) in part {
                w.bool(*last).count(b.len())?.bytes(b);
            }
            texts.extend(Digest::answer(ch, self.handle)?.1);
        }
        if texts.len() != sequences.len() {
            return Err(Fault::Internal(format!(
                "{} digests of {} sequences",
                texts.len(),
                sequences.len()
            )));
        }
        Ok(texts)
    }

    fn answer<T: Transport>(
        ch: &mut Channel<T>,
        handle: i64,
    ) -> Result<(i64, Vec<JavaString>), Fault> {
        let mut r = ch.call_ok(SERVICE, OP_DIGEST, handle)?;
        let h = read_handle(&mut r, handle)?;
        let texts = read_strings(&mut r)?;
        r.end()?;
        Ok((h, texts))
    }

    /// Frees Java's object.
    pub fn release<T: Transport>(self, ch: &mut Channel<T>) -> Result<(), Fault> {
        release(ch, self.handle)
    }
}

/// FormatUtil.format(a / b). The flag selects single precision division.
pub fn metric_ratios<T: Transport>(
    ch: &mut Channel<T>,
    caps: &Caps,
    ratios: &[(bool, f64, f64)],
) -> Result<Vec<JavaString>, Fault> {
    list(
        ch,
        caps,
        OP_METRIC_RATIOS,
        ratios,
        |_| 17,
        |w, part| {
            w.count(part.len())?;
            for &(single, a, b) in part {
                w.u8(u8::from(single));
                put_f64(w, a);
                put_f64(w, b);
            }
            Ok(())
        },
        |r| r.java(),
    )?
    .all()
}

/// DecimalFormat("0.0000%") on the double quotients, including 0/0.
pub fn percent_ratios<T: Transport>(
    ch: &mut Channel<T>,
    caps: &Caps,
    ratios: &[(i64, i64)],
) -> Result<Vec<JavaString>, Fault> {
    list(
        ch,
        caps,
        OP_PERCENT_RATIOS,
        ratios,
        |_| 16,
        |w, part| {
            w.count(part.len())?;
            for &(a, b) in part {
                w.i64(a).i64(b);
            }
            Ok(())
        },
        |r| r.java(),
    )?
    .all()
}

/// Paired integer and double columns via HTSJDK FormatUtil.
pub const OP_FORMAT_NUMBERS: u8 = 15;

/// Parse two columns in row order, retaining the first failure.
pub fn parse_numbers<T: Transport>(
    ch: &mut Channel<T>,
    caps: &Caps,
    rows: &[(&JavaString, &JavaString)],
) -> Result<Results<(i32, f64)>, Fault> {
    list(
        ch,
        caps,
        OP_FORMAT_NUMBERS,
        rows,
        |(a, b)| text_size(Some(*a)) + text_size(Some(*b)),
        |w, part| {
            w.bool(true).count(part.len())?;
            for (a, b) in part {
                w.java(a)?.java(b)?;
            }
            Ok(())
        },
        |r| Ok((r.i32()?, read_f64(r)?)),
    )
}

/// Format two columns, preserving HTSJDK's locale, rounding mode and non-finite symbols.
pub fn format_numbers<T: Transport>(
    ch: &mut Channel<T>,
    caps: &Caps,
    rows: &[(i32, f64)],
) -> Result<Vec<(JavaString, JavaString)>, Fault> {
    list(
        ch,
        caps,
        OP_FORMAT_NUMBERS,
        rows,
        |_| 12,
        |w, part| {
            w.bool(false).count(part.len())?;
            for (a, b) in part {
                put_f64(w.i32(*a), *b);
            }
            Ok(())
        },
        |r| Ok((r.java()?, r.java()?)),
    )?
    .all()
}

/// Ordered draws from one seeded java.util.Random, including Collections.shuffle.
pub const OP_RANDOM: u8 = 16;

/// State lives in Java until release. A shuffle is never split into sub-shuffles.
#[derive(Debug)]
pub struct JavaRandom {
    seed: i64,
    handle: i64,
    batch: usize,
}

impl JavaRandom {
    /// Create the generator lazily on the first call.
    pub fn new(seed: i64, caps: &Caps) -> Self {
        Self {
            seed,
            handle: 0,
            batch: (caps.records as usize).min(caps.bytes as usize / 8).max(1),
        }
    }

    fn draw<T: Transport, R>(
        &mut self,
        ch: &mut Channel<T>,
        method: u8,
        count: usize,
        bounds: &[i32],
        decode: impl Fn(i64) -> R,
    ) -> Result<Vec<R>, Fault> {
        let mut values = Vec::with_capacity(count);
        while values.len() < count {
            let start = values.len();
            let n = self.batch.min(count - start);
            let w = ch.req();
            if self.handle == 0 {
                w.i64(self.seed);
            }
            let op = if method == 6 && start != 0 { 7 } else { method };
            w.u8(op).count(n)?;
            if op == 6 {
                w.count(count)?;
            }
            if op == 1 {
                for &bound in &bounds[start..start + n] {
                    w.i32(bound);
                }
            }
            let mut r = ch.call_ok(SERVICE, OP_RANDOM, self.handle)?;
            self.handle = read_handle(&mut r, self.handle)?;
            for _ in 0..n {
                values.push(decode(r.i64()?));
            }
            r.end()?;
        }
        Ok(values)
    }

    /// nextInt().
    pub fn ints<T: Transport>(&mut self, ch: &mut Channel<T>, n: usize) -> Result<Vec<i32>, Fault> {
        self.draw(ch, 0, n, &[], |v| v as i32)
    }
    /// nextInt(bound), in the order supplied.
    pub fn bounded<T: Transport>(
        &mut self,
        ch: &mut Channel<T>,
        bounds: &[i32],
    ) -> Result<Vec<i32>, Fault> {
        self.draw(ch, 1, bounds.len(), bounds, |v| v as i32)
    }
    /// nextDouble().
    pub fn doubles<T: Transport>(
        &mut self,
        ch: &mut Channel<T>,
        n: usize,
    ) -> Result<Vec<f64>, Fault> {
        self.draw(ch, 2, n, &[], |v| f64::from_bits(v as u64))
    }
    /// nextFloat().
    pub fn floats<T: Transport>(
        &mut self,
        ch: &mut Channel<T>,
        n: usize,
    ) -> Result<Vec<f32>, Fault> {
        self.draw(ch, 3, n, &[], |v| f32::from_bits(v as u32))
    }
    /// nextLong().
    pub fn longs<T: Transport>(
        &mut self,
        ch: &mut Channel<T>,
        n: usize,
    ) -> Result<Vec<i64>, Fault> {
        self.draw(ch, 4, n, &[], |v| v)
    }
    /// nextBoolean().
    pub fn booleans<T: Transport>(
        &mut self,
        ch: &mut Channel<T>,
        n: usize,
    ) -> Result<Vec<bool>, Fault> {
        self.draw(ch, 5, n, &[], |v| v != 0)
    }
    /// Collections.shuffle on positions 0..n.
    pub fn shuffle<T: Transport>(
        &mut self,
        ch: &mut Channel<T>,
        n: usize,
    ) -> Result<Vec<usize>, Fault> {
        self.draw(ch, 6, n, &[], |v| v as usize)
    }
    /// Release the Java handle, if used.
    pub fn release<T: Transport>(self, ch: &mut Channel<T>) -> Result<(), Fault> {
        release(ch, self.handle)
    }
}

/// Integer text via NumberFormat.getIntegerInstance or a specified DecimalFormat.
pub const OP_INTEGER_TEXT: u8 = 17;

/// Format whole integer columns with the front JVM's locale.
pub fn integer_text<T: Transport>(
    ch: &mut Channel<T>,
    caps: &Caps,
    pattern: Option<&str>,
    items: &[i32],
) -> Result<Vec<String>, Fault> {
    list(
        ch,
        caps,
        OP_INTEGER_TEXT,
        items,
        |_| 32,
        |w, part| {
            w.str_opt(pattern)?.count(part.len())?;
            for &v in part {
                w.i32(v);
            }
            Ok(())
        },
        |r| r.str(),
    )?
    .all()
}

/// Hash an HTSJDK program header, including its Java attribute map.
pub const OP_PROGRAM_HASH: u8 = 18;

/// Used to seed Random when a previous DownsampleSam did not record its seed.
pub fn program_hash<T: Transport>(
    ch: &mut Channel<T>,
    id: &str,
    attributes: &[(String, String)],
) -> Result<i32, Fault> {
    let w = ch.req();
    w.str(id)?.count(attributes.len())?;
    for (k, _) in attributes {
        w.str(k)?;
    }
    w.count(attributes.len())?;
    for (_, v) in attributes {
        w.str(v)?;
    }
    let mut r = ch.call_ok(SERVICE, OP_PROGRAM_HASH, 0)?;
    let hash = r.i32()?;
    r.end()?;
    Ok(hash)
}
/// Batched key operations on one collector's Gene and Transcript objects.
/// The transcript id is also the id of a newly allocated coverage array.
pub enum RnaStep<'a> {
    /// Gene key in detector insertion order.
    Gene(Key),
    /// One reached isoform of the preceding gene, in refFlat order.
    Transcript(usize, JavaString, [i32; 4], &'a [(i32, i32)]),
    /// The initial getAll for the loaded-gene count.
    Loaded,
    /// Representative gene index, range, block count and run length.
    Overlaps(usize, i32, i32, usize, i32),
    /// Traverse the coverage keys and build the set of candidate genes.
    Candidates,
    /// One decision per candidate gene, in set order.
    Best(Option<(usize, f64)>),
    /// Traverse best values, then entries.
    Rank,
    /// Insert a qualifying transcript into the last map.
    Select(usize),
    /// Traverse the last map.
    Selected,
}

impl RnaStep<'_> {
    fn size(&self) -> usize {
        match self {
            Self::Gene(k) => 1 + k.size(),
            Self::Transcript(_, name, _, exons) => 30 + 2 * name.len() + 8 * exons.len(),
            Self::Overlaps(..) => 21,
            Self::Best(_) => 13,
            Self::Select(_) => 5,
            _ => 1,
        }
    }

    fn write(&self, w: &mut Writer) -> Result<(), WireError> {
        match self {
            Self::Gene(k) => k.write(w.u8(0))?,
            Self::Transcript(id, name, coords, exons) => {
                w.u8(1).count(*id)?.java(name)?;
                for c in coords {
                    w.i32(*c);
                }
                w.count(exons.len())?;
                for &(lo, hi) in *exons {
                    w.i32(lo).i32(hi);
                }
            }
            Self::Loaded => {
                w.u8(2);
            }
            Self::Overlaps(gene, start, end, blocks, repeats) => {
                w.u8(3)
                    .count(*gene)?
                    .i32(*start)
                    .i32(*end)
                    .count(*blocks)?
                    .i32(*repeats);
            }
            Self::Candidates => {
                w.u8(4);
            }
            Self::Best(choice) => {
                w.u8(5);
                if let Some((id, mean)) = choice {
                    put_f64(w.count(*id)?, *mean);
                } else {
                    put_f64(w.i32(-1), 0.);
                }
            }
            Self::Rank => {
                w.u8(6);
            }
            Self::Select(id) => {
                w.u8(7).count(*id)?;
            }
            Self::Selected => {
                w.u8(8);
            }
        }
        Ok(())
    }
}

/// A single handle preserves key identity across all three maps and all batches.
#[derive(Default)]
pub struct RnaOrder(i64);

/// Results of one phase of the RNA order service.
#[derive(Default)]
pub struct RnaResult {
    /// Equal keys mapped to the same coverage array (Candidates), or final
    /// (transcript, coverage) entries in iteration order (Selected).
    pub owners: Vec<(usize, usize)>,
    /// Candidate transcripts in nested gene/isoform order, or best-map keys.
    pub ids: Vec<usize>,
    /// Best-map values, before sorting.
    pub means: Vec<f64>,
}

impl RnaOrder {
    /// Only the last step of a phase asks for a response.
    pub fn apply<T: Transport>(
        &mut self,
        ch: &mut Channel<T>,
        caps: &Caps,
        mut steps: &[RnaStep<'_>],
    ) -> Result<RnaResult, Fault> {
        let mut result = RnaResult::default();
        while !steps.is_empty() {
            let (batch, rest) = steps.split_at(cut(caps, steps, RnaStep::size));
            steps = rest;
            let w = ch.req().count(batch.len())?;
            for step in batch {
                step.write(w)?;
            }
            let mut r = ch.call_ok(SERVICE, 19, self.0)?;
            self.0 = read_handle(&mut r, self.0)?;
            match batch.last() {
                Some(RnaStep::Candidates) => {
                    for _ in 0..r.count(8)? {
                        result.owners.push((r.count(0)?, r.count(0)?));
                    }
                    while r.remaining() != 0 {
                        result.ids.push(r.count(0)?);
                    }
                }
                Some(RnaStep::Rank) => {
                    let n = r.count(12)?;
                    for _ in 0..n {
                        result.means.push(read_f64(&mut r)?);
                    }
                    for _ in 0..n {
                        result.ids.push(r.count(0)?);
                    }
                }
                Some(RnaStep::Selected) => {
                    while r.remaining() != 0 {
                        result.owners.push((r.count(0)?, r.count(0)?));
                    }
                }
                _ => {}
            }
            r.end()?;
        }
        Ok(result)
    }

    /// Free all keys and containers together.
    pub fn release<T: Transport>(self, ch: &mut Channel<T>) -> Result<(), Fault> {
        release(ch, self.0)
    }
}

const OP_PRIORITY_ORDER: u8 = 20;
const OP_SORTED_STRINGS: u8 = 21;

/// The JVM chooses among equal heads, preserving the same queue across batches.
#[derive(Default)]
pub struct PriorityOrder(i64);

impl PriorityOrder {
    /// Offer one nonempty run of keys (or none) and poll at most `limit`
    /// stream IDs. Polling stops whenever a run needs to be replenished.
    pub fn step<T: Transport>(
        &mut self,
        ch: &mut Channel<T>,
        stream: usize,
        keys: &[(i32, i32)],
        limit: usize,
    ) -> Result<Vec<usize>, Fault> {
        let w = ch.req().count(limit)?.count(stream)?.count(keys.len())?;
        for &(first, second) in keys {
            w.i32(first).i32(second);
        }
        let mut r = ch.call_ok(SERVICE, OP_PRIORITY_ORDER, self.0)?;
        self.0 = read_handle(&mut r, self.0)?;
        let mut result = Vec::new();
        while r.remaining() > 0 {
            result.push(r.count(0)?);
        }
        r.end()?;
        Ok(result)
    }

    /// Release the queue, including any remaining heads.
    pub fn release<T: Transport>(self, ch: &mut Channel<T>) -> Result<(), Fault> {
        release(ch, self.0)
    }
}

/// Iterate a Java TreeSet of strings in natural order (CollectHsMetrics).
pub fn sorted_strings<T: Transport>(
    ch: &mut Channel<T>,
    values: &[JavaString],
) -> Result<Vec<JavaString>, Fault> {
    let w = ch.req().count(values.len())?;
    for name in values {
        w.java(name)?;
    }
    let mut r = ch.call_ok(SERVICE, OP_SORTED_STRINGS, 0)?;
    let result = read_strings(&mut r)?;
    r.end()?;
    Ok(result)
}

/// A reusable HashMap, with paged key traversal and optional clear or set copy.
/// Unlike ORDER it never needs to retain a step number or historic keys.
#[derive(Default)]
pub struct MapKeys {
    handle: i64,
    changes: Vec<(bool, Value)>,
    bytes: usize,
}

const OP_MAP_KEYS: u8 = 22;

impl MapKeys {
    /// Queue a put or remove, flushing at the request caps.
    pub fn update<T: Transport>(
        &mut self,
        ch: &mut Channel<T>,
        caps: &Caps,
        key: Value,
        put: bool,
    ) -> Result<(), Fault> {
        let size = 1 + value_size(&key);
        if self.bytes + size > caps.bytes as usize || self.changes.len() == caps.records as usize {
            self.flush(ch)?;
        }
        self.changes.push((put, key));
        self.bytes += size;
        Ok(())
    }

    fn flush<T: Transport>(&mut self, ch: &mut Channel<T>) -> Result<(), Fault> {
        if self.changes.is_empty() {
            return Ok(());
        }
        let w = ch.req();
        w.u8(0).count(self.changes.len())?;
        for (put, key) in self.changes.drain(..) {
            key.write(w.bool(put))?;
        }
        self.bytes = 0;
        let mut r = ch.call_ok(SERVICE, OP_MAP_KEYS, self.handle)?;
        self.handle = read_handle(&mut r, self.handle)?;
        r.end()?;
        Ok(())
    }

    /// Walk keySet(), optionally clearing the same map afterwards.
    pub fn keys<T: Transport>(
        &mut self,
        ch: &mut Channel<T>,
        caps: &Caps,
        clear: bool,
    ) -> Result<Vec<Value>, Fault> {
        self.read(ch, caps, if clear { 2 } else { 1 }, None)
    }

    /// Walk new HashSet<>(map.keySet()) after an optional add.
    pub fn copied_set<T: Transport>(
        &mut self,
        ch: &mut Channel<T>,
        caps: &Caps,
        extra: Option<Value>,
    ) -> Result<Vec<Value>, Fault> {
        self.read(ch, caps, 3, extra)
    }

    fn read<T: Transport>(
        &mut self,
        ch: &mut Channel<T>,
        caps: &Caps,
        mut op: u8,
        extra: Option<Value>,
    ) -> Result<Vec<Value>, Fault> {
        self.flush(ch)?;
        let mut result = Vec::new();
        loop {
            let w = ch.req();
            w.u8(op).i32(caps.records as i32).i32(caps.bytes as i32);
            if op == 3 {
                w.bool(extra.is_some());
                if let Some(value) = &extra {
                    value.write(w)?;
                }
            }
            let mut r = ch.call_ok(SERVICE, OP_MAP_KEYS, self.handle)?;
            self.handle = read_handle(&mut r, self.handle)?;
            while r.bool()? {
                result.push(Value::read(&mut r)?);
            }
            let more = r.bool()?;
            r.end()?;
            if !more {
                return Ok(result);
            }
            op = 4;
        }
    }

    /// Discard queued changes and release a live map even on early termination.
    pub fn release<T: Transport>(self, ch: &mut Channel<T>) -> Result<(), Fault> {
        release(ch, self.handle)
    }
}
