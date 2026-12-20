//! Service family 0, Runtime (PLAN-v1 3.3 and 3.4): the handshake, the Java
//! tally, handles and tokens, and the JDK operations of the command-line
//! template (properties, dates, host name, memory, formatting), with its
//! effects (printing, logging through HTSJDK `Log`, system properties and the
//! HTSJDK and GKL global settings). Java side: `org.rupicard.boot.svc.Family0`.

use rupicard_boundary::channel::{Channel, Fault, Transport};
use rupicard_boundary::tally::{JavaTally, SourceCount};
use rupicard_boundary::token::Token;
use rupicard_boundary::value::Value;
use rupicard_boundary::wire::{JavaString, Reader, WireError, Writer};

/// The family number.
pub const SERVICE: u8 = 0;
/// The protocol version both sides speak.
pub const PROTOCOL: i32 = 2;

/// Delivers a parked response (answered by `Boot.call` itself).
pub const OP_FETCH: u8 = 0;
/// The handshake.
pub const OP_HANDSHAKE: u8 = 1;
/// The Java dispatcher's counters.
pub const OP_TALLY: u8 = 2;
/// Runs the effect log.
pub const OP_REPLAY: u8 = 3;
/// Resumes a session.
pub const OP_RESUME: u8 = 4;
/// Closes a session.
pub const OP_CLOSE_SESSION: u8 = 5;
/// Releases an object handle.
pub const OP_RELEASE: u8 = 6;
/// Releases a token.
pub const OP_TOKEN_RELEASE: u8 = 7;
/// `instanceof` on a token's Throwable, by class name.
pub const OP_TOKEN_INSTANCEOF: u8 = 8;
/// Constructs a Throwable and returns its token.
pub const OP_NEW_THROWABLE: u8 = 9;
/// `System.getProperty`.
pub const OP_GET_PROPERTY: u8 = 10;
/// `new Date()`: millis and `toString()`.
pub const OP_NOW: u8 = 11;
/// `new Date(millis).toString()`.
pub const OP_DATE_STRING: u8 = 12;
/// `InetAddress.getLocalHost().getHostName()`.
pub const OP_HOSTNAME: u8 = 13;
/// `Runtime` memory figures.
pub const OP_MEMORY: u8 = 14;
/// `String.format` with typed values.
pub const OP_FORMAT: u8 = 15;
/// `new DecimalFormat(pattern).format(double)`.
pub const OP_DECIMAL_FORMAT: u8 = 16;
/// `System.getenv`.
pub const OP_GET_ENV: u8 = 17;
/// HTSJDK and Picard global state read-backs.
pub const OP_HTS_QUERY: u8 = 18;
/// `String.valueOf` of a typed value.
pub const OP_TO_STRING: u8 = 19;
/// An operation on `new File(path)`.
pub const OP_FILE: u8 = 20;
/// `IOUtil.getDefaultTmpDir()`.
pub const OP_DEFAULT_TMP_DIR: u8 = 21;
/// An operation on `new HtsPath(raw)` or `IOUtil.getPath(uri)`.
pub const OP_HTS_PATH: u8 = 22;
/// `first.addSuppressed(second)`.
pub const OP_TOKEN_SUPPRESS: u8 = 23;
/// Checks fields that a family reads by reflection.
pub const OP_CHECK_FIELDS: u8 = 24;
/// A number from a text, as the JDK reads it.
pub const OP_PARSE_NUMBER: u8 = 25;
/// `String.split(separator, limit)` of each text.
pub const OP_SPLIT: u8 = 26;
/// `new StringHeader(text)` of each text.
pub const OP_STRING_HEADER: u8 = 27;
/// `StringUtils.isNotBlank`.
pub const OP_NOT_BLANK: u8 = 28;
/// Texts joined by a library method.
pub const OP_JOIN: u8 = 29;
/// `getPackage().getName()` of a class.
pub const OP_PACKAGE_NAME: u8 = 30;

/// Print to System.out or System.err.
pub const EFFECT_PRINT: u8 = 0;
/// Flush System.out or System.err.
pub const EFFECT_FLUSH: u8 = 1;
/// Log through HTSJDK `Log`.
pub const EFFECT_LOG: u8 = 2;
/// `System.setProperty` / `clearProperty`.
pub const EFFECT_SET_PROPERTY: u8 = 3;
/// A template global setting.
pub const EFFECT_HTS_GLOBAL: u8 = 4;

fn wire(e: WireError) -> Fault {
    Fault::from(e)
}

/// What the handshake reports about the JVM the boot jar runs in.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Handshake {
    /// Protocol version.
    pub protocol: i32,
    /// The JVM's pid.
    pub pid: i64,
    /// True when the test family is enabled.
    pub self_test: bool,
    /// `java.runtime.version`.
    pub runtime_version: Option<String>,
    /// `java.home`.
    pub java_home: Option<String>,
    /// `java.class.path`.
    pub class_path: Option<String>,
    /// `rupicard.core`.
    pub core: Option<String>,
    /// `rupicard.route`.
    pub route: Option<String>,
    /// `rupicard.launcher`.
    pub launcher: Option<String>,
    /// `sun.java.command`.
    pub java_command: Option<String>,
    /// Where `Boot` was loaded from (a URL).
    pub boot_location: Option<String>,
    /// The URL of the `picard/cmdline/PicardCommandLine.class` resource.
    pub entry_resource: Option<String>,
    /// The application arguments (tool name first).
    pub args: Vec<JavaString>,
}

/// HANDSHAKE.
pub fn handshake<T: Transport>(ch: &mut Channel<T>) -> Result<Handshake, Fault> {
    ch.req().i32(PROTOCOL);
    let mut r = ch.call_ok(SERVICE, OP_HANDSHAKE, 0)?;
    let h = Handshake {
        protocol: r.i32()?,
        pid: r.i64()?,
        self_test: r.bool()?,
        runtime_version: r.str_opt()?,
        java_home: r.str_opt()?,
        class_path: r.str_opt()?,
        core: r.str_opt()?,
        route: r.str_opt()?,
        launcher: r.str_opt()?,
        java_command: r.str_opt()?,
        boot_location: r.str_opt()?,
        entry_resource: r.str_opt()?,
        args: {
            let n = r.count(4)?;
            let mut v = Vec::with_capacity(n);
            for _ in 0..n {
                v.push(r.java()?);
            }
            v
        },
    };
    r.end()?;
    if h.protocol != PROTOCOL {
        return Err(Fault::Internal(format!(
            "the boot jar speaks protocol {}",
            h.protocol
        )));
    }
    Ok(h)
}

/// TALLY: the Java dispatcher's counters. Call it last: it counts itself, and
/// calls after it are not in its answer.
pub fn java_tally<T: Transport>(ch: &mut Channel<T>) -> Result<JavaTally, Fault> {
    ch.req();
    let mut r = ch.call_ok(SERVICE, OP_TALLY, 0)?;
    let mut t = JavaTally {
        invalid_calls: r.i64()?,
        ..JavaTally::default()
    };
    let n = r.count(10)?;
    for _ in 0..n {
        let s = r.u8()?;
        let o = r.u8()?;
        let c = r.i64()?;
        t.calls.insert((s, o), c as u64);
    }
    let m = r.count(29)?;
    for _ in 0..m {
        t.sources.push(SourceCount {
            kind: r.str()?,
            batches: r.i64()? as u64,
            records: r.i64()? as u64,
            largest: r.i64()? as u64,
        });
    }
    t.sessions_opened = r.i64()? as u64;
    t.sessions_closed = r.i64()? as u64;
    t.peak_handles = r.i32()? as u64;
    t.live_handles = r.i32()? as u64;
    t.peak_tokens = r.i32()? as u64;
    t.live_tokens = r.i32()? as u64;
    t.undelivered_tickets = r.i32()? as u64;
    r.end()?;
    Ok(t)
}

fn unit<T: Transport>(ch: &mut Channel<T>, op: u8, handle: i64) -> Result<(), Fault> {
    ch.call_ok(SERVICE, op, handle)?.end().map_err(wire)
}

/// RELEASE an object handle.
pub fn release<T: Transport>(ch: &mut Channel<T>, handle: i64) -> Result<(), Fault> {
    ch.req();
    unit(ch, OP_RELEASE, handle)
}

/// TOKEN_RELEASE: the Throwable was handled; Java forgets it.
pub fn token_release<T: Transport>(ch: &mut Channel<T>, token: i64) -> Result<(), Fault> {
    ch.req();
    unit(ch, OP_TOKEN_RELEASE, token)
}

/// TOKEN_INSTANCEOF: is the token's Throwable an instance of the class (or
/// interface) with this binary name? No class is loaded to answer.
pub fn token_instanceof<T: Transport>(
    ch: &mut Channel<T>,
    token: i64,
    class: &str,
) -> Result<bool, Fault> {
    ch.req().str(class)?;
    let mut r = ch.call_ok(SERVICE, OP_TOKEN_INSTANCEOF, token)?;
    let b = r.bool()?;
    r.end()?;
    Ok(b)
}

/// TOKEN_SUPPRESS: `first.addSuppressed(second)`, for a port of a
/// try-with-resources block: the body or an earlier close raised `first`, and
/// this close raised `second`. Both tokens stay valid. What the call itself
/// raises (both are the same object) is `Fault::Thrown`.
pub fn token_suppress<T: Transport>(
    ch: &mut Channel<T>,
    first: i64,
    second: i64,
) -> Result<(), Fault> {
    ch.req().i64(second);
    unit(ch, OP_TOKEN_SUPPRESS, first)
}

/// A field that a family reads or writes by reflection, because no public
/// method gives it: class, name and type, by their binary names.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Field {
    /// The declaring class.
    pub class: &'static str,
    /// The field.
    pub name: &'static str,
    /// Its type, as `Class.getName` gives it.
    pub ty: &'static str,
}

/// The fields that lead to a VCF codec and to its place in the file: from a
/// variant whose genotypes are still text, for decoding them later (L102), and
/// from the reader itself, whose iterators share one codec (L177).
pub const VCF_CODEC_FIELDS: [Field; 6] = [
    Field {
        class: "htsjdk.variant.variantcontext.LazyGenotypesContext",
        name: "parser",
        ty: "htsjdk.variant.variantcontext.LazyGenotypesContext$LazyParser",
    },
    Field {
        class: "htsjdk.variant.vcf.AbstractVCFCodec$LazyVCFGenotypesParser",
        name: "this$0",
        ty: "htsjdk.variant.vcf.AbstractVCFCodec",
    },
    Field {
        class: "htsjdk.variant.vcf.AbstractVCFCodec",
        name: "lineNo",
        ty: "int",
    },
    Field {
        class: "htsjdk.variant.vcf.AbstractVCFCodec",
        name: "parts",
        ty: "[Ljava.lang.String;",
    },
    Field {
        class: "htsjdk.variant.vcf.VCFFileReader",
        name: "reader",
        ty: "htsjdk.tribble.FeatureReader",
    },
    Field {
        class: "htsjdk.tribble.AbstractFeatureReader",
        name: "codec",
        ty: "htsjdk.tribble.FeatureCodec",
    },
];

/// The number types of PARSE_NUMBER.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Number {
    /// `Integer.valueOf(text)`.
    Integer = 0,
    /// `Long.valueOf(text)`.
    Long = 1,
    /// `Float.valueOf(text)`.
    Float = 2,
    /// `Double.valueOf(text)`.
    Double = 3,
}

/// PARSE_NUMBER: the number that the JDK reads in `text`, which is also what
/// `new Integer(text)` and the like make of it; or its NumberFormatException.
pub fn parse_number<T: Transport>(
    ch: &mut Channel<T>,
    number: Number,
    text: &JavaString,
) -> Result<Value, Fault> {
    ch.req().u8(number as u8).java(text)?;
    let mut r = ch.call_ok(SERVICE, OP_PARSE_NUMBER, 0)?;
    let v = Value::read(&mut r)?;
    r.end()?;
    Ok(v)
}

/// SPLIT: `text.split(separator, limit)` for each text, in this order.
/// `String.split` stays the JDK's (L1, L191), also where the separator is plain.
pub fn split<T: Transport>(
    ch: &mut Channel<T>,
    separator: &str,
    limit: i32,
    texts: &[JavaString],
) -> Result<Vec<Vec<JavaString>>, Fault> {
    let w = ch.req();
    w.str(separator)?.i32(limit).count(texts.len())?;
    for t in texts {
        w.java(t)?;
    }
    let mut r = ch.call_ok(SERVICE, OP_SPLIT, 0)?;
    let n = r.count(4)?;
    if n != texts.len() {
        return Err(Fault::Internal(format!(
            "SPLIT: {n} answers for {} texts",
            texts.len()
        )));
    }
    let mut out = Vec::with_capacity(n);
    for _ in 0..n {
        let parts = r.count(5)?;
        out.push((0..parts).map(|_| r.java()).collect::<Result<_, _>>()?);
    }
    r.end()?;
    Ok(out)
}

/// CHECK_FIELDS: an internal error unless every class declares its field with
/// this type.
pub fn check_fields<T: Transport>(ch: &mut Channel<T>, fields: &[Field]) -> Result<(), Fault> {
    let w = ch.req();
    w.count(fields.len())?;
    for f in fields {
        w.str(f.class)?.str(f.name)?.str(f.ty)?;
    }
    unit(ch, OP_CHECK_FIELDS, 0)
}

/// The arguments of a Throwable's constructor. A cause is a live token.
#[derive(Clone, Copy, Debug)]
pub enum Arguments<'a> {
    /// `(String)`.
    Message(Option<&'a JavaString>),
    /// `(String, Throwable)`.
    MessageAndCause(Option<&'a JavaString>, i64),
    /// `(Throwable)`.
    Cause(i64),
    /// `(List<Throwable>)` with a single child token.
    SingleChild(i64),
    /// Worker failures in observation order.
    Children(&'a [i64]),
}

/// NEW_THROWABLE: `new <class>(arguments)`; answers the new token. A constructor
/// that throws answers that Throwable as `Fault::Thrown`.
pub fn new_throwable<T: Transport>(
    ch: &mut Channel<T>,
    class: &str,
    arguments: Arguments<'_>,
) -> Result<Token, Fault> {
    let w = ch.req();
    w.str(class)?;
    match arguments {
        Arguments::Message(m) => w.u8(0).java_opt(m)?,
        Arguments::MessageAndCause(m, cause) => w.u8(1).java_opt(m)?.i64(cause),
        Arguments::Cause(cause) => w.u8(2).i64(cause),
        Arguments::SingleChild(child) => w.u8(3).i64(child),
        Arguments::Children(children) => {
            w.u8(4).count(children.len())?;
            for &id in children {
                w.i64(id);
            }
            w
        }
    };
    let mut r = ch.call_ok(SERVICE, OP_NEW_THROWABLE, 0)?;
    Ok(Token::read(&mut r)?)
}

/// STRING_HEADER: `new StringHeader(text)` for each text, in this order.
pub fn string_headers<T: Transport>(
    ch: &mut Channel<T>,
    texts: &[Option<&JavaString>],
) -> Result<(), Fault> {
    let w = ch.req();
    w.count(texts.len())?;
    for t in texts {
        w.java_opt(*t)?;
    }
    unit(ch, OP_STRING_HEADER, 0)
}

/// NOT_BLANK: `StringUtils.isNotBlank(text)` of Commons Lang.
pub fn is_not_blank<T: Transport>(
    ch: &mut Channel<T>,
    text: Option<&JavaString>,
) -> Result<bool, Fault> {
    ch.req().java_opt(text)?;
    let mut r = ch.call_ok(SERVICE, OP_NOT_BLANK, 0)?;
    let b = r.bool()?;
    r.end()?;
    Ok(b)
}

/// The library method that joins.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Join {
    /// `CollectionUtil.join(texts, separator)` of HTSJDK. It leaves the
    /// separator out as long as the result is empty.
    CollectionUtil = 0,
    /// `Collectors.joining(separator)`.
    Collectors = 1,
}

/// JOIN: the texts, joined.
pub fn join<T: Transport>(
    ch: &mut Channel<T>,
    method: Join,
    texts: &[JavaString],
    separator: &str,
) -> Result<JavaString, Fault> {
    let w = ch.req();
    w.u8(method as u8).str(separator)?.count(texts.len())?;
    for t in texts {
        w.java(t)?;
    }
    non_null(one_string(ch.call_ok(SERVICE, OP_JOIN, 0)?)?, "JOIN")
}

/// PACKAGE_NAME: `clazz.getPackage().getName()` of a class that is loaded.
pub fn package_name<T: Transport>(
    ch: &mut Channel<T>,
    class: &JavaString,
) -> Result<JavaString, Fault> {
    ch.req().java(class)?;
    non_null(
        one_string(ch.call_ok(SERVICE, OP_PACKAGE_NAME, 0)?)?,
        "PACKAGE_NAME",
    )
}

fn one_string(mut r: Reader<'_>) -> Result<Option<JavaString>, Fault> {
    let s = r.java_opt()?;
    r.end()?;
    Ok(s)
}

/// GET_PROPERTY: `System.getProperty(key)`.
pub fn property<T: Transport>(ch: &mut Channel<T>, key: &str) -> Result<Option<JavaString>, Fault> {
    ch.req().str(key)?;
    one_string(ch.call_ok(SERVICE, OP_GET_PROPERTY, 0)?)
}

/// GET_ENV: `System.getenv(name)`.
pub fn env<T: Transport>(ch: &mut Channel<T>, name: &str) -> Result<Option<JavaString>, Fault> {
    ch.req().str(name)?;
    one_string(ch.call_ok(SERVICE, OP_GET_ENV, 0)?)
}

fn non_null(s: Option<JavaString>, what: &str) -> Result<JavaString, Fault> {
    s.ok_or_else(|| Fault::Internal(format!("{what} answered null")))
}

/// NOW: `new Date()` as (`getTime()`, `toString()`).
pub fn now<T: Transport>(ch: &mut Channel<T>) -> Result<(i64, JavaString), Fault> {
    ch.req();
    let mut r = ch.call_ok(SERVICE, OP_NOW, 0)?;
    let millis = r.i64()?;
    let s = r.java()?;
    r.end()?;
    Ok((millis, s))
}

/// DATE_STRING: `new Date(millis).toString()`.
pub fn date_string<T: Transport>(ch: &mut Channel<T>, millis: i64) -> Result<JavaString, Fault> {
    ch.req().i64(millis);
    non_null(
        one_string(ch.call_ok(SERVICE, OP_DATE_STRING, 0)?)?,
        "DATE_STRING",
    )
}

/// HOSTNAME: `InetAddress.getLocalHost().getHostName()`, or its Throwable.
pub fn hostname<T: Transport>(ch: &mut Channel<T>) -> Result<JavaString, Fault> {
    ch.req();
    non_null(
        one_string(ch.call_ok(SERVICE, OP_HOSTNAME, 0)?)?,
        "HOSTNAME",
    )
}

/// `Runtime` memory figures.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Memory {
    /// `totalMemory()`.
    pub total: i64,
    /// `freeMemory()`.
    pub free: i64,
    /// `maxMemory()`.
    pub max: i64,
    /// `availableProcessors()`.
    pub processors: i32,
}

/// MEMORY: the figures now.
pub fn memory<T: Transport>(ch: &mut Channel<T>) -> Result<Memory, Fault> {
    read_memory(ch, false)
}

/// MEMORY with `collect`: `System.gc()`, then the figures.
pub fn memory_after_gc<T: Transport>(ch: &mut Channel<T>) -> Result<Memory, Fault> {
    read_memory(ch, true)
}

fn read_memory<T: Transport>(ch: &mut Channel<T>, collect: bool) -> Result<Memory, Fault> {
    ch.req().bool(collect);
    let mut r = ch.call_ok(SERVICE, OP_MEMORY, 0)?;
    let m = Memory {
        total: r.i64()?,
        free: r.i64()?,
        max: r.i64()?,
        processors: r.i32()?,
    };
    r.end()?;
    Ok(m)
}

/// FORMAT: `String.format(format, args)` with real Java values.
pub fn format<T: Transport>(
    ch: &mut Channel<T>,
    format: &str,
    args: &[Value],
) -> Result<JavaString, Fault> {
    format_with(ch, OP_FORMAT, format, args)
}

/// HTSJDK VCFEncoder uses Locale.US for both QUAL and formatted INFO values.
pub fn format_us<T: Transport>(
    ch: &mut Channel<T>,
    format: &str,
    args: &[Value],
) -> Result<JavaString, Fault> {
    format_with(ch, 238, format, args)
}

fn format_with<T: Transport>(
    ch: &mut Channel<T>,
    op: u8,
    format: &str,
    args: &[Value],
) -> Result<JavaString, Fault> {
    let w = ch.req();
    w.str(format)?;
    Value::write_all(args, w)?;
    non_null(one_string(ch.call_ok(SERVICE, op, 0)?)?, "FORMAT")
}

/// DECIMAL_FORMAT: `new DecimalFormat(pattern).format(value)`.
pub fn decimal_format<T: Transport>(
    ch: &mut Channel<T>,
    pattern: &str,
    value: f64,
) -> Result<JavaString, Fault> {
    ch.req().str(pattern)?.i64(value.to_bits() as i64);
    non_null(
        one_string(ch.call_ok(SERVICE, OP_DECIMAL_FORMAT, 0)?)?,
        "DECIMAL_FORMAT",
    )
}

/// TO_STRING: `String.valueOf(value)`.
pub fn to_string<T: Transport>(ch: &mut Channel<T>, value: &Value) -> Result<JavaString, Fault> {
    value.write(ch.req())?;
    non_null(
        one_string(ch.call_ok(SERVICE, OP_TO_STRING, 0)?)?,
        "TO_STRING",
    )
}

const Q_INDEX_MD5_DEFAULTS: u8 = 0;
const Q_USING_INTEL: u8 = 1;
const Q_PATH_PROVIDERS: u8 = 2;
const Q_BGZF_MEMBER: u8 = 3;

fn two_bools<T: Transport>(ch: &mut Channel<T>, q: u8) -> Result<(bool, bool), Fault> {
    ch.req().u8(q);
    let mut r = ch.call_ok(SERVICE, OP_HTS_QUERY, 0)?;
    let v = (r.bool()?, r.bool()?);
    r.end()?;
    Ok(v)
}

/// `SAMFileWriterFactory.getDefaultCreateIndexWhileWriting()` and
/// `getDefaultCreateMd5File()`.
pub fn index_md5_defaults<T: Transport>(ch: &mut Channel<T>) -> Result<(bool, bool), Fault> {
    two_bools(ch, Q_INDEX_MD5_DEFAULTS)
}

/// The banner's "using Intel deflater / inflater" tests.
pub fn using_intel<T: Transport>(ch: &mut Channel<T>) -> Result<(bool, bool), Fault> {
    two_bools(ch, Q_USING_INTEL)
}

/// Reads one BGZF member with the installed inflater factory: the exception
/// that stock throws for a member which the decoder here refused, or its
/// first byte (-1 for none).
pub fn bgzf_member<T: Transport>(ch: &mut Channel<T>, member: &[u8]) -> Result<i32, Fault> {
    ch.req().u8(Q_BGZF_MEMBER).bytes(member);
    let mut r = ch.call_ok(SERVICE, OP_HTS_QUERY, 0)?;
    let v = r.i32()?;
    r.end()?;
    Ok(v)
}

/// `PathProvider.values()` as (name, isAvailable); initializes the enum as
/// stock's banner does.
pub fn path_providers<T: Transport>(ch: &mut Channel<T>) -> Result<Vec<(JavaString, bool)>, Fault> {
    ch.req().u8(Q_PATH_PROVIDERS);
    let mut r = ch.call_ok(SERVICE, OP_HTS_QUERY, 0)?;
    let n = r.count(5)?;
    let mut v = Vec::with_capacity(n);
    for _ in 0..n {
        v.push((r.java()?, r.bool()?));
    }
    r.end()?;
    Ok(v)
}

/// A standard stream.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Stream {
    /// `System.out`.
    Out = 1,
    /// `System.err`.
    Err = 2,
}

/// Queues `print(String.valueOf(value))`.
pub fn print<T: Transport>(ch: &mut Channel<T>, s: Stream, value: &Value) -> Result<(), Fault> {
    ch.effect(SERVICE, EFFECT_PRINT, |w| {
        w.u8(s as u8).u8(0);
        value.write(w)
    })
}

/// Queues `println(String.valueOf(value))`.
pub fn println<T: Transport>(ch: &mut Channel<T>, s: Stream, value: &Value) -> Result<(), Fault> {
    ch.effect(SERVICE, EFFECT_PRINT, |w| {
        w.u8(s as u8).u8(1);
        value.write(w)
    })
}

/// Queues `println()`.
pub fn newline<T: Transport>(ch: &mut Channel<T>, s: Stream) -> Result<(), Fault> {
    ch.effect(SERVICE, EFFECT_PRINT, |w| {
        w.u8(s as u8).u8(2);
        Ok(())
    })
}

/// Queues `flush()`.
pub fn flush<T: Transport>(ch: &mut Channel<T>, s: Stream) -> Result<(), Fault> {
    ch.effect(SERVICE, EFFECT_FLUSH, |w| {
        w.u8(s as u8);
        Ok(())
    })
}

/// HTSJDK log levels.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Level {
    /// `error`.
    Error = 0,
    /// `warn`.
    Warning = 1,
    /// `info`.
    Info = 2,
    /// `debug`.
    Debug = 3,
}

/// Queues `Log.getInstance(class).<level>([throwable,] parts...)`.
pub fn log<T: Transport>(
    ch: &mut Channel<T>,
    class: &str,
    level: Level,
    throwable: Option<i64>,
    parts: &[Value],
) -> Result<(), Fault> {
    ch.effect(SERVICE, EFFECT_LOG, |w| {
        w.str(class)?.u8(level as u8).i64(throwable.unwrap_or(0));
        Value::write_all(parts, w)
    })
}

/// Queues `System.setProperty(key, value)`, or `clearProperty` for None.
pub fn set_property<T: Transport>(
    ch: &mut Channel<T>,
    key: &str,
    value: Option<&str>,
) -> Result<(), Fault> {
    ch.effect(SERVICE, EFFECT_SET_PROPERTY, |w| {
        w.str(key)?.str_opt(value)?;
        Ok(())
    })
}

/// The template's global settings (CommandLineProgram.instanceMain).
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Global {
    /// `Log.setGlobalLogLevel(LogLevel.valueOf(name))`.
    LogLevel(String),
    /// `BlockCompressedOutputStream.setDefaultCompressionLevel`.
    BgzfCompression(i32),
    /// `IOUtil.setCompressionLevel`.
    IoUtilCompression(i32),
    /// `VariantContextWriterBuilder.setDefaultOption(Options.valueOf(name))`.
    VcfDefaultOption(String),
    /// `SAMFileWriterImpl.setDefaultMaxRecordsInRam`.
    MaxRecordsInRam(i32),
    /// `SAMFileWriterFactory.setDefaultCreateIndexWhileWriting`.
    CreateIndex(bool),
    /// `SAMFileWriterFactory.setDefaultCreateMd5File`.
    CreateMd5(bool),
    /// `BlockCompressedOutputStream.setDefaultDeflaterFactory(new IntelDeflaterFactory())`.
    IntelDeflater,
    /// `BlockGunzipper.setDefaultInflaterFactory(new IntelInflaterFactory())`.
    IntelInflater,
    /// `SamReaderFactory.setDefaultValidationStringency(ValidationStringency.valueOf(name))`.
    ValidationStringency(String),
}

impl Global {
    fn write(&self, w: &mut Writer) -> Result<(), WireError> {
        match self {
            Global::LogLevel(s) => {
                w.u8(0).str(s)?;
            }
            Global::BgzfCompression(n) => {
                w.u8(1).i32(*n);
            }
            Global::IoUtilCompression(n) => {
                w.u8(2).i32(*n);
            }
            Global::VcfDefaultOption(s) => {
                w.u8(3).str(s)?;
            }
            Global::MaxRecordsInRam(n) => {
                w.u8(4).i32(*n);
            }
            Global::CreateIndex(b) => {
                w.u8(5).bool(*b);
            }
            Global::CreateMd5(b) => {
                w.u8(6).bool(*b);
            }
            Global::IntelDeflater => {
                w.u8(7);
            }
            Global::IntelInflater => {
                w.u8(8);
            }
            Global::ValidationStringency(s) => {
                w.u8(9).str(s)?;
            }
        }
        Ok(())
    }
}

/// Queues a global setting.
pub fn global<T: Transport>(ch: &mut Channel<T>, g: &Global) -> Result<(), Fault> {
    ch.effect(SERVICE, EFFECT_HTS_GLOBAL, |w| g.write(w))
}

/// What FILE does with `new File(path)`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum FileOp {
    /// `exists()`.
    Exists = 0,
    /// `mkdirs()`.
    Mkdirs = 1,
    /// `setReadable(true, false)`.
    SetReadableAll = 2,
    /// `setWritable(true, false)`.
    SetWritableAll = 3,
}

/// FILE with a boolean answer: `new File(path).<op>`.
pub fn file_test<T: Transport>(
    ch: &mut Channel<T>,
    op: FileOp,
    path: &JavaString,
) -> Result<bool, Fault> {
    ch.req().u8(op as u8).java(path)?;
    let mut r = ch.call_ok(SERVICE, OP_FILE, 0)?;
    let b = r.bool()?;
    r.end()?;
    Ok(b)
}

fn file_string<T: Transport>(
    ch: &mut Channel<T>,
    kind: u8,
    path: &JavaString,
) -> Result<JavaString, Fault> {
    ch.req().u8(kind).java(path)?;
    non_null(one_string(ch.call_ok(SERVICE, OP_FILE, 0)?)?, "FILE")
}

/// FILE: `new File(path).getAbsolutePath()`.
pub fn file_absolute_path<T: Transport>(
    ch: &mut Channel<T>,
    path: &JavaString,
) -> Result<JavaString, Fault> {
    file_string(ch, 4, path)
}

/// FILE: `new File(path).getPath()` (the path as `File` normalizes it).
pub fn file_path<T: Transport>(
    ch: &mut Channel<T>,
    path: &JavaString,
) -> Result<JavaString, Fault> {
    file_string(ch, 5, path)
}

/// FILE: `new File(path).toURI().toString()`. Java makes the path absolute,
/// looks at the file system (a directory gets a trailing slash) and encodes.
pub fn file_to_uri<T: Transport>(
    ch: &mut Channel<T>,
    path: &JavaString,
) -> Result<JavaString, Fault> {
    file_string(ch, 6, path)
}

/// DEFAULT_TMP_DIR: `IOUtil.getDefaultTmpDir().getPath()`.
pub fn default_tmp_dir<T: Transport>(ch: &mut Channel<T>) -> Result<JavaString, Fault> {
    ch.req();
    non_null(
        one_string(ch.call_ok(SERVICE, OP_DEFAULT_TMP_DIR, 0)?)?,
        "DEFAULT_TMP_DIR",
    )
}

/// HTS_PATH: `new HtsPath(raw).getScheme()`.
pub fn hts_path_scheme<T: Transport>(
    ch: &mut Channel<T>,
    raw: &JavaString,
) -> Result<Option<JavaString>, Fault> {
    ch.req().u8(0).java(raw)?;
    one_string(ch.call_ok(SERVICE, OP_HTS_PATH, 0)?)
}

/// HTS_PATH: `new HtsPath(raw).getURIString()`.
pub fn hts_path_uri_string<T: Transport>(
    ch: &mut Channel<T>,
    raw: &JavaString,
) -> Result<Option<JavaString>, Fault> {
    ch.req().u8(1).java(raw)?;
    one_string(ch.call_ok(SERVICE, OP_HTS_PATH, 0)?)
}

/// HTS_PATH: `IOUtil.getPath(uri).toFile().getPath()`. The IOException of
/// `getPath` comes back as `Fault::Thrown` unwrapped: wrapping it (as
/// PicardHtsPath.toPath does) is Picard's logic, in Rust.
pub fn io_util_path_file<T: Transport>(
    ch: &mut Channel<T>,
    uri: &JavaString,
) -> Result<JavaString, Fault> {
    ch.req().u8(2).java(uri)?;
    non_null(
        one_string(ch.call_ok(SERVICE, OP_HTS_PATH, 0)?)?,
        "HTS_PATH",
    )
}

/// Format one column with a single DecimalFormat instance in the JVM.
pub fn decimal_batch<T: Transport>(
    ch: &mut Channel<T>,
    pattern: &str,
    values: &[f64],
) -> Result<Vec<JavaString>, Fault> {
    let w = ch.req();
    w.str(pattern)?.count(values.len())?;
    for x in values {
        w.i64(x.to_bits() as i64);
    }
    let mut r = ch.call_ok(SERVICE, 230, 0)?;
    let texts = values.iter().map(|_| r.java()).collect::<Result<_, _>>()?;
    r.end()?;
    Ok(texts)
}

/// Public methods with no parameters, in this JVM's reflection order.
pub fn zero_arg_methods<T: Transport>(
    ch: &mut Channel<T>,
    class: &str,
) -> Result<Vec<String>, Fault> {
    ch.req().str(class)?;
    let mut r = ch.call_ok(SERVICE, 231, 0)?;
    let mut methods = vec![];
    while r.remaining() != 0 {
        methods.push(r.str()?);
    }
    Ok(methods)
}

/// BigDecimal.valueOf(double).setScale(places, DOWN), as decimal strings.
pub fn scale_down<T: Transport>(
    ch: &mut Channel<T>,
    places: i32,
    values: &[f64],
) -> Result<Vec<JavaString>, Fault> {
    let w = ch.req();
    w.i32(places).count(values.len())?;
    for value in values {
        w.i64(value.to_bits() as i64);
    }
    let mut r = ch.call_ok(SERVICE, 232, 0)?;
    let texts = values.iter().map(|_| r.java()).collect::<Result<_, _>>()?;
    r.end()?;
    Ok(texts)
}

/// Queue Throwable.printStackTrace() for a caught exception.
pub fn print_stack_trace<T: Transport>(ch: &mut Channel<T>, token: i64) -> Result<(), Fault> {
    ch.effect(SERVICE, 230, |w| {
        w.i64(token);
        Ok(())
    })
}

/// SimpleDateFormat patterns, time zone IDs (empty for default), and texts.
/// Parse failures are returned in place so the caller can name the field.
pub fn iso_dates<T: Transport>(
    ch: &mut Channel<T>,
    items: &[(&str, &str, &str)],
) -> Result<Vec<Option<JavaString>>, Fault> {
    let w = ch.req();
    w.count(items.len())?;
    for (pattern, zone, text) in items {
        w.str(pattern)?.str(zone)?.str(text)?;
    }
    let mut r = ch.call_ok(SERVICE, 233, 0)?;
    let result = items
        .iter()
        .map(|_| r.java_opt())
        .collect::<Result<_, _>>()?;
    r.end()?;
    Ok(result)
}

/// Distinct keys in DefaultingMap.values().stream().collect(groupingBy(...)) order.
pub fn default_groups<T: Transport>(
    ch: &mut Channel<T>,
    keys: &[String],
) -> Result<Vec<String>, Fault> {
    default_worker_groups(ch, keys, 1)
}

/// Concatenate one DefaultingMap.values() collection per worker before grouping.
pub fn default_worker_groups<T: Transport>(
    ch: &mut Channel<T>,
    keys: &[String],
    workers: usize,
) -> Result<Vec<String>, Fault> {
    let w = ch.req();
    w.count(keys.len())?;
    for key in keys {
        w.str(key)?;
    }
    if workers != 1 {
        w.count(workers)?;
    }
    let mut r = ch.call_ok(SERVICE, 234, 0)?;
    let mut out = vec![];
    while r.remaining() != 0 {
        out.push(r.str()?);
    }
    Ok(out)
}

/// Format a batch of nullable values for MetricsFile with HTSJDK FormatUtil.
pub fn metric_values<T: Transport>(
    ch: &mut Channel<T>,
    values: &[Value],
) -> Result<Vec<JavaString>, Fault> {
    let w = ch.req();
    w.count(values.len())?;
    for v in values {
        v.write(w)?;
    }
    let mut r = ch.call_ok(SERVICE, 235, 0)?;
    let result = values.iter().map(|_| r.java()).collect::<Result<_, _>>()?;
    r.end()?;
    Ok(result)
}

/// Render one string-keyed HTSJDK histogram with the JVM's ordering and FormatUtil.
pub fn string_histogram<T: Transport>(
    ch: &mut Channel<T>,
    bin: &str,
    count: &str,
    rows: &[(&str, f64)],
) -> Result<String, Fault> {
    let w = ch.req();
    w.str(bin)?.str(count)?.count(rows.len())?;
    for (key, value) in rows {
        w.str(key)?.i64(value.to_bits() as i64);
    }
    let mut r = ch.call_ok(SERVICE, 236, 0)?;
    let text = r.str()?;
    r.end()?;
    Ok(text)
}

/// Render the JVM's fixed-pool thread descriptions for worker abort logs.
pub fn worker_labels<T: Transport>(
    ch: &mut Channel<T>,
    workers: usize,
) -> Result<Vec<String>, Fault> {
    ch.req().count(workers)?;
    let mut r = ch.call_ok(SERVICE, 237, 0)?;
    let labels = (0..workers).map(|_| r.str()).collect::<Result<_, _>>()?;
    r.end()?;
    Ok(labels)
}
