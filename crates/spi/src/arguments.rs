//! Service family 1, Arguments (PLAN-v1 3.3 and 3.4): the stock tool class as
//! the argument carrier, stock Barclay parsers over it (modern with
//! `APPEND_TO_COLLECTIONS`, or legacy), usage, command line, version, and
//! reflective access to the carrier's fields. Java side:
//! `org.rupicard.boot.svc.Family1`.

use rupicard_boundary::channel::{Channel, Fault, Transport};
use rupicard_boundary::value::Value;
use rupicard_boundary::wire::JavaString;

/// The family number.
pub const SERVICE: u8 = 1;

/// `Class.forName(name, false, ...).getDeclaredConstructor().newInstance()`.
pub const OP_NEW_OBJECT: u8 = 0;
/// A Barclay parser over a carrier.
pub const OP_NEW_PARSER: u8 = 1;
/// `parseArguments(System.err, argv)`.
pub const OP_PARSE: u8 = 2;
/// `getCommandLine()`.
pub const OP_COMMAND_LINE: u8 = 3;
/// `getVersion()`.
pub const OP_VERSION: u8 = 4;
/// `usage(printCommon, printHidden)`.
pub const OP_USAGE: u8 = 5;
/// `getStandardUsagePreamble(class)`.
pub const OP_USAGE_PREAMBLE: u8 = 6;
/// Reads a field.
pub const OP_FIELD_GET: u8 = 7;
/// Writes a field.
pub const OP_FIELD_SET: u8 = 8;
/// Name, simple name and modifiers of a class (not initialized).
pub const OP_CLASS_INFO: u8 = 9;
/// Stock's start-up and class scan (the JVM half of H-DISCOVER).
pub const OP_DISCOVER: u8 = 10;
/// What a parser holds, argument by argument.
pub const OP_PARSED: u8 = 11;

/// A Java object under a handle.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Handle(pub i64);

fn handle_of<T: Transport>(ch: &mut Channel<T>, op: u8, handle: i64) -> Result<Handle, Fault> {
    let mut r = ch.call_ok(SERVICE, op, handle)?;
    let h = r.i64()?;
    r.end()?;
    if h < 1 {
        return Err(Fault::Internal(format!("handle {h}")));
    }
    Ok(Handle(h))
}

/// NEW_OBJECT: the no-argument constructor, as stock's PicardCommandLine
/// instantiates a tool. Its reflective exceptions come back as tokens.
pub fn new_object<T: Transport>(ch: &mut Channel<T>, class: &str) -> Result<Handle, Fault> {
    ch.req().str(class)?;
    handle_of(ch, OP_NEW_OBJECT, 0)
}

/// Which Barclay parser.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Parser {
    /// `new CommandLineArgumentParser(carrier, emptyList, singleton(APPEND_TO_COLLECTIONS))`.
    Modern,
    /// `new LegacyCommandLineArgumentParser(carrier)`.
    Legacy,
}

/// NEW_PARSER over `carrier`.
pub fn new_parser<T: Transport>(
    ch: &mut Channel<T>,
    carrier: Handle,
    kind: Parser,
) -> Result<Handle, Fault> {
    ch.req().bool(kind == Parser::Legacy);
    handle_of(ch, OP_NEW_PARSER, carrier.0)
}

/// PARSE: `parser.parseArguments(System.err, argv)`.
pub fn parse<T: Transport>(
    ch: &mut Channel<T>,
    parser: Handle,
    argv: &[JavaString],
) -> Result<bool, Fault> {
    let w = ch.req();
    w.count(argv.len())?;
    for a in argv {
        w.java(a)?;
    }
    let mut r = ch.call_ok(SERVICE, OP_PARSE, parser.0)?;
    let b = r.bool()?;
    r.end()?;
    Ok(b)
}

fn string<T: Transport>(
    ch: &mut Channel<T>,
    op: u8,
    handle: i64,
) -> Result<Option<JavaString>, Fault> {
    let mut r = ch.call_ok(SERVICE, op, handle)?;
    let s = r.java_opt()?;
    r.end()?;
    Ok(s)
}

/// COMMAND_LINE: `parser.getCommandLine()`.
pub fn command_line<T: Transport>(
    ch: &mut Channel<T>,
    parser: Handle,
) -> Result<Option<JavaString>, Fault> {
    ch.req();
    string(ch, OP_COMMAND_LINE, parser.0)
}

/// VERSION: `parser.getVersion()`.
pub fn version<T: Transport>(
    ch: &mut Channel<T>,
    parser: Handle,
) -> Result<Option<JavaString>, Fault> {
    ch.req();
    string(ch, OP_VERSION, parser.0)
}

/// USAGE: `parser.usage(printCommon, printHidden)`.
pub fn usage<T: Transport>(
    ch: &mut Channel<T>,
    parser: Handle,
    print_common: bool,
    print_hidden: bool,
) -> Result<Option<JavaString>, Fault> {
    ch.req().bool(print_common).bool(print_hidden);
    string(ch, OP_USAGE, parser.0)
}

/// USAGE_PREAMBLE: `parser.getStandardUsagePreamble(class)`.
pub fn usage_preamble<T: Transport>(
    ch: &mut Channel<T>,
    parser: Handle,
    class: &str,
) -> Result<Option<JavaString>, Fault> {
    ch.req().str(class)?;
    string(ch, OP_USAGE_PREAMBLE, parser.0)
}

/// The object a field belongs to.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Target {
    /// A static field.
    Static,
    /// A field of this object.
    Object(Handle),
}

impl Target {
    fn raw(self) -> i64 {
        match self {
            Target::Static => 0,
            Target::Object(h) => h.0,
        }
    }
}

/// FIELD_GET: the value of `declaring_class.field` (private fields too).
pub fn field_get<T: Transport>(
    ch: &mut Channel<T>,
    target: Target,
    declaring_class: &str,
    field: &str,
) -> Result<Value, Fault> {
    ch.req().str(declaring_class)?.str(field)?;
    let mut r = ch.call_ok(SERVICE, OP_FIELD_GET, target.raw())?;
    let v = Value::read(&mut r)?;
    r.end()?;
    Ok(v)
}

/// FIELD_SET: assigns `value` to `declaring_class.field`.
pub fn field_set<T: Transport>(
    ch: &mut Channel<T>,
    target: Target,
    declaring_class: &str,
    field: &str,
    value: &Value,
) -> Result<(), Fault> {
    let w = ch.req();
    w.str(declaring_class)?.str(field)?;
    value.write(w)?;
    ch.call_ok(SERVICE, OP_FIELD_SET, target.raw())?.end()?;
    Ok(())
}

/// What CLASS_INFO reports.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ClassInfo {
    /// `getName()`.
    pub name: JavaString,
    /// `getSimpleName()`.
    pub simple_name: JavaString,
    /// `getModifiers()`.
    pub modifiers: i32,
}

/// CLASS_INFO for a class (loaded, not initialized).
pub fn class_info<T: Transport>(ch: &mut Channel<T>, class: &str) -> Result<ClassInfo, Fault> {
    ch.req().str(class)?;
    let mut r = ch.call_ok(SERVICE, OP_CLASS_INFO, 0)?;
    let c = ClassInfo {
        name: r.java()?,
        simple_name: r.java()?,
        modifiers: r.i32()?,
    };
    r.end()?;
    Ok(c)
}

/// Where stock's filter in `PicardCommandLine.processAllCommandLinePrograms`
/// stopped for a class (`!isInterface() && !isSynthetic() && !isPrimitive()
/// && !isLocalClass() && !Modifier.isAbstract(getModifiers())`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Filter {
    /// Passed every test; the annotation was read.
    Passed {
        /// `getAnnotation(CommandLineProgramProperties.class) != null`.
        annotated: bool,
        /// `omitFromCommandLine()` of the annotation (false when absent).
        omit_from_command_line: bool,
    },
    /// `isInterface()`.
    Interface,
    /// `isSynthetic()`.
    Synthetic,
    /// `isPrimitive()`.
    Primitive,
    /// `isLocalClass()`.
    Local,
    /// `Modifier.isAbstract(getModifiers())`.
    Abstract,
}

/// One class of the scan, in `ClassFinder.getClasses()` iteration order.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Found {
    /// `getName()`.
    pub name: JavaString,
    /// `getSimpleName()`.
    pub simple_name: JavaString,
    /// The filter's result.
    pub filter: Filter,
}

/// DISCOVER: initializes `main_class` (if any) as the JVM initializes stock's
/// main class, then `new ClassFinder()`, loads `base`, runs
/// `find(package, base)` for each package, and evaluates stock's filter chain
/// and annotation read on every class found, call for call. A Throwable of
/// the scan is `Fault::Thrown`.
pub fn discover<T: Transport>(
    ch: &mut Channel<T>,
    main_class: Option<&str>,
    packages: &[&str],
    base: &str,
) -> Result<Vec<Found>, Fault> {
    let w = ch.req();
    w.str_opt(main_class)?;
    w.count(packages.len())?;
    for p in packages {
        w.str(p)?;
    }
    w.str(base)?;
    let mut r = ch.call_ok(SERVICE, OP_DISCOVER, 0)?;
    let n = r.count(11)?;
    let mut v = Vec::with_capacity(n);
    for _ in 0..n {
        let name = r.java()?;
        let simple_name = r.java()?;
        let filter = match r.u8()? {
            0 => {
                let annotated = r.bool()?;
                let omit_from_command_line = if annotated { r.bool()? } else { false };
                Filter::Passed {
                    annotated,
                    omit_from_command_line,
                }
            }
            1 => Filter::Interface,
            2 => Filter::Synthetic,
            3 => Filter::Primitive,
            4 => Filter::Local,
            5 => Filter::Abstract,
            k => return Err(Fault::Internal(format!("DISCOVER: filter result {k}"))),
        };
        v.push(Found {
            name,
            simple_name,
            filter,
        });
    }
    r.end()?;
    Ok(v)
}

/// The value of an argument, as PARSED reads it.
#[derive(Clone, Debug, PartialEq)]
pub enum Held {
    /// One value (null included).
    Scalar(Value),
    /// A `java.util.List`.
    List(Vec<Value>),
    /// Another collection: its order means nothing.
    Collection(Vec<Value>),
    /// An object, or a collection with an object, that has no value form: its
    /// class.
    Opaque(JavaString),
}

/// One named argument of a parser.
#[derive(Clone, Debug, PartialEq)]
pub struct Parsed {
    /// Barclay's long name, the same for both parsers.
    pub name: JavaString,
    /// The command line set it.
    pub set: bool,
    /// Its value now.
    pub held: Held,
}

/// PARSED: every named argument of the parser, in the parser's order. It
/// changes nothing in Java.
pub fn parsed<T: Transport>(ch: &mut Channel<T>, parser: Handle) -> Result<Vec<Parsed>, Fault> {
    ch.req();
    let mut r = ch.call_ok(SERVICE, OP_PARSED, parser.0)?;
    let n = r.count(7)?;
    let mut v = Vec::with_capacity(n);
    for _ in 0..n {
        let name = r.java()?;
        let set = r.bool()?;
        let shape = r.u8()?;
        let held = match shape {
            3 => Held::Opaque(r.java()?),
            0..=2 => match (shape, Value::read(&mut r)?) {
                (1, Value::List(l)) => Held::List(l),
                (2, Value::List(l)) => Held::Collection(l),
                (0, value) => Held::Scalar(value),
                (_, value) => {
                    return Err(Fault::Internal(format!(
                        "PARSED: shape {shape} of {value:?}"
                    )));
                }
            },
            _ => return Err(Fault::Internal(format!("PARSED: shape {shape}"))),
        };
        v.push(Parsed { name, set, held });
    }
    r.end()?;
    Ok(v)
}
