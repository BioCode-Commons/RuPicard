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
