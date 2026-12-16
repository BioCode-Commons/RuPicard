//! Typed values (docs/BOUNDARY.md, "Values"): message parts, format
//! arguments and field values cross as a tag byte and a body, so that Java
//! sees real Java objects and Rust sees exactly what Java holds. Floating
//! values travel as raw bits.

use crate::wire::{JavaString, Reader, WireError, Writer};

/// Deepest list nesting accepted or produced (as on the Java side).
pub const MAX_DEPTH: usize = 32;

/// A Java value.
#[derive(Clone, Debug, PartialEq)]
pub enum Value {
    /// `null`.
    Null,
    /// `Boolean`.
    Bool(bool),
    /// `Byte`.
    Byte(i8),
    /// `Character` (one UTF-16 unit).
    Char(u16),
    /// `Short`.
    Short(i16),
    /// `Integer`.
    Int(i32),
    /// `Long`.
    Long(i64),
    /// `Float`, as its raw bits.
    Float(u32),
    /// `Double`, as its raw bits.
    Double(u64),
    /// `String`.
    Str(JavaString),
    /// An object under a handle (Rust to Java).
    Handle(i64),
    /// The Throwable of a token (Rust to Java).
    Token(i64),
    /// An enum constant: class binary name and constant name.
    Enum {
        /// Declaring class.
        class: JavaString,
        /// Constant name.
        name: JavaString,
    },
    /// A list (`ArrayList` towards Java; any `Collection` from Java, in its
    /// iteration order).
    List(Vec<Value>),
    /// Java to Rust: an object without a value form, now under a handle.
    Object {
        /// Its new handle.
        handle: i64,
        /// Its class.
        class: JavaString,
    },
    /// `java.io.File` by its path.
    File(JavaString),
    /// Java to Rust: an `htsjdk.io.HtsPath` (or subclass) by its raw input
    /// string.
    HtsPath {
        /// Its class.
        class: JavaString,
        /// `getRawInputString()`.
        raw: JavaString,
    },
    /// A date of exactly one of two classes. Any other subclass of
    /// `java.util.Date` is an `Object`.
    Date {
        /// `htsjdk.samtools.util.Iso8601Date`; otherwise `java.util.Date`.
        iso8601: bool,
        /// `getTime()`.
        millis: i64,
    },
}

const NULL: u8 = 0;
const BOOLEAN: u8 = 1;
const BYTE: u8 = 2;
const CHAR: u8 = 3;
const SHORT: u8 = 4;
const INT: u8 = 5;
const LONG: u8 = 6;
const FLOAT: u8 = 7;
const DOUBLE: u8 = 8;
const STRING: u8 = 9;
const HANDLE: u8 = 10;
const TOKEN: u8 = 11;
const ENUM: u8 = 12;
const LIST: u8 = 13;
const OBJECT: u8 = 14;
const FILE: u8 = 15;
const HTSPATH: u8 = 16;
const DATE: u8 = 17;

impl Value {
    /// A string value.
    pub fn str(s: &str) -> Value {
        Value::Str(JavaString::of(s))
    }

    /// A double value.
    pub fn double(d: f64) -> Value {
        Value::Double(d.to_bits())
    }

    /// A float value.
    pub fn float(f: f32) -> Value {
        Value::Float(f.to_bits())
    }

    /// Writes the value for Java. `Object` and `HtsPath` exist only from Java
    /// to Rust; sending one is an error.
    pub fn write(&self, w: &mut Writer) -> Result<(), WireError> {
        self.write_at(w, 0)
    }

    fn write_at(&self, w: &mut Writer, depth: usize) -> Result<(), WireError> {
        if depth > MAX_DEPTH {
            return Err(WireError(format!("values nested deeper than {MAX_DEPTH}")));
        }
        match self {
            Value::Null => {
                w.u8(NULL);
            }
            Value::Bool(b) => {
                w.u8(BOOLEAN).bool(*b);
            }
            Value::Byte(v) => {
                w.u8(BYTE).u8(*v as u8);
            }
            Value::Char(c) => {
                w.u8(CHAR).u16(*c);
            }
            Value::Short(v) => {
                w.u8(SHORT).i16(*v);
            }
            Value::Int(v) => {
                w.u8(INT).i32(*v);
            }
            Value::Long(v) => {
                w.u8(LONG).i64(*v);
            }
            Value::Float(bits) => {
                w.u8(FLOAT).i32(*bits as i32);
            }
            Value::Double(bits) => {
                w.u8(DOUBLE).i64(*bits as i64);
            }
            Value::Str(s) => {
                w.u8(STRING).java(s)?;
            }
            Value::Handle(h) => {
                w.u8(HANDLE).i64(*h);
            }
            Value::Token(t) => {
                w.u8(TOKEN).i64(*t);
            }
            Value::Enum { class, name } => {
                w.u8(ENUM).java(class)?.java(name)?;
            }
            Value::List(items) => {
                w.u8(LIST).count(items.len())?;
                for v in items {
                    v.write_at(w, depth + 1)?;
                }
            }
            Value::File(p) => {
                w.u8(FILE).java(p)?;
            }
            Value::Date { iso8601, millis } => {
                w.u8(DATE).bool(*iso8601).i64(*millis);
            }
            Value::Object { .. } | Value::HtsPath { .. } => {
                return Err(WireError(
                    "object and HtsPath values cannot be sent to Java".into(),
                ));
            }
        }
        Ok(())
    }

    /// Reads a value written by Java.
    pub fn read(r: &mut Reader<'_>) -> Result<Value, WireError> {
        Value::read_at(r, 0)
    }

    fn read_at(r: &mut Reader<'_>, depth: usize) -> Result<Value, WireError> {
        if depth > MAX_DEPTH {
            return Err(WireError(format!("values nested deeper than {MAX_DEPTH}")));
        }
        let tag = r.u8()?;
        Ok(match tag {
            NULL => Value::Null,
            BOOLEAN => Value::Bool(r.bool()?),
            BYTE => Value::Byte(r.u8()? as i8),
            CHAR => Value::Char(r.u16()?),
            SHORT => Value::Short(r.i16()?),
            INT => Value::Int(r.i32()?),
            LONG => Value::Long(r.i64()?),
            FLOAT => Value::Float(r.i32()? as u32),
            DOUBLE => Value::Double(r.i64()? as u64),
            STRING => Value::Str(r.java()?),
            ENUM => Value::Enum {
                class: r.java()?,
                name: r.java()?,
            },
            LIST => {
                let n = r.count(1)?;
                let mut v = Vec::with_capacity(n);
                for _ in 0..n {
                    v.push(Value::read_at(r, depth + 1)?);
                }
                Value::List(v)
            }
            OBJECT => Value::Object {
                handle: r.i64()?,
                class: r.java()?,
            },
            FILE => Value::File(r.java()?),
            HTSPATH => Value::HtsPath {
                class: r.java()?,
                raw: r.java()?,
            },
            DATE => Value::Date {
                iso8601: r.bool()?,
                millis: r.i64()?,
            },
            HANDLE | TOKEN => {
                return Err(WireError(format!("value tag {tag} is never sent by Java")));
            }
            t => return Err(WireError(format!("unknown value tag {t}"))),
        })
    }

    /// Writes a count, then the values.
    pub fn write_all(values: &[Value], w: &mut Writer) -> Result<(), WireError> {
        w.count(values.len())?;
        for v in values {
            v.write(w)?;
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn values_round_trip_through_the_java_tags() {
        let vs = vec![
            Value::Null,
            Value::Bool(true),
            Value::Byte(-3),
            Value::Char(0xD800),
            Value::Short(-2),
            Value::Int(7),
            Value::Long(i64::MIN),
            Value::Float(f32::NAN.to_bits() | 1),
            Value::Double((-0.0f64).to_bits()),
            Value::str("x"),
            Value::Enum {
                class: JavaString::of("a.B"),
                name: JavaString::of("C"),
            },
            Value::List(vec![Value::Int(1), Value::List(vec![])]),
            Value::File(JavaString::of("/tmp/x")),
            Value::Date {
                iso8601: false,
                millis: -1,
            },
            Value::Date {
                iso8601: true,
                millis: 1 << 40,
            },
        ];
        let mut w = Writer::new();
        for v in &vs {
            v.write(&mut w).unwrap();
        }
        let b = w.take();
        let mut r = Reader::new(&b);
        for v in &vs {
            assert_eq!(&Value::read(&mut r).unwrap(), v);
        }
        r.end().unwrap();
    }

    #[test]
    fn depth_and_direction_are_enforced() {
        let mut v = Value::Null;
        for _ in 0..=MAX_DEPTH + 1 {
            v = Value::List(vec![v]);
        }
        assert!(v.write(&mut Writer::new()).is_err());
        let o = Value::Object {
            handle: 1,
            class: JavaString::of("x"),
        };
        assert!(o.write(&mut Writer::new()).is_err());
        assert!(Value::read(&mut Reader::new(&[HANDLE, 0, 0, 0, 0, 0, 0, 0, 0])).is_err());
        assert!(Value::read(&mut Reader::new(&[99])).is_err());
        assert!(Value::read(&mut Reader::new(&[DATE, 2, 0, 0, 0, 0, 0, 0, 0, 0])).is_err());
    }
}
