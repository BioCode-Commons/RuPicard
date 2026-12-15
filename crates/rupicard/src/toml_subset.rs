//! A strict subset of TOML 1.0 for the launcher's own inputs: the pins file
//! (`layout/launcher.toml`) and the routing tables (`routing/<Tool>.toml`).
//!
//! No third-party parser may be used (D-SCOPE, empty allowlist), so this one
//! accepts only what those files need and refuses everything else with an
//! error. It never reads a document differently from TOML: whatever it
//! accepts, a conforming TOML parser reads to the same value (the launcher
//! tests compare it with Python's `tomllib`).
//!
//! Accepted:
//! - comments, blank lines, LF or CRLF line ends;
//! - `key = value` with a bare key (`A-Z a-z 0-9 _ -`) or a quoted key
//!   (basic or literal string); dotted keys are refused;
//! - `[a.b]` table headers and `[[a.b]]` array-of-tables headers, with the
//!   TOML rules for implicit tables, redefinition and appending;
//! - values: basic strings (`"..."`, escapes `\b \t \n \f \r \" \\ \uXXXX
//!   \UXXXXXXXX`), literal strings (`'...'`), decimal integers without
//!   underscores (`0`, `42`, `-7`, `+7`), `true`, `false`, and arrays of
//!   values (multi-line, comments and a trailing comma allowed).
//!
//! Refused: multi-line strings, floats, dates and times, inline tables,
//! integers with underscores or a base prefix, dotted keys, a byte order mark,
//! any document that is not UTF-8, and nesting deeper than [`MAX_DEPTH`]
//! (arrays within arrays, or components of a table header): a malformed input
//! gets an error, never a stack overflow.

use std::fmt::Write as _;

/// The deepest nesting accepted: arrays within arrays, and the components of
/// a `[header]` path.
pub const MAX_DEPTH: usize = 32;

/// A TOML value.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Value {
    /// A string.
    Str(String),
    /// A decimal integer.
    Int(i64),
    /// A boolean.
    Bool(bool),
    /// An array written as `[ ... ]`.
    Array(Vec<Value>),
    /// A table.
    Table(Table),
    /// An array of tables written as `[[name]]` headers.
    TableArray(Vec<Table>),
}

/// A table: keys in document order.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Table {
    entries: Vec<(String, Value)>,
    /// Defined by its own `[header]` (or as an element of `[[header]]`).
    defined: bool,
}

impl Table {
    /// The entries in document order.
    pub fn entries(&self) -> &[(String, Value)] {
        &self.entries
    }

    /// Looks a key up.
    pub fn get(&self, key: &str) -> Option<&Value> {
        self.entries.iter().find(|(k, _)| k == key).map(|(_, v)| v)
    }

    fn get_mut(&mut self, key: &str) -> Option<&mut Value> {
        self.entries
            .iter_mut()
            .find(|(k, _)| k == key)
            .map(|(_, v)| v)
    }
}

/// A parse error with its 1-based line.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Error {
    /// 1-based line of the error.
    pub line: usize,
    /// What is wrong.
    pub message: String,
}

impl std::fmt::Display for Error {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "line {}: {}", self.line, self.message)
    }
}

/// Parses a document.
pub fn parse(bytes: &[u8]) -> Result<Table, Error> {
    let text = std::str::from_utf8(bytes).map_err(|e| Error {
        line: 1 + bytes[..e.valid_up_to()]
            .iter()
            .filter(|&&b| b == b'\n')
            .count(),
        message: "the document is not UTF-8".to_string(),
    })?;
    if text.starts_with('\u{feff}') {
        return Err(Error {
            line: 1,
            message: "byte order mark".to_string(),
        });
    }
    let mut p = Parser {
        s: text.as_bytes(),
        text,
        i: 0,
        line: 1,
    };
    let mut root = Table {
        entries: Vec::new(),
        defined: true,
    };
    // Path of the table that key/value lines currently go to.
    let mut current: Vec<String> = Vec::new();
    loop {
        p.skip_ws();
        match p.peek() {
            None => break,
            Some(b'#') => {
                p.skip_comment()?;
                p.end_of_line()?;
            }
            Some(b'\n') | Some(b'\r') => p.end_of_line()?,
            Some(b'[') => {
                let line = p.line;
                p.i += 1;
                let array = p.peek() == Some(b'[');
                if array {
                    p.i += 1;
                }
                p.skip_ws();
                let path = p.key_path()?;
                if path.len() > MAX_DEPTH {
                    return Err(Error {
                        line,
                        message: format!("table headers deeper than {MAX_DEPTH} are not supported"),
                    });
                }
                p.skip_ws();
                p.expect(b']')?;
                if array {
                    p.expect(b']')?;
                }
                p.skip_ws();
                if p.peek() == Some(b'#') {
                    p.skip_comment()?;
                }
                p.end_of_line()?;
                define(&mut root, &path, array).map_err(|message| Error { line, message })?;
                current = path;
            }
            Some(_) => {
                let line = p.line;
                let key = p.key()?;
                p.skip_ws();
                if p.peek() == Some(b'.') {
                    return Err(p.err("dotted keys are not supported"));
                }
                p.expect(b'=')?;
                p.skip_ws();
                let value = p.value(0)?;
                p.skip_ws();
                if p.peek() == Some(b'#') {
                    p.skip_comment()?;
                }
                p.end_of_line()?;
                let table =
                    navigate(&mut root, &current).map_err(|message| Error { line, message })?;
                if table.get(&key).is_some() {
                    return Err(Error {
                        line,
                        message: format!("duplicate key {key:?}"),
                    });
                }
                table.entries.push((key, value));
            }
        }
    }
    Ok(root)
}

/// Defines `[path]` (array = false) or appends to `[[path]]` (array = true).
fn define(root: &mut Table, path: &[String], array: bool) -> Result<(), String> {
    let (last, parents) = path.split_last().ok_or("empty table header")?;
    let mut t = root;
    for k in parents {
        t = step(t, k, true)?;
    }
    match t.get_mut(last) {
        None => {
            let new = Table {
                entries: Vec::new(),
                defined: true,
            };
            let v = if array {
                Value::TableArray(vec![new])
            } else {
                Value::Table(new)
            };
            t.entries.push((last.clone(), v));
            Ok(())
        }
        Some(Value::Table(existing)) if !array => {
            if existing.defined {
                Err(format!("table [{}] is defined twice", path.join(".")))
            } else {
                existing.defined = true;
                Ok(())
            }
        }
        Some(Value::TableArray(list)) if array => {
            list.push(Table {
                entries: Vec::new(),
                defined: true,
            });
            Ok(())
        }
        Some(_) => Err(format!(
            "[{}{}{}] conflicts with an earlier definition of that key",
            if array { "[" } else { "" },
            path.join("."),
            if array { "]" } else { "" }
        )),
    }
}

/// Steps into key `k` of `t` for a header path. Missing tables are created
/// implicitly when `create` is set; an array of tables yields its last element.
fn step<'a>(t: &'a mut Table, k: &str, create: bool) -> Result<&'a mut Table, String> {
    if t.get(k).is_none() {
        if !create {
            return Err(format!("no table {k:?}"));
        }
        t.entries
            .push((k.to_string(), Value::Table(Table::default())));
    }
    match t.get_mut(k) {
        Some(Value::Table(inner)) => Ok(inner),
        Some(Value::TableArray(list)) => list
            .last_mut()
            .ok_or_else(|| format!("empty array of tables {k:?}")),
        _ => Err(format!("key {k:?} is not a table")),
    }
}

/// The table that `path` (the current header) names.
fn navigate<'a>(root: &'a mut Table, path: &[String]) -> Result<&'a mut Table, String> {
    let mut t = root;
    for k in path {
        t = step(t, k, false)?;
    }
    Ok(t)
}

struct Parser<'a> {
    s: &'a [u8],
    text: &'a str,
    i: usize,
    line: usize,
}

impl Parser<'_> {
    fn peek(&self) -> Option<u8> {
        self.s.get(self.i).copied()
    }

    fn err(&self, message: &str) -> Error {
        Error {
            line: self.line,
            message: message.to_string(),
        }
    }

    fn expect(&mut self, b: u8) -> Result<(), Error> {
        if self.peek() == Some(b) {
            self.i += 1;
            Ok(())
        } else {
            Err(self.err(&format!("expected {:?}", b as char)))
        }
    }

    fn skip_ws(&mut self) {
        while matches!(self.peek(), Some(b' ') | Some(b'\t')) {
            self.i += 1;
        }
    }

    /// Skips a comment up to (not including) the line end.
    fn skip_comment(&mut self) -> Result<(), Error> {
        while let Some(b) = self.peek() {
            if b == b'\n' || b == b'\r' {
                break;
            }
            if (b < 0x20 && b != b'\t') || b == 0x7f {
                return Err(self.err("control character in a comment"));
            }
            self.i += 1;
        }
        Ok(())
    }

    /// Consumes a line end (LF or CRLF) or the end of the document.
    fn end_of_line(&mut self) -> Result<(), Error> {
        match self.peek() {
            None => Ok(()),
            Some(b'\n') => {
                self.i += 1;
                self.line += 1;
                Ok(())
            }
            Some(b'\r') if self.s.get(self.i + 1) == Some(&b'\n') => {
                self.i += 2;
                self.line += 1;
                Ok(())
            }
            Some(_) => Err(self.err("unexpected text at the end of the line")),
        }
    }

    /// Skips whitespace, comments and line ends inside an array.
    fn skip_array_space(&mut self) -> Result<(), Error> {
        loop {
            self.skip_ws();
            match self.peek() {
                Some(b'#') => self.skip_comment()?,
                Some(b'\n') | Some(b'\r') => self.end_of_line()?,
                _ => return Ok(()),
            }
        }
    }

    fn key_path(&mut self) -> Result<Vec<String>, Error> {
        let mut path = vec![self.key()?];
        loop {
            self.skip_ws();
            if self.peek() != Some(b'.') {
                return Ok(path);
            }
            self.i += 1;
            self.skip_ws();
            path.push(self.key()?);
        }
    }

    fn key(&mut self) -> Result<String, Error> {
        match self.peek() {
            Some(b'"') => {
                if self.s[self.i..].starts_with(b"\"\"\"") {
                    return Err(self.err("multi-line strings are not supported"));
                }
                self.basic_string()
            }
            Some(b'\'') => {
                if self.s[self.i..].starts_with(b"'''") {
                    return Err(self.err("multi-line strings are not supported"));
                }
                self.literal_string()
            }
            _ => {
                let start = self.i;
                while let Some(b) = self.peek() {
                    if b.is_ascii_alphanumeric() || b == b'_' || b == b'-' {
                        self.i += 1;
                    } else {
                        break;
                    }
                }
                if start == self.i {
                    return Err(self.err("expected a key"));
                }
                Ok(self.text[start..self.i].to_string())
            }
        }
    }

    fn value(&mut self, depth: usize) -> Result<Value, Error> {
        match self.peek() {
            Some(b'"') => {
                if self.s[self.i..].starts_with(b"\"\"\"") {
                    return Err(self.err("multi-line strings are not supported"));
                }
                Ok(Value::Str(self.basic_string()?))
            }
            Some(b'\'') => {
                if self.s[self.i..].starts_with(b"'''") {
                    return Err(self.err("multi-line strings are not supported"));
                }
                Ok(Value::Str(self.literal_string()?))
            }
            Some(b'[') => {
                if depth >= MAX_DEPTH {
                    return Err(self.err(&format!(
                        "arrays nested deeper than {MAX_DEPTH} are not supported"
                    )));
                }
                self.i += 1;
                let mut items = Vec::new();
                loop {
                    self.skip_array_space()?;
                    if self.peek() == Some(b']') {
                        self.i += 1;
                        return Ok(Value::Array(items));
                    }
                    items.push(self.value(depth + 1)?);
                    self.skip_array_space()?;
                    match self.peek() {
                        Some(b',') => self.i += 1,
                        Some(b']') => {
                            self.i += 1;
                            return Ok(Value::Array(items));
                        }
                        _ => return Err(self.err("expected ',' or ']' in an array")),
                    }
                }
            }
            Some(b'{') => Err(self.err("inline tables are not supported")),
            Some(_) => {
                let start = self.i;
                while let Some(b) = self.peek() {
                    if b.is_ascii_alphanumeric() || matches!(b, b'_' | b'-' | b'+' | b'.' | b':') {
                        self.i += 1;
                    } else {
                        break;
                    }
                }
                let tok = &self.text[start..self.i];
                match tok {
                    "true" => Ok(Value::Bool(true)),
                    "false" => Ok(Value::Bool(false)),
                    _ => parse_int(tok)
                        .map(Value::Int)
                        .ok_or_else(|| self.err(&format!("unsupported value {tok:?}"))),
                }
            }
            None => Err(self.err("expected a value")),
        }
    }

    fn basic_string(&mut self) -> Result<String, Error> {
        self.i += 1; // opening quote
        let mut out = String::new();
        loop {
            let c = self.next_char()?;
            match c {
                '"' => return Ok(out),
                '\\' => {
                    let e = self.next_char()?;
                    match e {
                        'b' => out.push('\u{8}'),
                        't' => out.push('\t'),
                        'n' => out.push('\n'),
                        'f' => out.push('\u{c}'),
                        'r' => out.push('\r'),
                        '"' => out.push('"'),
                        '\\' => out.push('\\'),
                        'u' => out.push(self.unicode_escape(4)?),
                        'U' => out.push(self.unicode_escape(8)?),
                        _ => return Err(self.err("invalid escape in a string")),
                    }
                }
                c if is_control(c) => {
                    return Err(self.err("control character in a string"));
                }
                c => out.push(c),
            }
        }
    }

    fn literal_string(&mut self) -> Result<String, Error> {
        self.i += 1; // opening quote
        let mut out = String::new();
        loop {
            let c = self.next_char()?;
            match c {
                '\'' => return Ok(out),
                c if is_control(c) => {
                    return Err(self.err("control character in a string"));
                }
                c => out.push(c),
            }
        }
    }

    fn next_char(&mut self) -> Result<char, Error> {
        let c = self.text[self.i..]
            .chars()
            .next()
            .ok_or_else(|| self.err("unterminated string"))?;
        if c == '\n' || c == '\r' {
            return Err(self.err("unterminated string"));
        }
        self.i += c.len_utf8();
        Ok(c)
    }

    fn unicode_escape(&mut self, n: usize) -> Result<char, Error> {
        let digits = self
            .text
            .get(self.i..self.i + n)
            .filter(|d| d.bytes().all(|b| b.is_ascii_hexdigit()))
            .ok_or_else(|| self.err("invalid unicode escape"))?;
        let v = u32::from_str_radix(digits, 16).map_err(|_| self.err("invalid unicode escape"))?;
        self.i += n;
        char::from_u32(v).ok_or_else(|| self.err("unicode escape is not a scalar value"))
    }
}

/// TOML forbids these in strings: U+0000..U+001F except tab, and U+007F.
fn is_control(c: char) -> bool {
    (c < ' ' && c != '\t') || c == '\u{7f}'
}

/// `[+-]?(0|[1-9][0-9]*)` within i64; anything else is refused.
fn parse_int(tok: &str) -> Option<i64> {
    let digits = tok.strip_prefix(['+', '-']).unwrap_or(tok);
    if digits.is_empty()
        || !digits.bytes().all(|b| b.is_ascii_digit())
        || (digits.len() > 1 && digits.starts_with('0'))
    {
        return None;
    }
    tok.parse::<i64>().ok()
}

/// Writes a value as JSON (used by the table checker to show what it read).
pub fn to_json(v: &Value, out: &mut String) {
    match v {
        Value::Str(s) => json_string(s, out),
        Value::Int(n) => {
            let _ = write!(out, "{n}");
        }
        Value::Bool(b) => out.push_str(if *b { "true" } else { "false" }),
        Value::Array(items) => {
            out.push('[');
            for (i, x) in items.iter().enumerate() {
                if i > 0 {
                    out.push(',');
                }
                to_json(x, out);
            }
            out.push(']');
        }
        Value::Table(t) => table_to_json(t, out),
        Value::TableArray(list) => {
            out.push('[');
            for (i, t) in list.iter().enumerate() {
                if i > 0 {
                    out.push(',');
                }
                table_to_json(t, out);
            }
            out.push(']');
        }
    }
}

/// Writes a table as a JSON object.
pub fn table_to_json(t: &Table, out: &mut String) {
    out.push('{');
    for (i, (k, v)) in t.entries.iter().enumerate() {
        if i > 0 {
            out.push(',');
        }
        json_string(k, out);
        out.push(':');
        to_json(v, out);
    }
    out.push('}');
}

/// Writes a JSON string literal.
pub fn json_string(s: &str, out: &mut String) {
    out.push('"');
    for c in s.chars() {
        match c {
            '"' => out.push_str("\\\""),
            '\\' => out.push_str("\\\\"),
            c if (c as u32) < 0x20 || c == '\u{7f}' => {
                let _ = write!(out, "\\u{:04x}", c as u32);
            }
            c => out.push(c),
        }
    }
    out.push('"');
}
