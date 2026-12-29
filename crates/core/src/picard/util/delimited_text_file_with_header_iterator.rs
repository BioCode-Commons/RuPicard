//! Native implementation of picard.util.DelimitedTextFileWithHeaderIterator.
#![allow(non_snake_case)]
use super::{
    abstract_input_parser::{Fields, InputParser, ParseError},
    basic_input_parser::BasicInputParser,
};
use crate::helpers::exceptions::{error, without_message};
use rupicard_jdk::java::{lang::throwable::ThrowableRef, util::hash_map::JavaHashMap};
use std::{cell::RefCell, fmt, rc::Rc};
#[derive(Debug)]
pub enum HeaderError {
    Parser(ParseError),
    PicardException(String),
    NoSuchElementException(String),
    NullPointerException,
    ArrayIndexOutOfBoundsException { index: usize, length: usize },
    NumberFormatException(String),
    UnsupportedOperationException,
    ConcurrentModificationException,
}
impl HeaderError {
    /// What Java throws, with its cause.
    pub fn exception(&self) -> ThrowableRef {
        let class = match self {
            Self::Parser(e) => return e.exception(),
            Self::PicardException(_) => "picard.PicardException",
            Self::NoSuchElementException(_) => "java.util.NoSuchElementException",
            Self::NullPointerException => "java.lang.NullPointerException",
            Self::ArrayIndexOutOfBoundsException { .. } => {
                "java.lang.ArrayIndexOutOfBoundsException"
            }
            Self::NumberFormatException(_) => "java.lang.NumberFormatException",
            Self::UnsupportedOperationException => {
                return without_message("java.lang.UnsupportedOperationException").into();
            }
            Self::ConcurrentModificationException => "java.util.ConcurrentModificationException",
        };
        error(class, self.to_string()).into()
    }
}
impl From<HeaderError> for ThrowableRef {
    fn from(error: HeaderError) -> Self {
        error.exception()
    }
}
impl From<ParseError> for HeaderError {
    fn from(error: ParseError) -> Self {
        Self::Parser(error)
    }
}
impl std::error::Error for HeaderError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Parser(error) => Some(error),
            _ => None,
        }
    }
}
impl fmt::Display for HeaderError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self{
 Self::Parser(error)=>fmt::Display::fmt(error,f),
 Self::PicardException(message)|Self::NoSuchElementException(message)=>f.write_str(message),
 Self::NullPointerException=>f.write_str("Cannot invoke \"java.lang.Integer.intValue()\" because the return value of \"java.util.Map.get(Object)\" is null"),
 Self::ArrayIndexOutOfBoundsException{index,length}=>write!(f,"Index {index} out of bounds for length {length}"),
 Self::NumberFormatException(value)=>write!(f,"For input string: \"{value}\""),
 Self::UnsupportedOperationException=>Ok(()),Self::ConcurrentModificationException=>f.write_str("Only one iterator allowed at a time."),
}
    }
}
// Integer.parseInt inspects each UTF-16 unit using Character.digit. Supplementary
// digits are surrogate pairs and cannot count as a single decimal digit here.
fn parse_integer(value: &str) -> Result<i32, HeaderError> {
    let invalid = || HeaderError::NumberFormatException(value.to_owned());
    if value.is_ascii() {
        return value.parse::<i32>().map_err(|_| invalid());
    }
    const ZEROES: &[u32] = &[
        0x0660, 0x06f0, 0x07c0, 0x0966, 0x09e6, 0x0a66, 0x0ae6, 0x0b66, 0x0be6, 0x0c66, 0x0ce6,
        0x0d66, 0x0de6, 0x0e50, 0x0ed0, 0x0f20, 0x1040, 0x1090, 0x17e0, 0x1810, 0x1946, 0x19d0,
        0x1a80, 0x1a90, 0x1b50, 0x1bb0, 0x1c40, 0x1c50, 0xa620, 0xa8d0, 0xa900, 0xa9d0, 0xa9f0,
        0xaa50, 0xabf0, 0xff10,
    ];
    let mut normalized = String::with_capacity(value.len());
    for c in value.chars() {
        if c.is_ascii() {
            normalized.push(c);
        } else {
            let digit = ZEROES
                .iter()
                .find_map(|&zero| (c as u32).checked_sub(zero).filter(|&n| n < 10))
                .ok_or_else(invalid)?;
            normalized.push(char::from(b'0' + digit as u8));
        }
    }
    normalized.parse::<i32>().map_err(|_| invalid())
}
/// The columns by label, in the order of Java's map, which callers see.
struct LabelMap(JavaHashMap<Option<String>, usize>);
impl LabelMap {
    fn new(columns: Fields) -> Self {
        let mut map = JavaHashMap::new();
        for (index, label) in columns.into_iter().enumerate() {
            map.put(label, index);
        }
        Self(map)
    }
    fn index(&self, label: Option<&str>) -> Option<usize> {
        self.0.get(&label.map(str::to_owned)).copied()
    }
    fn snapshot(&self) -> Fields {
        self.0.iter().map(|(label, _)| label.clone()).collect()
    }
    fn remove(&mut self, label: Option<&str>) -> bool {
        self.0.remove(&label.map(str::to_owned)).is_some()
    }
}

struct State {
    parser: BasicInputParser,
    labels: LabelMap,
}
impl State {
    fn index(&self, label: Option<&str>) -> Option<usize> {
        self.labels.index(label)
    }
}
/// Live view. Removing a column also changes lookups for previously read rows.
#[derive(Clone)]
pub struct ColumnLabels {
    shared: Rc<RefCell<State>>,
    writable: bool,
}
impl ColumnLabels {
    pub fn snapshot(&self) -> Fields {
        self.shared.borrow().labels.snapshot()
    }
    pub fn remove<'a>(&self, label: impl Into<Option<&'a str>>) -> Result<bool, HeaderError> {
        if !self.writable {
            return Err(HeaderError::UnsupportedOperationException);
        }
        Ok(self.shared.borrow_mut().labels.remove(label.into()))
    }
}
impl IntoIterator for ColumnLabels {
    type Item = Option<String>;
    type IntoIter = std::vec::IntoIter<Self::Item>;
    fn into_iter(self) -> Self::IntoIter {
        self.snapshot().into_iter()
    }
}
pub struct Row {
    pub fields: Fields,
    pub current_line: Option<String>,
    shared: Rc<RefCell<State>>,
}
impl Row {
    fn new(fields: Fields, source: Option<String>, shared: Rc<RefCell<State>>) -> Self {
        Self {
            fields,
            current_line: source,
            shared,
        }
    }
    pub fn getFields(&self) -> &Fields {
        &self.fields
    }
    fn at(&self, index: usize) -> Result<Option<&str>, HeaderError> {
        self.fields.get(index).map(Option::as_deref).ok_or(
            HeaderError::ArrayIndexOutOfBoundsException {
                index,
                length: self.fields.len(),
            },
        )
    }
    pub fn getField<'a>(
        &self,
        column_label: impl Into<Option<&'a str>>,
    ) -> Result<Option<&str>, HeaderError> {
        let label = column_label.into();
        let state = self.shared.borrow();
        let index = state.index(label).ok_or_else(|| {
            HeaderError::NoSuchElementException(format!(
                "column {} in {}",
                label.unwrap_or("null"),
                state.parser.file_name()
            ))
        })?;
        self.at(index)
    }
    pub fn getIntegerField<'a>(
        &self,
        column_label: impl Into<Option<&'a str>>,
    ) -> Result<Option<i32>, HeaderError> {
        // Unboxing an unknown column produces a different error from getField.
        let index = self
            .shared
            .borrow()
            .index(column_label.into())
            .ok_or(HeaderError::NullPointerException)?;
        self.at(index)?.map(parse_integer).transpose()
    }
    pub fn getCurrentLine(&self) -> Option<&str> {
        self.current_line.as_deref()
    }
}
#[derive(Clone)]
pub struct DelimitedTextFileWithHeaderIterator {
    shared: Rc<RefCell<State>>,
}
impl DelimitedTextFileWithHeaderIterator {
    pub fn new(parser: BasicInputParser) -> Result<Self, HeaderError> {
        Self::with_headers(parser, None)
    }
    pub(super) fn with_headers(
        mut parser: BasicInputParser,
        headers: Option<(&str, Fields)>,
    ) -> Result<Self, HeaderError> {
        if !parser.has_next()? {
            let name = headers.as_ref().map_or_else(|| parser.file_name(), |h| h.0);
            return Err(HeaderError::PicardException(format!(
                "No header line found in file {name}"
            )));
        }
        let labels = LabelMap::new(match headers {
            Some((_, labels)) => labels,
            None => parser.next_fields()?,
        });
        Ok(Self {
            shared: Rc::new(RefCell::new(State { parser, labels })),
        })
    }
    pub fn hasColumn<'a>(&self, label: impl Into<Option<&'a str>>) -> bool {
        self.shared.borrow().index(label.into()).is_some()
    }
    pub fn columnLabels(&self) -> ColumnLabels {
        ColumnLabels {
            shared: self.shared.clone(),
            writable: true,
        }
    }
    pub fn getCurrentLineNumber(&self) -> i32 {
        self.shared.borrow().parser.current_line_number()
    }
    pub fn getColumnNames(&self) -> ColumnLabels {
        ColumnLabels {
            shared: self.shared.clone(),
            writable: false,
        }
    }
    pub fn hasNext(&self) -> Result<bool, HeaderError> {
        Ok(self.shared.borrow_mut().parser.has_next()?)
    }
    #[allow(clippy::should_implement_trait)]
    pub fn next(&self) -> Result<Row, HeaderError> {
        let mut state = self.shared.borrow_mut();
        let fields = state.parser.next_fields()?;
        let source = state.parser.current_line().map(str::to_owned);
        Ok(Row::new(fields, source, self.shared.clone()))
    }
    pub fn remove(&self) -> Result<(), HeaderError> {
        Err(HeaderError::UnsupportedOperationException)
    }
    pub fn close(&self) {
        self.shared.borrow_mut().parser.close();
    }
}
