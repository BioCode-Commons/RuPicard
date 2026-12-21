//! Native implementation of picard.util.TabbedTextFileWithHeaderParser.
#![allow(non_snake_case)]
pub use super::delimited_text_file_with_header_iterator::{ColumnLabels, HeaderError};
use super::{
    abstract_input_parser::Fields,
    basic_input_parser::BasicInputParser,
    delimited_text_file_with_header_iterator::{
        DelimitedTextFileWithHeaderIterator as Rows, Row as DelimitedRow,
    },
    tabbed_input_parser::TabbedInputParser,
};
use std::{cell::Cell, rc::Rc};
pub struct Row {
    inner: DelimitedRow,
}
impl Row {
    fn new(inner: DelimitedRow) -> Self {
        Self { inner }
    }
    pub fn getFields(&self) -> &Fields {
        self.inner.getFields()
    }
    pub fn into_fields(self) -> Fields {
        self.inner.fields
    }
    pub fn getField<'a>(
        &self,
        label: impl Into<Option<&'a str>>,
    ) -> Result<Option<&str>, HeaderError> {
        self.inner.getField(label)
    }
    pub fn getIntegerField<'a>(
        &self,
        label: impl Into<Option<&'a str>>,
    ) -> Result<Option<i32>, HeaderError> {
        self.inner.getIntegerField(label)
    }
    pub fn getCurrentLine(&self) -> Option<&str> {
        self.inner.getCurrentLine()
    }
}
pub struct TheIterator {
    rows: Rows,
    active: Rc<Cell<bool>>,
}
impl TheIterator {
    pub fn hasNext(&self) -> Result<bool, HeaderError> {
        self.rows.hasNext()
    }
    #[allow(clippy::should_implement_trait)]
    pub fn next(&self) -> Result<Row, HeaderError> {
        self.rows.next().map(Row::new)
    }
    pub fn remove(&self) -> Result<(), HeaderError> {
        Err(HeaderError::UnsupportedOperationException)
    }
    // Closing even an older iterator releases the shared slot without closing the parser.
    pub fn close(&self) {
        self.active.set(false);
    }
}
pub struct TabbedTextFileWithHeaderParser {
    rows: Rows,
    active: Rc<Cell<bool>>,
}
impl TabbedTextFileWithHeaderParser {
    pub fn new(parser: BasicInputParser) -> Result<Self, HeaderError> {
        Ok(Self {
            rows: Rows::new(parser)?,
            active: Rc::new(Cell::new(false)),
        })
    }
    pub fn file(file: &str) -> Result<Self, HeaderError> {
        Self::new(TabbedInputParser::files(false, &[file.to_owned()])?)
    }
    pub fn file_with_headers(file: &str, column_headers: Fields) -> Result<Self, HeaderError> {
        let parser = TabbedInputParser::files(false, &[file.to_owned()])?;
        // Explicit names leave the first row pending.
        Ok(Self {
            rows: Rows::with_headers(parser, Some((file, column_headers)))?,
            active: Rc::new(Cell::new(false)),
        })
    }
    pub fn hasColumn<'a>(&self, label: impl Into<Option<&'a str>>) -> bool {
        self.rows.hasColumn(label)
    }
    pub fn columnLabels(&self) -> ColumnLabels {
        self.rows.columnLabels()
    }
    pub fn columnLabelsList(&self) -> Rc<[Option<String>]> {
        self.columnLabels().snapshot().into()
    }
    pub fn iterator(&self) -> Result<TheIterator, HeaderError> {
        if self.active.replace(true) {
            return Err(HeaderError::ConcurrentModificationException);
        }
        Ok(TheIterator {
            rows: self.rows.clone(),
            active: self.active.clone(),
        })
    }
    pub fn close(&self) {
        self.rows.close();
    }
    pub fn getCurrentLineNumber(&self) -> i32 {
        self.rows.getCurrentLineNumber()
    }
    pub fn getColumnNames(&self) -> ColumnLabels {
        self.rows.getColumnNames()
    }
}
