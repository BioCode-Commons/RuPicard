//! Port of `picard/util/DelimitedTextFileWithHeaderIterator.java` (owner: U-TEXT).
use super::{abstract_input_parser::Fields, basic_input_parser::BasicInputParser};
use crate::picard::picard_exception::{picard_exception, throwable};
use rupicard_boundary::{
    batch::Caps,
    channel::{Channel, Fault, Transport},
    value::Value,
    wire::JavaString,
};
use rupicard_spi::{
    functions::{Container, Key, Order, Step},
    runtime,
};
use std::rc::Rc;

pub struct Row {
    pub fields: Fields,
    pub current_line: Option<String>,
    labels: Rc<Fields>,
    file: String,
}
impl Row {
    fn index(&self, label: &str) -> Option<usize> {
        self.labels
            .iter()
            .rposition(|x| x.as_deref() == Some(label))
    }
    fn at<T: Transport>(&self, ch: &mut Channel<T>, i: usize) -> Result<Option<&str>, Fault> {
        self.fields.get(i).map(Option::as_deref).ok_or_else(|| {
            throwable(
                ch,
                "java.lang.ArrayIndexOutOfBoundsException",
                Some(&JavaString::of(&format!(
                    "Index {i} out of bounds for length {}",
                    self.fields.len()
                ))),
                None,
            )
        })
    }
    pub fn field<T: Transport>(
        &self,
        ch: &mut Channel<T>,
        label: &str,
    ) -> Result<Option<&str>, Fault> {
        let i = self.index(label).ok_or_else(|| {
            throwable(
                ch,
                "java.util.NoSuchElementException",
                Some(&JavaString::of(&format!("column {label} in {}", self.file))),
                None,
            )
        })?;
        self.at(ch, i)
    }
    pub fn integer_field<T: Transport>(
        &self,
        ch: &mut Channel<T>,
        label: &str,
    ) -> Result<Option<i32>, Fault> {
        let i=self.index(label).ok_or_else(||throwable(ch,"java.lang.NullPointerException",Some(&JavaString::of("Cannot invoke \"java.lang.Integer.intValue()\" because the return value of \"java.util.Map.get(Object)\" is null")),None))?;
        let Some(value) = self.at(ch, i)? else {
            return Ok(None);
        };
        match runtime::parse_number(ch, runtime::Number::Integer, &JavaString::of(value))? {
            Value::Int(n) => Ok(Some(n)),
            _ => Err(Fault::Internal("expected Integer".into())),
        }
    }
}

pub struct DelimitedTextFileWithHeaderIterator {
    parser: BasicInputParser,
    labels: Rc<Fields>,
}
impl DelimitedTextFileWithHeaderIterator {
    pub fn new<T: Transport>(ch: &mut Channel<T>, parser: BasicInputParser) -> Result<Self, Fault> {
        Self::with_headers(ch, parser, None)
    }
    pub(super) fn with_headers<T: Transport>(
        ch: &mut Channel<T>,
        mut parser: BasicInputParser,
        headers: Option<(&str, Fields)>,
    ) -> Result<Self, Fault> {
        if !parser.has_next().map_err(|e| e.raise(ch))? {
            let file = headers
                .as_ref()
                .map(|h| h.0)
                .unwrap_or_else(|| parser.file_name());
            return Err(picard_exception(
                ch,
                &JavaString::of(&format!("No header line found in file {file}")),
            ));
        }
        let labels = match headers {
            Some((_, labels)) => labels,
            None => parser.next_fields().map_err(|e| e.raise(ch))?,
        };
        Ok(Self {
            parser,
            labels: Rc::new(labels),
        })
    }
    pub fn has_column(&self, label: &str) -> bool {
        self.labels.iter().any(|l| l.as_deref() == Some(label))
    }
    pub fn column_labels<T: Transport>(
        &self,
        ch: &mut Channel<T>,
        caps: &Caps,
    ) -> Result<Fields, Fault> {
        let steps: Vec<_> = self
            .labels
            .iter()
            .map(|s| {
                Step::Put(Key::Value(
                    s.as_ref()
                        .map_or(Value::Null, |s| Value::Str(JavaString::of(s))),
                ))
            })
            .collect();
        let mut order = Order::new(Container::HashMap(None));
        let indices = order.after(ch, caps, &steps)?;
        order.release(ch)?;
        Ok(indices
            .into_iter()
            .map(|i| self.labels[i as usize].clone())
            .collect())
    }
    pub fn current_line_number(&self) -> i32 {
        self.parser.current_line_number()
    }
    pub fn has_next<T: Transport>(&mut self, ch: &mut Channel<T>) -> Result<bool, Fault> {
        self.parser.has_next().map_err(|e| e.raise(ch))
    }
    pub fn next_row<T: Transport>(&mut self, ch: &mut Channel<T>) -> Result<Row, Fault> {
        let fields = self.parser.next_fields().map_err(|e| e.raise(ch))?;
        Ok(Row {
            fields,
            current_line: self.parser.current_line().map(str::to_owned),
            labels: self.labels.clone(),
            file: self.parser.file_name().into(),
        })
    }
    pub fn remove<T: Transport>(&self, ch: &mut Channel<T>) -> Result<(), Fault> {
        Err(throwable(
            ch,
            "java.lang.UnsupportedOperationException",
            None,
            None,
        ))
    }
    pub fn close(&mut self) {
        self.parser.close()
    }
}
