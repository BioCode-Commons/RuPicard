//! Port of `picard/illumina/parser/readers/BarcodeFileReader.java` (owner: T33A).
#![allow(non_snake_case)]

use super::super::illumina_text_iterator::TextRows;
use super::locs_file_reader::exception;
use rupicard_jdk::java::lang::throwable::JResult;
use std::path::Path;

const Y_OR_N_COLUMN: usize = 1;
const BARCODE_COLUMN: usize = 2;

pub struct BarcodeFileReader {
    text_iterator: TextRows,
}

impl BarcodeFileReader {
    pub fn new(file: Option<&Path>) -> JResult<Self> {
        Ok(Self {
            text_iterator: TextRows::files(false, [file])?,
        })
    }

    #[allow(clippy::should_implement_trait)]
    pub fn next(&mut self) -> JResult<Option<String>> {
        // The parser prefetches another row before the column accesses below.
        let mut fields = self.text_iterator.next_fields()?;
        let len = fields.len();
        let bounds = |index| {
            exception(
                "java.lang.ArrayIndexOutOfBoundsException",
                format!("Index {index} out of bounds for length {len}"),
            )
        };
        let flag = fields
            .get(Y_OR_N_COLUMN)
            .ok_or_else(|| bounds(Y_OR_N_COLUMN))?
            .as_deref()
            .ok_or_else(|| {
                exception(
                    "java.lang.NullPointerException",
                    r#"Cannot invoke "String.equals(Object)" because "fields[1]" is null"#,
                )
            })?;
        if flag == "Y" {
            fields
                .get_mut(BARCODE_COLUMN)
                .map(Option::take)
                .ok_or_else(|| bounds(BARCODE_COLUMN))
        } else {
            Ok(None)
        }
    }

    pub fn hasNext(&mut self) -> JResult<bool> {
        self.text_iterator.has_next()
    }

    pub fn remove(&self) -> JResult<()> {
        Err(exception(
            "java.lang.UnsupportedOperationException",
            "Remove is not supported by picard.illumina.parser.readers.BarcodeFileReader",
        ))
    }

    pub fn close(&mut self) -> JResult<()> {
        self.text_iterator.close();
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Cursor;

    use crate::picard::util::basic_input_parser::BasicInputParser;

    fn reader(data: &'static [u8]) -> BarcodeFileReader {
        BarcodeFileReader {
            text_iterator: TextRows::from_parser(
                BasicInputParser::streams(false, vec![Box::new(Cursor::new(data))]).unwrap(),
            ),
        }
    }

    #[test]
    fn null_is_distinct_from_end_of_input() {
        let mut r = reader(b"# comment\nAA\tY\tCC\nTT\tN\nGG\ty\tAA\nCC\tY\t\n");
        assert_eq!(r.next().unwrap().as_deref(), Some("CC"));
        for _ in 0..3 {
            assert!(r.hasNext().unwrap());
            assert_eq!(r.next().unwrap(), None);
        }
        assert!(!r.hasNext().unwrap());
        let err = r.next().unwrap_err();
        assert_eq!(err.class, "java.util.NoSuchElementException");
        assert!(err.message.is_none());
    }

    #[test]
    fn access_barcode_column_only_for_a_match() {
        let mut r = reader(b"TT N\nAA Y\n");
        assert_eq!(r.next().unwrap(), None);
        assert_eq!(
            r.next().unwrap_err().class,
            "java.lang.ArrayIndexOutOfBoundsException"
        );
        let mut r = reader(b"AA\t\tCC\n");
        assert_eq!(
            r.next().unwrap_err().class,
            "java.lang.NullPointerException"
        );
    }

    #[test]
    fn lookahead_can_fail_before_the_current_row_is_returned() {
        let mut r = reader(b"AA Y CC\nTT Y AC extra\nGG Y TA\n");
        assert_eq!(r.next().unwrap_err().class, "picard.PicardException");
        assert_eq!(r.next().unwrap().as_deref(), Some("CC"));
        assert_eq!(r.next().unwrap().as_deref(), Some("TA"));
    }
}
