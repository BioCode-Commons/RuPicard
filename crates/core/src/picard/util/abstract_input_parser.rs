//! Native implementation of picard.util.AbstractInputParser.
#![allow(non_snake_case)]
use super::{csv_input_parser::CsvInputParser, tabbed_input_parser::TabbedInputParser};
use std::{fmt, io};
pub type Fields = Vec<Option<String>>;
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum Delimiter {
    Whitespace,
    Csv,
    Tab,
}
pub struct AbstractInputParser {
    delimiter: Delimiter,
    grouped: bool,
    word_count: i32,
    skip_blank_lines: bool,
}
impl AbstractInputParser {
    pub fn new(delimiter: Delimiter, grouped: bool) -> Self {
        Self {
            delimiter,
            grouped,
            word_count: 0,
            skip_blank_lines: true,
        }
    }
    pub fn calculateWordCount(&mut self, line: &str) {
        let mut words = 0_i32;
        let mut delimiter = true;
        for b in line.bytes() {
            let next = self.isDelimiter(b);
            if delimiter && (!next || !self.isTreatGroupedDelimitersAsOne()) {
                words = words.wrapping_add(1);
            }
            delimiter = next;
        }
        if delimiter && !self.isTreatGroupedDelimitersAsOne() {
            words = words.wrapping_add(1);
        }
        self.setWordCount(words);
    }
    pub fn isComment(line: &str) -> bool {
        line.starts_with('#')
    }
    pub fn isBlank(line: &str) -> bool {
        line.is_empty()
    }
    pub fn isDelimiter(&self, b: u8) -> bool {
        match self.delimiter {
            Delimiter::Whitespace => matches!(b, b' ' | b'\t'),
            Delimiter::Csv => CsvInputParser::isDelimiter(b),
            Delimiter::Tab => TabbedInputParser::isDelimiter(b),
        }
    }
    pub fn getWordCount(&self) -> i32 {
        self.word_count
    }
    pub fn setWordCount(&mut self, count: i32) {
        self.word_count = count;
    }
    pub fn isTreatGroupedDelimitersAsOne(&self) -> bool {
        self.grouped
    }
    pub fn setTreatGroupedDelimitersAsOne(&mut self, grouped: bool) {
        self.grouped = grouped;
    }
    pub fn isSkipBlankLines(&self) -> bool {
        self.skip_blank_lines
    }
    pub fn setSkipBlankLines(&mut self, skip: bool) {
        self.skip_blank_lines = skip;
    }
}
pub trait InputParser {
    fn close(&mut self);
    fn readNextLine(&mut self) -> Result<Option<String>, ParseError>;
    fn getFileName(&self) -> &str;
    fn config(&mut self) -> &mut AbstractInputParser;
    fn has_next(&mut self) -> Result<bool, ParseError>;
    fn is_iterating(&self) -> bool;
    fn iterator(&mut self) -> Result<(), ParseError> {
        if self.is_iterating() {
            return Err(ParseError::AlreadyIterating);
        }
        self.has_next().map(|_| ())
    }
    fn advance(&mut self) -> Result<Option<Fields>, ParseError> {
        while let Some(line) = self.readNextLine()? {
            if (self.config().isSkipBlankLines() && AbstractInputParser::isBlank(&line))
                || AbstractInputParser::isComment(&line)
            {
                continue;
            }
            return self.parseLine(&line).map(Some);
        }
        Ok(None)
    }
    fn parseLine(&mut self, line: &str) -> Result<Fields, ParseError> {
        let config = self.config();
        if config.getWordCount() == 0 {
            config.calculateWordCount(line);
        }
        let count = config.getWordCount();
        let width = usize::try_from(count).map_err(|_| ParseError::NegativeWidth(count))?;
        let mut parts = Vec::with_capacity(width);
        let mut start = 0;
        for (i, byte) in line
            .bytes()
            .enumerate()
            .chain(std::iter::once((line.len(), 0)))
        {
            let end = i == line.len();
            if !end && !config.isDelimiter(byte) {
                continue;
            }
            // The final empty field changes the inferred width without assigning a value.
            if start != i || (!end && !config.isTreatGroupedDelimitersAsOne()) {
                if parts.len() == width {
                    // Delimiter assignments increment the index before checking bounds.
                    return Err(ParseError::Wide {
                        file: self.getFileName().to_owned(),
                        line: line.to_owned(),
                        width,
                        index: width + usize::from(!end),
                    });
                }
                parts.push((start != i).then(|| line[start..i].to_owned()));
            }
            start = i + 1;
        }
        parts.resize(width, None);
        Ok(parts)
    }
}
#[derive(Debug)]
pub enum ParseError {
    EmptyInputs,
    AlreadyIterating,
    Exhausted,
    Remove,
    Wide {
        file: String,
        line: String,
        width: usize,
        index: usize,
    },
    Read(String, io::Error),
    NegativeWidth(i32),
    Open(String, String),
}
impl fmt::Display for ParseError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::EmptyInputs => f.write_str("At least one input must be specified."),
            Self::AlreadyIterating => f.write_str(
                "iterator() method can only be called once, before thefirst call to hasNext()",
            ),
            Self::Exhausted => f.write_str("NoSuchElementException"),
            Self::Remove => f.write_str("Remove() not supported."),
            Self::Wide {
                file,
                line,
                width,
                index,
            } => write!(
                f,
                "Unexpected number of elements found when parsing file {file}: {index}.  Expected a maximum of {width} elements per line:{line}"
            ),
            Self::Read(file, _) => write!(f, "Error reading from file {file}"),
            Self::NegativeWidth(width) => write!(f, "{width}"),
            Self::Open(file, detail) => write!(f, "Error opening file: {file} ({detail})"),
        }
    }
}
impl std::error::Error for ParseError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Read(_, error) => Some(error),
            _ => None,
        }
    }
}
