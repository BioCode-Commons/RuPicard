//! Native implementation of picard.util.AbstractInputParser.
#![allow(non_snake_case)]
use super::{csv_input_parser::CsvInputParser, tabbed_input_parser::TabbedInputParser};
use crate::helpers::exceptions::{
    bounds, caused, error, picard_error, runtime_io_of, throwable, without_message,
};
use rupicard_jdk::java::lang::throwable::ThrowableRef;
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
    Open(ThrowableRef),
}
impl ParseError {
    /// What Java throws, with its cause.
    pub fn exception(&self) -> ThrowableRef {
        let class = match self {
            Self::EmptyInputs => "java.lang.IllegalArgumentException",
            Self::AlreadyIterating => "java.lang.IllegalStateException",
            Self::Exhausted => return without_message("java.util.NoSuchElementException").into(),
            Self::Remove => "java.lang.UnsupportedOperationException",
            // The store fails at the first index behind the array. The message can already name the
            // next one.
            Self::Wide { width, .. } => {
                let cause = bounds(*width as i32, *width);
                return caused(picard_error(self.to_string()), cause);
            }
            Self::Read(_, cause) => {
                let cause = throwable(cause).unwrap_or_else(|| runtime_io_of(cause));
                return caused(picard_error(self.to_string()), cause);
            }
            Self::NegativeWidth(_) => "java.lang.NegativeArraySizeException",
            Self::Open(thrown) => return thrown.clone(),
        };
        error(class, self.to_string()).into()
    }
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
            Self::Open(thrown) => write!(f, "{thrown}"),
        }
    }
}
impl std::error::Error for ParseError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Read(_, error) => Some(error),
            Self::Open(thrown) => Some(thrown),
            _ => None,
        }
    }
}

#[cfg(test)]
mod tests {
    use crate::{
        helpers::uncaught::describe, picard::util::tabbed_text_file_with_header_parser::*,
    };
    use std::path::Path;

    /// What a failed parser throws as it reaches the user.
    fn failure(name: &str, content: Option<&str>) -> String {
        let path = std::env::temp_dir().join(format!("{name}-{}", std::process::id()));
        match content {
            Some(content) => std::fs::write(&path, content).unwrap(),
            None => std::fs::create_dir(&path).unwrap(),
        }
        let file = path.to_str().unwrap();
        let read = |file| -> Result<(), Box<dyn std::error::Error>> {
            let rows = TabbedTextFileWithHeaderParser::file(file)?.iterator()?;
            while rows.hasNext()? {
                rows.next()?.getField("a")?;
            }
            Ok(())
        };
        let text = describe(&*read(file).unwrap_err());
        match content {
            Some(_) => std::fs::remove_file(&path).unwrap(),
            None => std::fs::remove_dir(&path).unwrap(),
        }
        text.replace(file, "FILE")
    }

    #[test]
    fn the_errors_of_a_table_have_class_and_cause() {
        let bounds = "java.lang.ArrayIndexOutOfBoundsException: Index 1 out of bounds for length 1";
        let wide = |index, line| {
            format!(
                "picard.PicardException: Unexpected number of elements found when parsing file FILE: \
                 {index}.  Expected a maximum of 1 elements per line:{line}\nCaused by: {bounds}"
            )
        };
        assert_eq!(failure("wide", Some("a\nb\tc\n")), wide(1, "b\tc"));
        assert_eq!(failure("wider", Some("a\nb\tc\td\n")), wide(2, "b\tc\td"));
        let io = "java.io.IOException: Is a directory";
        assert_eq!(
            failure("directory", None),
            format!(
                "picard.PicardException: Error reading from file FILE\n\
                 Caused by: htsjdk.samtools.util.RuntimeIOException: {io}\nCaused by: {io}"
            )
        );
        assert_eq!(
            failure("empty", Some("")),
            "picard.PicardException: No header line found in file FILE"
        );
        assert_eq!(
            failure("column", Some("b\nc\n")),
            "java.util.NoSuchElementException: column a in FILE"
        );
        assert!(!Path::new("/none").exists());
        let missing = TabbedTextFileWithHeaderParser::file("/none").err().unwrap();
        let cause = "java.nio.file.NoSuchFileException: /none";
        let expected =
            format!("htsjdk.samtools.SAMException: Error opening file: /none\nCaused by: {cause}");
        assert_eq!(describe(&missing), expected);
    }
}
