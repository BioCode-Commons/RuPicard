//! Native implementation of picard.util.BasicInputParser.
#![allow(non_snake_case)]
use super::abstract_input_parser::{
    AbstractInputParser, Delimiter, Fields, InputParser, ParseError,
};
use ruhtsjdk::htsjdk::samtools::util::{BufferedLineReader, IOUtil};
use std::{io::Read, path::Path};
type Input = (Option<String>, Box<dyn Read>);
pub struct BasicInputParser {
    pub config: AbstractInputParser,
    inputs: std::vec::IntoIter<Input>,
    reader: BufferedLineReader<Box<dyn Read>>,
    name: Option<String>,
    current: Option<String>,
    current_number: i32,
    next_line: Option<String>,
    next_number: i32,
    iterating: bool,
    pending: Option<Fields>,
}
impl BasicInputParser {
    pub fn streams(grouped: bool, inputs: Vec<Box<dyn Read>>) -> Result<Self, ParseError> {
        Self::streams_with_delimiter(Delimiter::Whitespace, grouped, inputs)
    }
    pub fn streams_with_count(
        grouped: bool,
        word_count: i32,
        inputs: Vec<Box<dyn Read>>,
    ) -> Result<Self, ParseError> {
        let mut parser = Self::streams(grouped, inputs)?;
        parser.config.setWordCount(word_count);
        Ok(parser)
    }
    pub fn files(grouped: bool, paths: &[String]) -> Result<Self, ParseError> {
        Self::files_with_delimiter(Delimiter::Whitespace, grouped, paths)
    }
    pub fn files_with_count(
        grouped: bool,
        word_count: i32,
        paths: &[String],
    ) -> Result<Self, ParseError> {
        let mut parser = Self::files(grouped, paths)?;
        parser.config.setWordCount(word_count);
        Ok(parser)
    }
    pub(super) fn streams_with_delimiter(
        delimiter: Delimiter,
        grouped: bool,
        inputs: Vec<Box<dyn Read>>,
    ) -> Result<Self, ParseError> {
        Self::new(
            delimiter,
            grouped,
            inputs.into_iter().map(|reader| (None, reader)).collect(),
        )
    }
    pub(super) fn files_with_delimiter(
        delimiter: Delimiter,
        grouped: bool,
        paths: &[String],
    ) -> Result<Self, ParseError> {
        Self::new(delimiter, grouped, Self::filesToInputStreams(paths)?)
    }
    fn new(delimiter: Delimiter, grouped: bool, inputs: Vec<Input>) -> Result<Self, ParseError> {
        let mut inputs = inputs.into_iter();
        let (name, reader) = inputs.next().ok_or(ParseError::EmptyInputs)?;
        Ok(Self {
            config: AbstractInputParser::new(delimiter, grouped),
            inputs,
            reader: BufferedLineReader::new(reader),
            name,
            current: None,
            current_number: 0,
            next_line: None,
            next_number: 0,
            iterating: false,
            pending: None,
        })
    }
    fn filesToInputStreams(paths: &[String]) -> Result<Vec<Input>, ParseError> {
        let mut inputs = Vec::with_capacity(paths.len());
        for raw in paths {
            // java.io.File removes repeated and trailing separators on Unix.
            let mut path = String::with_capacity(raw.len());
            for c in raw.chars() {
                if c != '/' || !path.ends_with('/') {
                    path.push(c);
                }
            }
            if path.len() > 1 && path.ends_with('/') {
                path.pop();
            }
            let input: Box<dyn Read> = IOUtil::openFileForReading(path.as_str())
                .map_err(|e| ParseError::Open(path.clone(), e.to_string()))?;
            // File.getAbsolutePath leaves relative dot components intact.
            let absolute = if Path::new(&path).is_absolute() {
                path.clone()
            } else {
                std::env::current_dir()
                    .map_err(|e| ParseError::Open(path.clone(), e.to_string()))?
                    .join(&path)
                    .to_string_lossy()
                    .into_owned()
            };
            inputs.push((Some(absolute), input));
        }
        Ok(inputs)
    }
    fn advanceFile(&mut self) -> bool {
        let Some((name, input)) = self.inputs.next() else {
            return false;
        };
        self.name = name;
        self.next_number = 0;
        self.next_line = None;
        self.reader = BufferedLineReader::new(input);
        true
    }
    pub fn getCurrentLine(&self) -> Option<&str> {
        self.current.as_deref()
    }
    pub fn getCurrentLineNumber(&self) -> i32 {
        self.current_number
    }
    pub fn file_name(&self) -> &str {
        self.getFileName()
    }
    pub fn current_line(&self) -> Option<&str> {
        self.getCurrentLine()
    }
    pub fn current_line_number(&self) -> i32 {
        self.getCurrentLineNumber()
    }
    pub fn begin(&mut self) -> Result<(), ParseError> {
        self.iterator()
    }
    pub fn has_next(&mut self) -> Result<bool, ParseError> {
        if !self.iterating {
            self.pending = self.advance()?;
            self.iterating = true;
        }
        Ok(self.pending.is_some())
    }
    pub fn peek(&self) -> Option<&Fields> {
        self.pending.as_ref()
    }
    pub fn next_fields(&mut self) -> Result<Fields, ParseError> {
        if !self.has_next()? {
            return Err(ParseError::Exhausted);
        }
        // Prefetch before replacing the pending row. Failed lookahead leaves it intact.
        let next = self.advance()?;
        std::mem::replace(&mut self.pending, next).ok_or(ParseError::Exhausted)
    }
    pub fn remove(&self) -> Result<(), ParseError> {
        Err(ParseError::Remove)
    }
}
impl InputParser for BasicInputParser {
    fn config(&mut self) -> &mut AbstractInputParser {
        &mut self.config
    }
    fn is_iterating(&self) -> bool {
        self.iterating
    }
    fn has_next(&mut self) -> Result<bool, ParseError> {
        Self::has_next(self)
    }
    fn readNextLine(&mut self) -> Result<Option<String>, ParseError> {
        loop {
            let line = self.reader.readLine().map_err(|e| {
                ParseError::Read(self.name.clone().unwrap_or_else(|| "null".into()), e)
            })?;
            // Comments do not update the current line. Skipped blank lines do.
            if let Some(previous) = self
                .next_line
                .take()
                .filter(|s| !AbstractInputParser::isComment(s))
            {
                self.current = Some(previous);
                self.current_number = self.next_number;
            }
            if let Some(line) = line {
                self.next_number = self.next_number.wrapping_add(1);
                self.next_line = Some(line.clone());
                return Ok(Some(line));
            }
            if !self.advanceFile() {
                return Ok(None);
            }
        }
    }
    fn getFileName(&self) -> &str {
        self.name.as_deref().unwrap_or("(file name unavailable)")
    }
    fn close(&mut self) {
        self.reader.close();
        self.inputs = Vec::new().into_iter();
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Cursor;
    fn parser(grouped: bool, width: i32, s: &'static str) -> BasicInputParser {
        BasicInputParser::streams_with_count(
            grouped,
            width,
            vec![Box::new(Cursor::new(s.as_bytes()))],
        )
        .unwrap()
    }
    #[test]
    fn failed_lookahead_retains_pending_row() {
        let mut p = parser(true, 1, "a\nb c\nd\n");
        assert!(p.has_next().unwrap());
        assert!(matches!(
            p.next_fields(),
            Err(ParseError::Wide {
                width: 1,
                index: 1,
                ..
            })
        ));
        assert_eq!(p.peek().unwrap()[0].as_deref(), Some("a"));
        assert_eq!(p.next_fields().unwrap()[0].as_deref(), Some("a"));
        assert_eq!(p.getCurrentLine(), Some("b c"));
        assert_eq!(p.next_fields().unwrap()[0].as_deref(), Some("d"));
    }
    #[test]
    fn trailing_empty_and_postincrement() {
        let mut p = parser(false, 1, "a\t\n");
        assert_eq!(p.next_fields().unwrap(), vec![Some("a".into())]);
        let mut p = parser(false, 1, "a\t\t\n");
        assert!(matches!(
            p.has_next(),
            Err(ParseError::Wide { index: 2, .. })
        ));
    }
    #[test]
    fn zero_width_is_reinferred() {
        let mut p = parser(true, 0, "#x\n\n \t \na  b\n");
        assert!(p.next_fields().unwrap().is_empty());
        assert_eq!(p.next_fields().unwrap().len(), 2);
    }
    #[test]
    fn negative_width_is_lazy() {
        let mut p = parser(false, -1, "#x\n\n");
        assert!(!p.has_next().unwrap());
        let mut p = parser(false, -1, "\n");
        p.config.setSkipBlankLines(false);
        assert!(matches!(p.has_next(), Err(ParseError::NegativeWidth(-1))));
    }
}
