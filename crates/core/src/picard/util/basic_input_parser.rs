//! Port of `picard/util/BasicInputParser.java` (owner: U-TEXT).
use super::abstract_input_parser::{AbstractInputParser, Delimiter, Fields, ParseError};
use ruhtsjdk::htsjdk::samtools::util::{BufferedLineReader, IOUtil};
use rupicard_boundary::{
    channel::{Channel, Fault, Transport},
    wire::JavaString,
};
use rupicard_spi::{bytes, runtime};
use std::io::Read;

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
    pub fn streams(
        delimiter: Delimiter,
        grouped: bool,
        inputs: Vec<Box<dyn Read>>,
    ) -> Result<Self, ParseError> {
        Self::new(
            delimiter,
            grouped,
            inputs.into_iter().map(|r| (None, r)).collect(),
        )
    }
    pub fn files<T: Transport>(
        ch: &mut Channel<T>,
        delimiter: Delimiter,
        grouped: bool,
        paths: &[JavaString],
    ) -> Result<Self, Fault> {
        let mut inputs = Vec::new();
        for path in paths {
            let input = IOUtil::openFileForReading(path.to_string_lossy())
                .map_err(|_| bytes::failed_io_util_open(ch, path, false))?;
            inputs.push((
                Some(runtime::file_absolute_path(ch, path)?.to_string_lossy()),
                input,
            ));
        }
        Self::new(delimiter, grouped, inputs).map_err(|e| e.raise(ch))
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
    pub fn file_name(&self) -> &str {
        self.name.as_deref().unwrap_or("(file name unavailable)")
    }
    pub fn current_line(&self) -> Option<&str> {
        self.current.as_deref()
    }
    pub fn current_line_number(&self) -> i32 {
        self.current_number
    }
    pub fn begin(&mut self) -> Result<(), ParseError> {
        if self.iterating {
            return Err(ParseError::AlreadyIterating);
        }
        self.has_next().map(|_| ())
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
        let next = self.advance()?;
        std::mem::replace(&mut self.pending, next).ok_or(ParseError::Exhausted)
    }
    fn advance(&mut self) -> Result<Option<Fields>, ParseError> {
        loop {
            let line = self.reader.readLine().map_err(|e| {
                ParseError::Read(self.name.clone().unwrap_or_else(|| "null".into()), e)
            })?;
            if let Some(previous) = self
                .next_line
                .take()
                .filter(|s| !AbstractInputParser::is_comment(s))
            {
                self.current = Some(previous);
                self.current_number = self.next_number;
            }
            let Some(line) = line else {
                let Some((name, input)) = self.inputs.next() else {
                    return Ok(None);
                };
                self.name = name;
                self.next_number = 0;
                self.reader = BufferedLineReader::new(input);
                continue;
            };
            self.next_number = self.next_number.wrapping_add(1);
            let skip = (self.config.skip_blank_lines && line.is_empty())
                || AbstractInputParser::is_comment(&line);
            self.next_line = Some(line);
            if !skip {
                return self
                    .config
                    .parse_line(
                        self.next_line.as_deref().unwrap(),
                        self.name.as_deref().unwrap_or("(file name unavailable)"),
                    )
                    .map(Some);
            }
        }
    }
    pub fn remove(&self) -> Result<(), ParseError> {
        Err(ParseError::Remove)
    }
    pub fn close(&mut self) {
        self.reader.close();
        self.inputs = Vec::new().into_iter();
    }
}
