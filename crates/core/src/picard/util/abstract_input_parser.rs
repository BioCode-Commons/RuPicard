//! Port of `picard/util/AbstractInputParser.java` (owner: U-TEXT).
use crate::picard::picard_exception::{picard_exception_from, throwable, throwable_from};
use rupicard_boundary::{
    channel::{Channel, Fault, Transport},
    wire::JavaString,
};

pub type Fields = Vec<Option<String>>;

#[derive(Clone, Copy)]
pub enum Delimiter {
    Whitespace,
    Csv,
    Tab,
}

pub struct AbstractInputParser {
    pub delimiter: Delimiter,
    pub grouped: bool,
    pub word_count: usize,
    pub skip_blank_lines: bool,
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

    pub fn is_comment(line: &str) -> bool {
        line.starts_with('#')
    }

    fn delimiter(&self, b: u8) -> bool {
        match self.delimiter {
            Delimiter::Whitespace => matches!(b, b' ' | b'\t'),
            Delimiter::Tab => b == b'\t',
            Delimiter::Csv => b == b',',
        }
    }

    pub fn calculate_word_count(&self, line: &str) -> usize {
        let mut delimiter = true;
        let mut count = 0;
        for b in line.bytes() {
            let next = self.delimiter(b);
            if delimiter && (!next || !self.grouped) {
                count += 1;
            }
            delimiter = next;
        }
        count + usize::from(delimiter && !self.grouped)
    }

    /// The final empty field counts towards the inferred width but never
    /// causes an assignment. At a delimiter Picard increments even on failure.
    pub fn parse_line(&mut self, line: &str, file: &str) -> Result<Fields, ParseError> {
        if self.word_count == 0 {
            self.word_count = self.calculate_word_count(line);
        }
        let mut out = Vec::with_capacity(self.word_count);
        let mut start = 0;
        for (i, byte) in line
            .bytes()
            .enumerate()
            .chain(std::iter::once((line.len(), 0)))
        {
            let end = i == line.len();
            if !end && !self.delimiter(byte) {
                continue;
            }
            if start != i || (!self.grouped && !end) {
                if out.len() == self.word_count {
                    return Err(ParseError::Wide {
                        file: file.into(),
                        line: line.into(),
                        width: out.len(),
                        index: out.len() + usize::from(!end),
                    });
                }
                out.push((i != start).then(|| line[start..i].to_owned()));
            }
            start = i + 1;
        }
        out.resize(self.word_count, None);
        Ok(out)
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
    Read(String, std::io::Error),
}

impl ParseError {
    pub fn raise<T: Transport>(self, ch: &mut Channel<T>) -> Fault {
        let (class, message) = match self {
            Self::EmptyInputs => (
                "java.lang.IllegalArgumentException",
                "At least one input must be specified.",
            ),
            Self::AlreadyIterating => (
                "java.lang.IllegalStateException",
                "iterator() method can only be called once, before thefirst call to hasNext()",
            ),
            Self::Exhausted => {
                return throwable(ch, "java.util.NoSuchElementException", None, None);
            }
            Self::Remove => (
                "java.lang.UnsupportedOperationException",
                "Remove() not supported.",
            ),
            Self::Wide {
                file,
                line,
                width,
                index,
            } => {
                let message = format!(
                    "Unexpected number of elements found when parsing file {file}: {index}.  Expected a maximum of {width} elements per line:{line}"
                );
                let cause = format!("Index {width} out of bounds for length {width}");
                return match throwable(
                    ch,
                    "java.lang.ArrayIndexOutOfBoundsException",
                    Some(&JavaString::of(&cause)),
                    None,
                ) {
                    Fault::Thrown(t) => picard_exception_from(ch, &JavaString::of(&message), &t),
                    f => f,
                };
            }
            Self::Read(file, error) => {
                let io = throwable(
                    ch,
                    "java.io.IOException",
                    Some(&JavaString::of(&error.to_string())),
                    None,
                );
                let Fault::Thrown(t) = io else { return io };
                return match throwable_from(ch, "htsjdk.samtools.util.RuntimeIOException", &t) {
                    Fault::Thrown(t) => picard_exception_from(
                        ch,
                        &JavaString::of(&format!("Error reading from file {file}")),
                        &t,
                    ),
                    f => f,
                };
            }
        };
        throwable(ch, class, Some(&JavaString::of(message)), None)
    }
}
