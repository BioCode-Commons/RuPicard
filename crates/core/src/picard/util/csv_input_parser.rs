//! Native implementation of picard.util.CsvInputParser.
#![allow(non_snake_case)]
use super::{
    abstract_input_parser::{Delimiter, ParseError},
    basic_input_parser::BasicInputParser,
};
use std::io::Read;
pub struct CsvInputParser;
impl CsvInputParser {
    pub fn streams(
        grouped: bool,
        inputs: Vec<Box<dyn Read>>,
    ) -> Result<BasicInputParser, ParseError> {
        BasicInputParser::streams_with_delimiter(Delimiter::Csv, grouped, inputs)
    }
    pub fn files(grouped: bool, paths: &[String]) -> Result<BasicInputParser, ParseError> {
        BasicInputParser::files_with_delimiter(Delimiter::Csv, grouped, paths)
    }
    pub fn isDelimiter(b: u8) -> bool {
        b == b','
    }
}
