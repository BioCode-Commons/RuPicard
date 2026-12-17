//! Port of `picard/util/TabbedInputParser.java` (owner: U-TEXT).
use super::{
    abstract_input_parser::{Delimiter, ParseError},
    basic_input_parser::BasicInputParser,
};
use rupicard_boundary::{
    channel::{Channel, Fault, Transport},
    wire::JavaString,
};
use std::io::Read;

pub struct TabbedInputParser;
impl TabbedInputParser {
    pub fn streams(
        grouped: bool,
        inputs: Vec<Box<dyn Read>>,
    ) -> Result<BasicInputParser, ParseError> {
        BasicInputParser::streams(Delimiter::Tab, grouped, inputs)
    }
    pub fn files<T: Transport>(
        ch: &mut Channel<T>,
        grouped: bool,
        paths: &[JavaString],
    ) -> Result<BasicInputParser, Fault> {
        BasicInputParser::files(ch, Delimiter::Tab, grouped, paths)
    }
}
