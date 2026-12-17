//! Port of `picard/util/TabbedTextFileWithHeaderParser.java` (owner: U-TEXT).
use super::{
    abstract_input_parser::Fields, basic_input_parser::BasicInputParser,
    delimited_text_file_with_header_iterator::DelimitedTextFileWithHeaderIterator as Rows,
    tabbed_input_parser::TabbedInputParser,
};
use crate::picard::picard_exception::throwable;
use rupicard_boundary::{
    channel::{Channel, Fault, Transport},
    wire::JavaString,
};

pub struct TabbedTextFileWithHeaderParser {
    rows: Rows,
    active: bool,
}
impl TabbedTextFileWithHeaderParser {
    pub fn new<T: Transport>(ch: &mut Channel<T>, parser: BasicInputParser) -> Result<Self, Fault> {
        Ok(Self {
            rows: Rows::new(ch, parser)?,
            active: false,
        })
    }
    pub fn file<T: Transport>(
        ch: &mut Channel<T>,
        file: &JavaString,
        headers: Option<Fields>,
    ) -> Result<Self, Fault> {
        let parser = TabbedInputParser::files(ch, false, std::slice::from_ref(file))?;
        let name = file.to_string_lossy();
        let rows = Rows::with_headers(ch, parser, headers.map(|labels| (name.as_str(), labels)))?;
        Ok(Self {
            rows,
            active: false,
        })
    }
    pub fn header(&self) -> &Rows {
        &self.rows
    }
    pub fn iterator<T: Transport>(&mut self, ch: &mut Channel<T>) -> Result<&mut Rows, Fault> {
        if self.active {
            return Err(throwable(
                ch,
                "java.util.ConcurrentModificationException",
                Some(&JavaString::of("Only one iterator allowed at a time.")),
                None,
            ));
        }
        self.active = true;
        Ok(&mut self.rows)
    }
    pub fn close_iterator(&mut self) {
        self.active = false;
    }
    pub fn close(&mut self) {
        self.rows.close()
    }
}
