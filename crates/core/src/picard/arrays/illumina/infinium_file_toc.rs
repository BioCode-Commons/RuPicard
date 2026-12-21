//! Port of picard.arrays.illumina.InfiniumFileTOC.
#![allow(non_snake_case)]

#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
pub struct InfiniumFileTOC {
    table_of_contents_id: i16,
    offset: i32,
}

impl InfiniumFileTOC {
    pub fn getTableOfContentsId(&self) -> i16 {
        self.table_of_contents_id
    }

    pub fn setTableOfContentsId(&mut self, id: i16) {
        self.table_of_contents_id = id;
    }

    pub fn getOffset(&self) -> i32 {
        self.offset
    }

    pub fn setOffset(&mut self, offset: i32) {
        self.offset = offset;
    }
}
