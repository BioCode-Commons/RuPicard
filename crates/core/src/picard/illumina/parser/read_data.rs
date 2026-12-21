//! Port of `picard/illumina/parser/ReadData.java` (owner: T33A).

use super::read_type::ReadType;
use std::cell::RefCell;
use std::rc::Rc;

/// Sharing the handle keeps changes through the original byte array visible
/// through the getter, including when bases and qualities alias one array.
pub type SharedBytes = Rc<RefCell<Vec<u8>>>;

#[derive(Debug, Default)]
pub struct ReadData {
    bases: Option<SharedBytes>,
    qualities: Option<SharedBytes>,
    read_type: Option<ReadType>,
}

impl ReadData {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn with_type(read_type: Option<ReadType>) -> Self {
        Self {
            read_type,
            ..Self::default()
        }
    }

    pub fn get_bases(&self) -> Option<SharedBytes> {
        self.bases.clone()
    }

    pub fn set_bases(&mut self, bases: Option<SharedBytes>) {
        self.bases = bases;
    }

    pub fn get_qualities(&self) -> Option<SharedBytes> {
        self.qualities.clone()
    }

    pub fn set_qualities(&mut self, qualities: Option<SharedBytes>) {
        self.qualities = qualities;
    }

    pub fn get_read_type(&self) -> Option<ReadType> {
        self.read_type
    }

    pub fn set_read_type(&mut self, read_type: Option<ReadType>) {
        self.read_type = read_type;
    }
}
