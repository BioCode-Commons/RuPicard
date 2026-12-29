//! Port of `picard/illumina/parser/ReadData.java` (owner: T33A).

use super::read_type::ReadType;

/// The calls of one read of a cluster. Unlike Java's arrays, the bytes are
/// owned: a record moves from the parser to the output without sharing.
#[derive(Clone, Debug, Default)]
pub struct ReadData {
    bases: Option<Vec<u8>>,
    qualities: Option<Vec<u8>>,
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

    pub fn get_bases(&self) -> Option<&[u8]> {
        self.bases.as_deref()
    }

    pub fn set_bases(&mut self, bases: Option<Vec<u8>>) {
        self.bases = bases;
    }

    pub fn take_bases(&mut self) -> Option<Vec<u8>> {
        self.bases.take()
    }

    pub fn get_qualities(&self) -> Option<&[u8]> {
        self.qualities.as_deref()
    }

    /// FASTQ trimming and quality conversion edit the owned arrays in place.
    pub(in super::super) fn arrays_mut(&mut self) -> (Option<&mut Vec<u8>>, Option<&mut Vec<u8>>) {
        (self.bases.as_mut(), self.qualities.as_mut())
    }

    pub fn set_qualities(&mut self, qualities: Option<Vec<u8>>) {
        self.qualities = qualities;
    }

    pub fn take_qualities(&mut self) -> Option<Vec<u8>> {
        self.qualities.take()
    }

    pub fn get_read_type(&self) -> Option<ReadType> {
        self.read_type
    }

    pub fn set_read_type(&mut self, read_type: Option<ReadType>) {
        self.read_type = read_type;
    }
}
