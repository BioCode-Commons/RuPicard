//! Port of `picard/illumina/parser/BclData.java` (owner: T33A).

use super::{
    illumina_data::{BaseData, IlluminaData, QualityData},
    read_data::ReadData,
};

/// The decoded calls of one cluster, one entry per output read.
#[derive(Clone, Debug)]
pub struct BclData {
    pub reads: Vec<ReadData>,
}

impl BclData {
    /// Zero-filled arrays of the given lengths.
    pub fn new(output_lengths: &[i32]) -> Self {
        let read = |&length: &i32| {
            let mut read = ReadData::new();
            read.set_bases(Some(vec![0; length as usize]));
            read.set_qualities(Some(vec![0; length as usize]));
            read
        };
        Self {
            reads: output_lengths.iter().map(read).collect(),
        }
    }
}

impl IlluminaData for BclData {}

impl BaseData for BclData {
    fn get_bases(&mut self, read: usize) -> Option<Vec<u8>> {
        self.reads.get_mut(read)?.take_bases()
    }
}

impl QualityData for BclData {
    fn get_qualities(&mut self, read: usize) -> Option<Vec<u8>> {
        self.reads.get_mut(read)?.take_qualities()
    }
}
