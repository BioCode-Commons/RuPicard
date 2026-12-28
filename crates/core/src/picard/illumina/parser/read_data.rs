//! Port of `picard/illumina/parser/ReadData.java` (owner: T33A).

use super::read_type::ReadType;
use ruhtsjdk::htsjdk::samtools::{SAMRecordBuffer, SAMRecordBufferMut};
/// A fixed-length Java byte array. Clones share edits with records.
/// Finish an edit before reading the changed array through another handle.
#[derive(Debug, Clone)]
pub struct SharedBytes(SAMRecordBuffer);
impl PartialEq for SharedBytes {
    fn eq(&self, other: &Self) -> bool {
        self.borrow() == other.borrow()
    }
}
impl Eq for SharedBytes {}
impl std::borrow::Borrow<[u8]> for SharedBytes {
    fn borrow(&self) -> &[u8] {
        self.0.as_slice()
    }
}
impl SharedBytes {
    pub fn new(v: Vec<u8>) -> Self {
        Self(SAMRecordBuffer::new(v))
    }
    // Keep the ReadData handle API available without importing Borrow
    // at call sites that also use Rc<RefCell<_>>. Borrow<[u8]> is implemented above.
    #[allow(clippy::should_implement_trait)]
    pub fn borrow(&self) -> &[u8] {
        self.0.as_slice()
    }
    pub fn borrow_mut(&mut self) -> SAMRecordBufferMut<'_> {
        self.0.edit()
    }
    pub fn buffer(&self) -> SAMRecordBuffer {
        self.0.clone()
    }
}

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
