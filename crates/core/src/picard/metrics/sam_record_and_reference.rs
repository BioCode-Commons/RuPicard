//! Port of `picard/metrics/SAMRecordAndReference.java` (owner: U-COLLECT).

use ruhtsjdk::htsjdk::samtools::{SAMRecord, reference::ReferenceSequence};
use std::{cell::RefCell, rc::Rc};

/// These aliases keep Java's object identity when a downstream collector holds
/// the input after acceptRecord returns. No bases or alignment fields are copied.
pub type RecordRef = Rc<RefCell<SAMRecord>>;
pub type ReferenceRef = Rc<RefCell<ReferenceSequence>>;

#[derive(Clone)]
pub struct SAMRecordAndReference {
    record: Option<RecordRef>,
    reference: Option<ReferenceRef>,
}
#[allow(non_snake_case)]
impl SAMRecordAndReference {
    pub fn new(record: Option<RecordRef>, reference: Option<ReferenceRef>) -> Self {
        Self { record, reference }
    }
    pub fn getSamRecord(&self) -> Option<RecordRef> {
        self.record.clone()
    }
    pub fn getReferenceSequence(&self) -> Option<ReferenceRef> {
        self.reference.clone()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn getters_keep_nullable_originals() {
        let empty = SAMRecordAndReference::new(None, None);
        assert!(empty.getSamRecord().is_none());
        assert!(empty.getReferenceSequence().is_none());
        let rec = Rc::new(RefCell::new(SAMRecord::new(None)));
        let reference = Rc::new(RefCell::new(ReferenceSequence::new(
            "contig",
            1,
            b"TGCA".to_vec(),
        )));
        let pair = SAMRecordAndReference::new(Some(rec.clone()), Some(reference.clone()));
        let saved = pair.getSamRecord().unwrap();
        assert!(Rc::ptr_eq(&saved, &rec));
        saved.borrow_mut().setReadName(Some("shared"));
        assert_eq!(rec.borrow().tryGetReadName().unwrap(), Some("shared"));
        assert!(Rc::ptr_eq(
            &pair.getReferenceSequence().unwrap(),
            &reference
        ));
    }
}
