//! Port of `picard/sam/markduplicates/util/SamRecordWithOrdinalAndSetDuplicateReadFlag.java` (owner: T17).

use crate::helpers::exceptions;
use ruhtsjdk::htsjdk::samtools::SAMRecord;
use rupicard_jdk::java::lang::{j_str::JStr, throwable::JResult};
use std::{cell::RefCell, rc::Rc};

/// The caller and the result handler must observe mutations of the same record.
pub struct SamRecordWithOrdinalAndSetDuplicateReadFlag {
    record: Option<Rc<RefCell<SAMRecord>>>,
    ordinal: i64,
}
impl Default for SamRecordWithOrdinalAndSetDuplicateReadFlag {
    fn default() -> Self {
        Self::new()
    }
}
#[allow(non_snake_case)]
impl SamRecordWithOrdinalAndSetDuplicateReadFlag {
    pub fn new() -> Self {
        Self::with_record(None, -1)
    }
    pub fn with_record(record: Option<Rc<RefCell<SAMRecord>>>, ordinal: i64) -> Self {
        Self { record, ordinal }
    }
    pub fn getRecord(&self) -> Option<Rc<RefCell<SAMRecord>>> {
        self.record.clone()
    }
    pub fn setRecord(&mut self, record: Option<Rc<RefCell<SAMRecord>>>) {
        self.record = record;
    }
    pub fn getRecordOrdinal(&self) -> i64 {
        self.ordinal
    }
    pub fn setResultState(&self, state: bool) -> JResult<()> {
        let record=self.getRecord().ok_or_else(||exceptions::error("java.lang.NullPointerException", JStr::from(r#"Cannot invoke "htsjdk.samtools.SAMRecord.setDuplicateReadFlag(boolean)" because the return value of "picard.sam.markduplicates.util.SamRecordWithOrdinalAndSetDuplicateReadFlag.getRecord()" is null"#)))?;
        record.borrow_mut().setDuplicateReadFlag(state);
        Ok(())
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn missing_record_retains_the_ordinal() {
        assert_eq!(
            SamRecordWithOrdinalAndSetDuplicateReadFlag::new().getRecordOrdinal(),
            -1
        );
        let a = SamRecordWithOrdinalAndSetDuplicateReadFlag::with_record(None, i64::MIN);
        assert_eq!(
            a.setResultState(true).unwrap_err().class,
            "java.lang.NullPointerException"
        );
        assert_eq!(a.getRecordOrdinal(), i64::MIN);
    }
    #[test]
    fn toggling_changes_only_the_shared_records_duplicate_bit() {
        let r = Rc::new(RefCell::new(SAMRecord::new(None)));
        r.borrow_mut().setFlags(0x205);
        let mut a = SamRecordWithOrdinalAndSetDuplicateReadFlag::with_record(Some(r.clone()), 7);
        assert!(Rc::ptr_eq(&a.getRecord().unwrap(), &r));
        a.setResultState(true).unwrap();
        assert_eq!(r.borrow().getFlags(), 0x605);
        a.setResultState(false).unwrap();
        assert_eq!(r.borrow().getFlags(), 0x205);
        a.setRecord(None);
        assert!(a.setResultState(true).is_err());
        assert_eq!(r.borrow().getFlags(), 0x205);
    }
}
