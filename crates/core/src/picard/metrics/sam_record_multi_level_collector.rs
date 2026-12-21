//! Port of `picard/metrics/SAMRecordMultiLevelCollector.java` (owner: U-COLLECT).

use super::sam_record_and_reference::{RecordRef, ReferenceRef};

/// Record-only argument adapter for a MultiLevelCollector factory.
pub struct SAMRecordMultiLevelCollector;

#[allow(non_snake_case)]
impl SAMRecordMultiLevelCollector {
    pub fn makeArg(
        record: Option<RecordRef>,
        _reference: Option<ReferenceRef>,
    ) -> Option<RecordRef> {
        record
    }
}
