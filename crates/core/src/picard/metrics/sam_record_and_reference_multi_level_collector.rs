//! Port of `picard/metrics/SAMRecordAndReferenceMultiLevelCollector.java` (owner: U-COLLECT).

use super::sam_record_and_reference::{RecordRef, ReferenceRef, SAMRecordAndReference};

/// Creates one wrapper per input. All active distributors receive that wrapper.
pub struct SAMRecordAndReferenceMultiLevelCollector;

#[allow(non_snake_case)]
impl SAMRecordAndReferenceMultiLevelCollector {
    pub fn makeArg(
        record: Option<RecordRef>,
        reference: Option<ReferenceRef>,
    ) -> SAMRecordAndReference {
        SAMRecordAndReference::new(record, reference)
    }
}
