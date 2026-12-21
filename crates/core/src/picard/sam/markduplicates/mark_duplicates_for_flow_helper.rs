//! Clipping predicates from picard.sam.markduplicates.MarkDuplicatesForFlowHelper.
use crate::picard::cmdline::command_line_program::NativeResult;
use ruhtsjdk::htsjdk::samtools::SAMRecord;
pub struct MarkDuplicatesForFlowHelper;
#[allow(non_snake_case)]
impl MarkDuplicatesForFlowHelper {
    pub const CLIPPING_TAG_NAME: &str = "tm";
    pub fn isAdapterClipped(r: &SAMRecord) -> NativeResult<bool> {
        Self::clippingTagContainsAny(r, &['A'])
    }
    pub fn isAdapterClippedWithQ(r: &SAMRecord) -> NativeResult<bool> {
        Self::clippingTagContainsAny(r, &['A', 'Q'])
    }
    pub fn isQualityClipped(r: &SAMRecord) -> NativeResult<bool> {
        Self::clippingTagContainsAny(r, &['Q', 'Z'])
    }
    fn clippingTagContainsAny(r: &SAMRecord, chars: &[char]) -> NativeResult<bool> {
        Ok(r.getStringAttribute(Self::CLIPPING_TAG_NAME)?
            .is_some_and(|s| s.contains(chars)))
    }
}
