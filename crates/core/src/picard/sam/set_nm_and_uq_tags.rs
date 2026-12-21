//! Deprecated Picard subclass with the same behavior as SetNmMdAndUqTags.
use super::set_nm_md_and_uq_tags::SetNmMdAndUqTags;
use crate::{
    helpers::hts_records::AlignmentIo, picard::cmdline::command_line_program::NativeResult,
};
#[derive(Default)]
pub struct SetNmAndUqTags;
impl SetNmAndUqTags {
    // The command annotation uses this summary plus the parent class's
    // details. Its own USAGE_DETAILS field has different text.
    pub const USAGE_SUMMARY: &str = "DEPRECATED: Use SetNmMdAndUqTags instead.";
    pub const USAGE_DETAILS: &str = "DEPRECATED: Use SetNmMdAndUqTags instead.  This tool takes in a SAM or BAM file (sorted by coordinate) and calculates the NM, MD, and UQ tags by comparing with the reference.<br />This may be needed when MergeBamAlignment was run with SORT_ORDER different from 'coordinate' and thus could not fix\nthese tags then.<br /><p><h4>Usage example:</h4><pre>java -jar picard.jar SetNmAndUqTags \\<br />      I=sorted.bam \\<br />      O=fixed.bam \\<br /></pre>";

    #[allow(non_snake_case)]
    pub fn doWork(
        input: &str,
        output: &str,
        io: &AlignmentIo,
        bisulfite: bool,
        only_uq: bool,
    ) -> NativeResult<()> {
        SetNmMdAndUqTags::doWork(input, output, io, bisulfite, only_uq)
    }
}
