//! Deprecated Picard subclass with the same behavior as SetNmMdAndUqTags.
use super::set_nm_md_and_uq_tags::SetNmMdAndUqTags;
use crate::{
    helpers::hts_records::AlignmentIo, picard::cmdline::command_line_program::NativeResult,
};
#[derive(Default)]
pub struct SetNmAndUqTags;
impl SetNmAndUqTags {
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
