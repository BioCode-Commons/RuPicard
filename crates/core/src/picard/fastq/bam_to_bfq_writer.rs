//! Compatibility name for the two deprecated BamToBfqWriter constructors.
use super::sam_to_bfq_writer::SamToBfqWriter;
use crate::picard::cmdline::command_line_program::NativeResult;
use std::ops::{Deref, DerefMut};

pub struct BamToBfqWriter(SamToBfqWriter);

impl BamToBfqWriter {
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        bam_file: &str,
        reference_sequence: Option<&str>,
        output_prefix: &str,
        total: Option<i32>,
        chunk: Option<i32>,
        paired_reads: bool,
        name_prefix: Option<&str>,
        include_non_pf_reads: bool,
        clip_adapters: bool,
        bases_to_write: Option<i32>,
    ) -> NativeResult<Self> {
        SamToBfqWriter::new(
            bam_file,
            reference_sequence,
            output_prefix,
            total,
            chunk,
            paired_reads,
            name_prefix,
            include_non_pf_reads,
            clip_adapters,
            bases_to_write,
        )
        .map(Self)
    }
    pub fn simple(
        bam_file: &str,
        output_prefix: &str,
        paired_reads: bool,
        name_prefix: Option<&str>,
        include_non_pf_reads: bool,
    ) -> NativeResult<Self> {
        SamToBfqWriter::simple(
            bam_file,
            output_prefix,
            paired_reads,
            name_prefix,
            include_non_pf_reads,
        )
        .map(Self)
    }
}
impl Deref for BamToBfqWriter {
    type Target = SamToBfqWriter;
    fn deref(&self) -> &Self::Target {
        &self.0
    }
}
impl DerefMut for BamToBfqWriter {
    fn deref_mut(&mut self) -> &mut Self::Target {
        &mut self.0
    }
}
