//! Convert an alignment file to one or two MAQ binary FASTQ streams per chunk.
#![allow(non_snake_case)]
use super::sam_to_bfq_writer::{SamToBfqWriter, absolute_file};
use crate::helpers::exceptions;
use crate::picard::cmdline::command_line_program::NativeResult;

#[derive(Debug, Clone)]
pub struct BamToBfq {
    pub reference_sequence: Option<String>,
    pub flowcell_barcode: Option<String>,
    pub lane: Option<i32>,
    pub output_file_prefix: Option<String>,
    pub reads_to_align: Option<i32>,
    pub read_chunk_size: Option<i32>,
    pub paired_run: Option<bool>,
    pub run_barcode: Option<String>,
    pub read_name_prefix: Option<String>,
    pub include_non_pf_reads: Option<bool>,
    pub clip_adapters: bool,
    pub bases_to_write: Option<i32>,
}
impl Default for BamToBfq {
    fn default() -> Self {
        Self {
            reference_sequence: None,
            flowcell_barcode: None,
            lane: None,
            output_file_prefix: None,
            reads_to_align: None,
            read_chunk_size: Some(2_000_000),
            paired_run: None,
            run_barcode: None,
            read_name_prefix: None,
            include_non_pf_reads: Some(false),
            clip_adapters: true,
            bases_to_write: None,
        }
    }
}
impl BamToBfq {
    pub fn doWork(&self, input: &str, analysis_dir: &str) -> NativeResult<i32> {
        let mut prefix = absolute_file(analysis_dir)?;
        if !prefix.ends_with('/') {
            prefix.push('/');
        }
        prefix.push_str(self.output_file_prefix.as_deref().unwrap_or("null"));
        prefix.push('.');
        let mut writer=SamToBfqWriter::new(
            input,
            self.reference_sequence.as_deref(),
            &prefix,
            self.reads_to_align,
            self.read_chunk_size,
            self.paired_run.ok_or_else(|| exceptions::error("java.lang.NullPointerException", r#"Cannot invoke "java.lang.Boolean.booleanValue()" because "this.PAIRED_RUN" is null"#))?,
            self.read_name_prefix.as_deref(),
            self.include_non_pf_reads.ok_or_else(|| exceptions::error("java.lang.NullPointerException", r#"Cannot invoke "java.lang.Boolean.booleanValue()" because "this.INCLUDE_NON_PF_READS" is null"#))?,
            self.clip_adapters,
            self.bases_to_write,
        )?;
        writer.writeBfqFiles()?;
        Ok(0)
    }

    pub fn customCommandLineValidation(&mut self) -> NativeResult<Option<Vec<String>>> {
        if self.output_file_prefix.is_none() {
            let lane = self.lane.map(|v| v.to_string());
            self.output_file_prefix = Some(format!(
                "{}.{}",
                self.flowcell_barcode.as_deref().unwrap_or("null"),
                lane.as_deref().unwrap_or("null")
            ));
        }
        if self.read_name_prefix.is_none() {
            self.read_name_prefix = Some(format!(
                "{}:",
                self.run_barcode.as_deref().unwrap_or("null")
            ));
        }
        Ok(None)
    }
}
