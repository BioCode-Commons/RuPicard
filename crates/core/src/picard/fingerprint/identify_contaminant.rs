//! Port of picard/fingerprint/IdentifyContaminant.java.
#![allow(non_snake_case)]
use super::extract_fingerprint::ExtractFingerprint;
use crate::picard::cmdline::command_line_program::NativeResult;
use ruhtsjdk::htsjdk::samtools::ValidationStringency;
use std::path::PathBuf;

pub struct IdentifyContaminant<'a> {
    pub input: &'a str,
    pub output: &'a str,
    pub haplotype_map: &'a str,
    pub contamination: f64,
    pub sample_alias: Option<&'a str>,
    pub locus_max_reads: i32,
    pub extract_contaminated: bool,
    pub test_input_readability: bool,
    pub validation_stringency: ValidationStringency,
    pub verbosity: &'a str,
    pub reference_file: &'a dyn Fn() -> NativeResult<Option<PathBuf>>,
}
impl IdentifyContaminant<'_> {
    pub fn requiresReference(&self) -> bool {
        true
    }

    pub fn doWork(&self) -> NativeResult<i32> {
        let mut extract = ExtractFingerprint {
            input: self.input,
            output: self.output,
            extract_contamination: !self.extract_contaminated,
            haplotype_map: self.haplotype_map,
            contamination: self.contamination,
            locus_max_reads: self.locus_max_reads,
            sample_alias: self.sample_alias,
            validation_stringency: self.validation_stringency,
            verbosity: self.verbosity,
            test_input_readability: self.test_input_readability,
            reference_file: self.reference_file,
            reader_has_reference: false,
            extract_non_representatives_too: false,
        };
        extract.doWork()?;
        Ok(0)
    }
}
