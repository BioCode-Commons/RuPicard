//! Port of picard/fingerprint/ExtractFingerprint.java.
#![allow(non_snake_case)]
use super::{fingerprint_checker::FingerprintChecker, fingerprint_utils::FingerprintUtils};
use crate::helpers::{exceptions, lifecycle, uncaught};
use crate::picard::cmdline::command_line_program::{NativeResult, any_path, native_double_text};
use ruhtsjdk::htsjdk::samtools::{ValidationStringency, util::IOUtil};
use std::{
    path::{Path, PathBuf},
    sync::Arc,
};

pub struct ExtractFingerprint<'a> {
    pub input: &'a str,
    pub output: &'a str,
    pub haplotype_map: &'a str,
    pub contamination: f64,
    pub sample_alias: Option<&'a str>,
    pub locus_max_reads: i32,
    pub extract_contamination: bool,
    pub test_input_readability: bool,
    pub extract_non_representatives_too: bool,
    pub validation_stringency: ValidationStringency,
    pub verbosity: &'a str,
    /// `referenceSequence.getReferenceFile()`. It can write a warning.
    pub reference_file: &'a dyn Fn() -> NativeResult<Option<PathBuf>>,
    /// CommandLineProgram populates REFERENCE_SEQUENCE only after parsing.
    /// A direct call from IdentifyContaminant bypasses that step.
    pub reader_has_reference: bool,
}
impl ExtractFingerprint<'_> {
    pub fn requiresReference(&self) -> bool {
        true
    }

    pub fn doWork(&mut self) -> NativeResult<i32> {
        let input_path = any_path(self.input)?;
        if self.test_input_readability {
            IOUtil::assertFileIsReadable(&input_path)?;
        }
        IOUtil::assertFileIsReadable(self.haplotype_map)?;
        IOUtil::assertFileIsWritable(self.output)?;
        let reference = (self.reference_file)()?.ok_or_else(|| {
            exceptions::error(
                "java.lang.IllegalArgumentException",
                "Cannot check readability of null file.",
            )
        })?;
        IOUtil::assertFileIsReadable(&reference)?;
        let mut checker = FingerprintChecker::from_file(Some(Path::new(self.haplotype_map)))?;
        if !self.extract_contamination {
            self.contamination = 1.0 - self.contamination;
        }
        checker.setLocusMaxReads(self.locus_max_reads);
        checker.setReferenceFasta(self.reader_has_reference.then_some(reference.as_path()));
        checker.setValidationStringency(self.validation_stringency);
        if let Some(alias) = self.sample_alias {
            checker.setDefaultSampleID(Some(Arc::new(alias.into())));
        }
        let map = checker.identifyContaminant(&input_path, self.contamination)?;
        if map.len() != 1 {
            lifecycle::log("ExtractFingerprint")
                .errorLazy(|| format!("Expected exactly 1 fingerprint, found {}", map.len()));
            return Err(exceptions::error(
                "java.lang.IllegalArgumentException",
                format!(
                    "Expected exactly 1 fingerprint in Input file, found {}",
                    map.len()
                ),
            )
            .into());
        }
        // The checker initializes the fingerprint and its ID from the same
        // read-group sample. Its SAMPLE merge keeps that key on the value.
        let fingerprint = map.values().next().expect("single entry");
        let fp_sample = fingerprint.getSample().map(|s| s.to_string_lossy());
        let sample = self.getSampleToUse(fp_sample.as_deref());
        let source = format!(
            "PLs derived from {} using an assumed contamination of {}",
            self.input,
            native_double_text(self.contamination)
        );
        // Picard catches only failures of the write call, preserving partial
        // output and returning success even when the writer fails.
        if let Err(err) = FingerprintUtils::writeFingerPrint(
            fingerprint,
            Path::new(self.output),
            &reference,
            &sample,
            &source,
            !self.extract_non_representatives_too,
        ) {
            if exceptions::is_instance(&*err, "java.lang.Error") {
                return Err(err);
            }
            lifecycle::log("ExtractFingerprint")
                .errorWithThrowable(&uncaught::describe(err.as_ref()), [""]);
        }
        Ok(0)
    }

    fn getSampleToUse(&self, fp_sample: Option<&str>) -> String {
        match self.sample_alias {
            Some(alias) => alias.to_owned(),
            None => format!(
                "{}{}",
                fp_sample.unwrap_or("null"),
                if self.extract_contamination {
                    "-contaminant"
                } else {
                    ""
                }
            ),
        }
    }
}
