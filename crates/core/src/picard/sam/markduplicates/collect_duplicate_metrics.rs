//! Duplicate metrics from a previously marked file, read in one pass.
use super::util::{
    abstract_mark_duplicates_command_line_program::{
        AbstractMarkDuplicatesCommandLineProgram as Shared, DuplicationMetricsFile,
    },
    library_id_generator::LibraryIdGenerator,
};
use crate::picard::{
    analysis::single_pass_sam_program::{SinglePassCollector, SinglePassSamProgram},
    cmdline::{
        argumentcollections::empty_output_argument_collection::EmptyOutputArgumentCollection,
        command_line_program::NativeResult,
    },
};
use ruhtsjdk::htsjdk::samtools::{
    SAMFileHeader, SAMRecord, metrics::MetricsFile, reference::ReferenceSequence,
};

pub struct CollectDuplicateMetrics<'a> {
    pub path: &'a str,
    pub file: DuplicationMetricsFile,
    header: SAMFileHeader,
    libraries: Option<LibraryIdGenerator>,
    private_scan: bool,
    common_library: Option<String>,
}
#[allow(non_snake_case)]
impl<'a> CollectDuplicateMetrics<'a> {
    pub fn new(path: &'a str, headers: &MetricsFile<i32>) -> Self {
        let mut file = DuplicationMetricsFile::new();
        for h in headers.getHeaders() {
            file.addHeader(h.clone());
        }
        Self {
            path,
            file,
            header: SAMFileHeader::new(),
            libraries: None,
            private_scan: false,
            common_library: None,
        }
    }
    /// The standalone command consumes the reader and never shares a record
    /// with another collector. Public acceptRead calls keep normal getters.
    #[doc(hidden)]
    pub fn run_standalone(mut self, scan: &SinglePassSamProgram<'_>) -> NativeResult<()> {
        self.private_scan = matches!(scan.io.policy.as_str(), "STRICT" | "SILENT")
            && scan.io.reference.is_none()
            && scan.stop_after <= 0
            && scan.input.ends_with(".bam")
            && !scan.input.contains("://")
            && std::path::Path::new(scan.input).is_file();
        scan.doWork(&mut self).map_err(|err| {
            // Errors raised when creating the iterator or decoding a lazy
            // attribute otherwise lose the exception class at the CLI.
            use ruhtsjdk::htsjdk::samtools::{SAMRecordError, SamReaderError};
            if err.is::<SamReaderError>() || err.is::<SAMRecordError>() {
                super::simple_mark_duplicates_with_mate_cigar::with_exception_class(
                    err,
                    scan.io.reference.as_deref(),
                )
            } else {
                err
            }
        })
    }
    pub fn getOutputArgumentCollection(&self) -> EmptyOutputArgumentCollection {
        EmptyOutputArgumentCollection
    }
    pub fn requiresReference(&self) -> bool {
        false
    }
}
#[allow(non_snake_case)]
impl SinglePassCollector for CollectDuplicateMetrics<'_> {
    fn accepts_group_scan(&self) -> bool {
        self.private_scan
    }
    fn usesNoRefReads(&self) -> bool {
        true
    }
    fn setup(&mut self, header: &SAMFileHeader, input: &str) -> NativeResult<()> {
        crate::picard::cmdline::command_line_program::check_output_alias(&[input], self.path)?;
        self.libraries = Some(LibraryIdGenerator::new(header));
        if self.private_scan {
            let mut names = header
                .getReadGroups()
                .iter()
                .map(LibraryIdGenerator::getReadGroupLibraryName);
            self.common_library = names
                .next()
                .filter(|first| names.all(|name| name == *first))
                .map(str::to_owned);
        }
        self.header
            .setReadGroups(header.getReadGroups().iter().cloned());
        Ok(())
    }
    fn acceptRead(
        &mut self,
        r: &SAMRecord,
        _reference: Option<&ReferenceSequence>,
    ) -> NativeResult<()> {
        let libs = self.libraries.as_mut().ok_or("Missing library generator")?;
        let library = if self.private_scan {
            // STRICT has already checked that a present group exists in
            // this exact header. An absent group always uses Unknown Library.
            match r.checked_group_present() {
                Some(true) => self.common_library.as_deref(),
                Some(false) => Some(LibraryIdGenerator::library_for_group(&self.header, None)),
                None => r
                    .pending_bam_ascii_tags([i16::from_le_bytes(*b"RG")])
                    .and_then(|[rg]| std::str::from_utf8(rg).ok())
                    .map(|id| LibraryIdGenerator::library_for_group(&self.header, Some(id))),
            }
        } else {
            None
        };
        let mut m = if let Some(name) = library {
            let mut counters = libs.row(name, false);
            counters.addReadToLibraryMetrics(r)?;
            counters
        } else {
            Shared::addReadToLibraryMetrics(r, &self.header, libs, false)?
        };
        if r.getDuplicateReadFlag() {
            m.addDuplicateReadToMetrics(r)?;
        }
        Ok(())
    }
    fn finish(&mut self) -> NativeResult<()> {
        // The empty standard output argument delays opening METRICS_FILE until after the scan.
        Shared::finalizeAndWriteMetrics(
            self.libraries.as_mut().ok_or("Missing library generator")?,
            &mut self.file,
            self.path,
        )
    }
}
