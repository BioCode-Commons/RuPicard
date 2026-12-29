//! Duplicate metrics from a previously marked file, read in one pass.
use super::util::{
    abstract_mark_duplicates_command_line_program::{
        AbstractMarkDuplicatesCommandLineProgram as Shared, DuplicationMetricsFile,
    },
    library_id_generator::LibraryIdGenerator,
};
use crate::picard::{
    analysis::single_pass_sam_program::SinglePassCollector,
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
        }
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
    fn usesNoRefReads(&self) -> bool {
        true
    }
    fn setup(&mut self, header: &SAMFileHeader, input: &str) -> NativeResult<()> {
        crate::picard::cmdline::command_line_program::check_output_alias(&[input], self.path)?;
        self.libraries = Some(LibraryIdGenerator::new(header));
        self.header
            .setReadGroups(header.getReadGroups().iter().cloned());
        Ok(())
    }
    fn acceptRead(
        &mut self,
        r: &SAMRecord,
        _reference: Option<&ReferenceSequence>,
    ) -> NativeResult<()> {
        let mut m = Shared::addReadToLibraryMetrics(
            r,
            &self.header,
            self.libraries.as_mut().ok_or("Missing library generator")?,
            false,
        )?;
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
