//! Port of `picard/analysis/SinglePassSamProgram.java` (owner: U-COLLECT).
//!
//! Native collectors share one pass over an alignment stream.

use ruhtsjdk::htsjdk::samtools::{
    PairOrientation, SAMRecord, SAMRecordError, SamReader, SortOrder,
};

/// One input record with a lazy, read-only tag cache shared across collectors.
#[doc(hidden)]
pub struct MetricsRead<'a> {
    pub(super) record: &'a SAMRecord,
    tags: std::cell::OnceCell<Option<PendingMetrics<'a>>>,
    fresh: std::cell::Cell<bool>,
    scratch: std::cell::Cell<Option<&'a mut Vec<[u8; 2]>>>,
}

impl<'a> MetricsRead<'a> {
    pub(super) fn new(record: &'a SAMRecord) -> Self {
        Self {
            record,
            tags: std::cell::OnceCell::new(),
            fresh: std::cell::Cell::new(false),
            scratch: std::cell::Cell::new(None),
        }
    }

    // Only the single-pass reader owns the unexposed input. A public
    // caller may already have edited the shared sequence buffers.
    fn from_reader(record: &'a SAMRecord, scratch: &'a mut Vec<[u8; 2]>) -> Self {
        Self {
            fresh: std::cell::Cell::new(true),
            scratch: std::cell::Cell::new(Some(scratch)),
            ..Self::new(record)
        }
    }

    pub(super) fn tags(&self) -> Option<PendingMetrics<'a>> {
        self.pending(false)
    }

    pub(super) fn tags_with_bases(&self) -> Option<PendingMetrics<'a>> {
        self.pending(true)
    }

    fn pending(&self, with_bases: bool) -> Option<PendingMetrics<'a>> {
        let mut tags = (*self.tags.get_or_init(|| {
            let scratch = if with_bases && self.fresh.get() {
                self.scratch.take()
            } else {
                None
            };
            PendingMetrics::inspect(self.record, scratch)
        }))?;
        if !self.fresh.get() {
            tags.qualities = None;
            tags.bases = None;
        }
        Some(tags)
    }
}

// A borrowed view for the common, fully checked BAM scalar list. Reuse
// the HTSJDK check for a positive MC:Z:<n>M, a string RG if present,
// distinct tags, no CG, no validation callback and SILENT stringency.
// The checked accessors handle every other case (including OQ, SA and XN).
#[derive(Clone, Copy)]
pub(super) struct PendingMetrics<'a> {
    pub(super) qualities: Option<&'a [u8]>,
    pub(super) bases: Option<&'a [u8]>,
    mate_length: i32,
    pub(super) mate_quality: Option<i32>,
}

impl<'a> PendingMetrics<'a> {
    fn inspect(record: &'a SAMRecord, scratch: Option<&'a mut Vec<[u8; 2]>>) -> Option<Self> {
        let (mate_length, mate_quality) = record.pending_mate_metrics()?;
        let raw = record.getVariableBinaryRepresentation()?;
        let n = usize::try_from(record.getAttributesBinarySize()).ok()?;
        let prefix = raw.get(..raw.len().checked_sub(n)?)?;
        // BAM stores one byte per quality immediately before the tags.
        // A leading 0xff denotes the same empty array as SAMRecord.
        let length = usize::try_from(record.getReadLength()).ok()?;
        let values = prefix.get(prefix.len().checked_sub(length)?..)?;
        let qualities = if values.first() == Some(&0xff) {
            &[]
        } else {
            values
        };
        // Expand the two nibbles per byte into the walker's reusable buffer.
        // Other collectors and publicly supplied records use SAMRecord.
        let bases = if let Some(output) = scratch
            && !record.getReadUnmappedFlag()
            && record.getMappingQuality() != 0
        {
            let end = prefix.len().checked_sub(length)?;
            let packed = prefix.get(end.checked_sub(length.div_ceil(2))?..end)?;
            Some(unpack_bases(packed, length, output))
        } else {
            None
        };
        Some(Self {
            bases,
            qualities: Some(qualities),
            mate_length,
            mate_quality,
        })
    }

    // Called only for a mapped pair. For the opposite strands of a
    // forward read, SamPairUtil uses the mate CIGAR, not the template size.
    pub(super) fn orientation(&self, record: &SAMRecord) -> Option<PairOrientation> {
        self.orientation_with_span(record, None)
    }

    // The alignment collector can supply an already checked reference
    // length. Other callers retain the normal SAMRecord decoding path.
    pub(super) fn orientation_with_span(
        &self,
        record: &SAMRecord,
        reference_length: Option<i32>,
    ) -> Option<PairOrientation> {
        if record.getReferenceIndex().ok()? != record.getMateReferenceIndex().ok()? {
            return None;
        }
        let reverse = record.getReadNegativeStrandFlag();
        if reverse == record.getMateNegativeStrandFlag().ok()? {
            return Some(PairOrientation::TANDEM);
        }
        let (forward_start, reverse_end) = if reverse {
            (
                record.getMateAlignmentStart(),
                match reference_length {
                    Some(n) => record.getAlignmentStart().wrapping_add(n).wrapping_sub(1),
                    None => record.getAlignmentEnd().ok()?,
                },
            )
        } else {
            let end = record
                .getMateAlignmentStart()
                .wrapping_add(self.mate_length)
                .wrapping_sub(1);
            (record.getAlignmentStart(), end)
        };
        Some(if forward_start <= reverse_end {
            PairOrientation::FR
        } else {
            PairOrientation::RF
        })
    }
}

fn unpack_bases<'a>(packed: &[u8], length: usize, output: &'a mut Vec<[u8; 2]>) -> &'a [u8] {
    const PAIRS: [[u8; 2]; 256] = {
        let alphabet = b"=ACMGRSVTWYHKDBN";
        let mut pairs = [[0; 2]; 256];
        let mut i = 0;
        while i < 256 {
            pairs[i] = [alphabet[i >> 4], alphabet[i & 15]];
            i += 1;
        }
        pairs
    };
    output.clear();
    output.extend(packed.iter().map(|&b| PAIRS[usize::from(b)]));
    &output.as_flattened()[..length]
}

/// Keep the successful per-record path entirely in Rust.
pub(super) enum ReadError {
    Record(SAMRecordError),
    Bounds(i32, usize),
}

impl From<SAMRecordError> for ReadError {
    fn from(err: SAMRecordError) -> Self {
        Self::Record(err)
    }
}

use crate::picard::util::r_executor::RExecutor;
use ruhtsjdk::htsjdk::samtools::metrics::MetricsFile;
use rupicard_jdk::java::lang::{j_str::JStr, throwable::JavaException};
use std::path::Path;

/// Shared options for the three cycle collectors, including the original chart contract.
pub struct CycleOutput<'a> {
    pub input: &'a str,
    pub output: &'a str,
    pub chart: Option<&'a str>,
    pub aligned_only: bool,
    pub pf_only: bool,
    pub headers: MetricsFile<i32>,
}
impl CycleOutput<'_> {
    pub(super) fn validate(&self) -> NativeResult<Option<Vec<String>>> {
        if self.chart.is_none() {
            return Ok(None);
        }
        let executor = RExecutor::default();
        if executor
            .runningInGatkLiteDocker()
            .map_err(|e| e.as_exception())?
        {
            return Ok(Some(vec!["The histogram file cannot be written because it requires R, which is not available in the GATK Lite Docker image.".into()]));
        }
        if let Err(e) = executor.executeFromClasspath(
            Some(&JStr::from("picard/analysis/checkRInstallation.R")),
            Some(&[]),
        ) {
            if e.class() == "htsjdk.samtools.SAMException" {
                return Ok(Some(vec![
                    "R is not installed on this machine. It is required for creating the chart."
                        .into(),
                ]));
            }
            return Err(e.as_exception().into());
        }
        Ok(None)
    }
    pub(super) fn subtitle(&self, header: &SAMFileHeader) -> NativeResult<String> {
        if let Some(chart) = self.chart {
            IOUtil::assertFileIsWritable(chart)?;
        }
        Ok(match header.getReadGroups() {
            [group] => group.getLibrary().unwrap_or_default().to_owned(),
            _ => String::new(),
        })
    }
    pub(super) fn skip(&self, rec: &SAMRecord) -> bool {
        (self.pf_only && rec.getReadFailsVendorQualityCheckFlag())
            || (self.aligned_only && rec.getReadUnmappedFlag())
            || rec.isSecondaryOrSupplementary()
    }
    pub(super) fn plot(
        &self,
        subtitle: &str,
        script: &str,
        failure_name: &str,
    ) -> NativeResult<()> {
        let Some(chart) = self.chart else {
            return Ok(());
        };
        let output = std::path::absolute(self.output)?;
        let chart = std::path::absolute(chart)?;
        let name = Path::new(self.input).file_name().unwrap_or_default();
        let args = [
            Some(JStr::from(output.to_string_lossy().as_ref())),
            Some(JStr::from(chart.to_string_lossy().replace('%', "%%"))),
            Some(JStr::from(name.to_string_lossy().as_ref())),
            Some(JStr::from(subtitle)),
        ];
        let status = RExecutor::default()
            .executeFromClasspath(
                Some(&JStr::from(format!("picard/analysis/{script}"))),
                Some(&args),
            )
            .map_err(|e| e.as_exception())?;
        if status != 0 {
            return Err(JavaException {
                class: "picard.PicardException",
                message: Some(
                    format!("R script {failure_name} failed with return code {status}").into(),
                ),
            }
            .into());
        }
        Ok(())
    }
}

use crate::helpers::hts_records::AlignmentIo;
use crate::picard::cmdline::{
    argumentcollections::required_output_argument_collection::RequiredOutputArgumentCollection,
    command_line_program::NativeResult,
};
use crate::picard::util::sequence_dictionary_utils::SequenceDictionaryUtils;
use ruhtsjdk::htsjdk::samtools::{
    SAMFileHeader,
    reference::{ReferenceSequence, ReferenceSequenceFileWalker},
    util::{IOUtil, IOUtilError},
};

// The native I/O wrappers display only the detail string. Preserve
// the exception class at the same boundary that performs the check.
pub(super) fn file_error(e: IOUtilError) -> JavaException {
    JavaException {
        class: e.className(),
        message: Some(e.getMessage().into()),
    }
}

// N is nibble 15 in the BAM alphabet. An unused low nibble on an
// odd-length read can request a detailed scan, but it cannot add a cycle.
pub(super) fn may_have_no_calls(packed: &[u8]) -> bool {
    packed.iter().fold(false, |seen, &byte| {
        seen | (byte >= 0xf0) | ((byte & 15) == 15)
    })
}

// The compact path is available only to built-in read-only collectors.
// Retain the ordinary iterator whenever a consumer may request more fields.
pub(super) struct PackedQuality<'a> {
    pub packed: &'a [u8],
    pub qualities: &'a [u8],
    pub reverse: bool,
    pub second: bool,
    pub duplicate: bool,
    pub alignment: Option<ruhtsjdk::htsjdk::samtools::MetricAlignment>,
}
impl PackedQuality<'_> {
    // Mapped opposite-strand pairs with a checked reference span at both ends.
    pub fn orientation(
        &self,
        pair: ruhtsjdk::htsjdk::samtools::MetricAlignment,
    ) -> PairOrientation {
        let (forward, reverse_end) = if self.reverse {
            (
                pair.mate_start,
                pair.start
                    .wrapping_add(self.qualities.len() as i32)
                    .wrapping_sub(1),
            )
        } else {
            (
                pair.start,
                pair.mate_start
                    .wrapping_add(pair.mate_length)
                    .wrapping_sub(1),
            )
        };
        if forward <= reverse_end {
            PairOrientation::FR
        } else {
            PairOrientation::RF
        }
    }
}
pub(super) trait PackedCollector: SinglePassCollector {
    fn needs_alignment(&self) -> bool {
        false
    }
    fn accept_packed(&mut self, read: &PackedQuality<'_>) -> NativeResult<()>;
}
#[doc(hidden)]
pub struct QualityProjection<'a> {
    pub(super) collector: &'a mut dyn PackedCollector,
}

/// Each collector receives the same alignment and reference before any early stop.
#[allow(non_snake_case)]
pub trait SinglePassCollector {
    #[doc(hidden)]
    fn quality_projection(&mut self) -> Option<QualityProjection<'_>> {
        None
    }
    fn usesNoRefReads(&self) -> bool {
        true
    }
    fn setup(&mut self, header: &SAMFileHeader, input: &str) -> NativeResult<()>;
    fn acceptRead(
        &mut self,
        record: &SAMRecord,
        reference: Option<&ReferenceSequence>,
    ) -> NativeResult<()>;
    // Existing and custom collectors keep receiving the original SAM record.
    #[doc(hidden)]
    fn accept_cached(
        &mut self,
        read: &MetricsRead<'_>,
        reference: Option<&ReferenceSequence>,
    ) -> NativeResult<()> {
        // A custom collector can retain or edit shared bases or qualities.
        // Subsequent collectors must observe those edits.
        read.fresh.set(false);
        self.acceptRead(read.record, reference)
    }
    fn finish(&mut self) -> NativeResult<()>;
}

pub struct SinglePassSamProgram<'a> {
    pub input: &'a str,
    pub io: AlignmentIo,
    pub assume_sorted: bool,
    pub stop_after: i64,
}
#[allow(non_snake_case)]
impl SinglePassSamProgram<'_> {
    pub fn getOutputArgumentCollection<'a>() -> RequiredOutputArgumentCollection<'a> {
        RequiredOutputArgumentCollection::new()
    }
    pub fn setReferenceSequence(&mut self, path: Option<&str>) {
        self.io.reference = path.map(Into::into);
    }
    pub fn doWork(&self, collector: &mut dyn SinglePassCollector) -> NativeResult<()> {
        self.makeItSo(&mut [collector])
    }
    fn scan_qualities(
        &self,
        reader: &mut ruhtsjdk::htsjdk::samtools::FactorySamReader<'_>,
        collectors: &mut [&mut dyn SinglePassCollector],
        all_records: bool,
    ) -> NativeResult<bool> {
        use ruhtsjdk::htsjdk::samtools::MetricQualityView;
        if collectors.is_empty()
            || self.io.reference.is_some()
            || self.io.policy != "SILENT"
            || !self.input.ends_with(".bam")
            || !std::fs::metadata(self.input).is_ok_and(|m| m.is_file())
        {
            return Ok(false);
        }
        let Some(mut projected) = collectors
            .iter_mut()
            .map(|c| c.quality_projection())
            .collect::<Option<Vec<_>>>()
        else {
            return Ok(false);
        };
        let mut scratch = Vec::new();
        reader.prepare_packed_bam_scan(0);
        let records = reader.iterator()?;
        let need_alignment = projected.iter().any(|p| p.collector.needs_alignment());
        let records = if need_alignment {
            records.into_alignment_metrics()
        } else {
            records.into_metric_qualities()
        };
        for (index, item) in records.enumerate() {
            let item = item?;
            let full = match item
                .metric_quality_view()
                .ok_or("Missing quality projection")?
            {
                MetricQualityView::Packed {
                    flags,
                    bases,
                    qualities,
                } => {
                    let quality = PackedQuality {
                        packed: bases,
                        qualities,
                        reverse: flags & 0x10 != 0,
                        second: flags & 0x80 != 0,
                        duplicate: flags & 0x400 != 0,
                        alignment: if need_alignment {
                            item.metric_alignment()
                        } else {
                            None
                        },
                    };
                    for p in &mut projected {
                        p.collector.accept_packed(&quality)?;
                    }
                    None
                }
                MetricQualityView::Full(record) => {
                    let read = MetricsRead::from_reader(record, &mut scratch);
                    for p in &mut projected {
                        p.collector.accept_cached(&read, None)?;
                    }
                    Some(record)
                }
            };
            if self.stop_after > 0 && (index as i64) + 1 >= self.stop_after {
                break;
            }
            if !all_records
                && let Some(record) = full
                && record.getReferenceIndex()? == SAMRecord::NO_ALIGNMENT_REFERENCE_INDEX
            {
                break;
            }
        }
        Ok(true)
    }
    pub fn makeItSo(&self, collectors: &mut [&mut dyn SinglePassCollector]) -> NativeResult<()> {
        self.run_input(collectors, false)
    }
    pub(super) fn run_disposable(
        &self,
        collector: &mut dyn SinglePassCollector,
    ) -> NativeResult<()> {
        self.run_input(&mut [collector], true)
    }
    fn run_input(
        &self,
        collectors: &mut [&mut dyn SinglePassCollector],
        disposable: bool,
    ) -> NativeResult<()> {
        IOUtil::assertFileIsReadable(self.input).map_err(file_error)?;
        // CommandLineProgram resolves a local reference to an absolute File.
        // Keep the argument spelling intact for command and metrics headers.
        let mut local;
        let io = match self
            .io
            .reference
            .as_deref()
            .and_then(std::path::Path::to_str)
        {
            Some(raw) if !raw.contains("://") => {
                let path = crate::picard::cmdline::command_line_program::native_file_name(raw);
                local = self.io.clone();
                local.reference = Some(std::env::current_dir()?.join(path));
                &local
            }
            _ => &self.io,
        };
        let mut reader = io.reader(self.input).map_err(|e| {
            if io.reference.is_some() {
                crate::helpers::hts_records::alignment_error(e, None)
            } else {
                e
            }
        })?;
        let header = reader.getSharedFileHeader().ok_or("Missing SAM header")?;
        let mut walker = if let Some(path) = io.reference.as_deref() {
            IOUtil::assertFileIsReadable(path).map_err(file_error)?;
            let ref_reader = ReferenceSequenceFileWalker::fromPath(path)?;
            let dict = header.getSequenceDictionary();
            if !dict.isEmpty() {
                SequenceDictionaryUtils::assertSequenceDictionariesEqual(
                    Some(dict),
                    self.input,
                    ref_reader.getSequenceDictionary(),
                    &path.to_string_lossy(),
                )?;
            }
            Some(ref_reader)
        } else {
            None
        };
        let order = header.getSortOrder();
        if order != SortOrder::coordinate && !self.assume_sorted {
            let input = std::path::absolute(self.input)?;
            return Err(JavaException{
                class:"picard.PicardException",
                message:Some(format!("File {} should be coordinate sorted but the header says the sort order is {order:?}. If you believe the file to be coordinate sorted you may pass ASSUME_SORTED=true",input.display()).into())
            }.into());
        }
        let mut all_records = false;
        for collector in collectors.iter_mut() {
            collector.setup(&header, self.input)?;
            all_records |= collector.usesNoRefReads();
        }
        // Preserve the disposable-record path, including its tag iterator.
        if disposable || !self.scan_qualities(&mut reader, collectors, all_records)? {
            let mut scratch = Vec::new();
            let records = if disposable
                && self.input.ends_with(".bam")
                && std::path::Path::new(self.input).is_file()
            {
                reader.final_bam_tag_iterator()?
            } else {
                reader.iterator()?
            };
            for (index, item) in records.enumerate() {
                let record = item.map_err(|e| JavaException {
                    class: e.className(),
                    message: e.getMessage().map(JStr::from),
                })?;
                let reference = if let Some(w) = walker.as_mut() {
                    let i = record.getReferenceIndex()?;
                    if i == SAMRecord::NO_ALIGNMENT_REFERENCE_INDEX {
                        None
                    } else {
                        Some(w.get(i)?)
                    }
                } else {
                    None
                };
                let read = MetricsRead::from_reader(&record, &mut scratch);
                for collector in collectors.iter_mut() {
                    collector.accept_cached(&read, reference)?;
                }
                if self.stop_after > 0 && (index as i64) + 1 >= self.stop_after {
                    break;
                }
                if !all_records
                    && record.getReferenceIndex()? == SAMRecord::NO_ALIGNMENT_REFERENCE_INDEX
                {
                    break;
                }
            }
        }
        drop(reader);
        for collector in collectors {
            collector.finish()?;
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn packed_reads_reuse_storage_and_drop_the_odd_padding_nibble() {
        use ruhtsjdk::htsjdk::samtools::SAMUtils;
        let packed: Vec<_> = (0..=255).collect();
        let mut scratch = Vec::new();
        for length in [512_usize, 511, 257, 256, 151, 3, 1, 0] {
            let bytes = &packed[..length.div_ceil(2)];
            let expected = SAMUtils::compressedBasesToBytes(length as i32, bytes, 0).unwrap();
            assert_eq!(unpack_bases(bytes, length, &mut scratch), expected);
        }
    }

    #[test]
    fn custom_collector_receives_the_original_record_and_reference() {
        struct Observer<'a>(&'a SAMRecord, &'a ReferenceSequence, usize);
        impl SinglePassCollector for Observer<'_> {
            fn setup(&mut self, _: &SAMFileHeader, _: &str) -> NativeResult<()> {
                Ok(())
            }

            fn acceptRead(
                &mut self,
                record: &SAMRecord,
                reference: Option<&ReferenceSequence>,
            ) -> NativeResult<()> {
                assert!(std::ptr::eq(self.0, record));
                assert!(std::ptr::eq(self.1, reference.unwrap()));
                if let Some(mut buffer) = record.getBaseQualitiesBuffer() {
                    buffer.edit()[0] = 30;
                }
                self.2 += 1;
                Ok(())
            }

            fn finish(&mut self) -> NativeResult<()> {
                Ok(())
            }
        }
        let mut record = SAMRecord::new(None);
        record.setBaseQualities(vec![12]);
        let reference = ReferenceSequence::new("ref", 0, b"ACGT".to_vec());
        let mut observer = Observer(&record, &reference, 0);
        let collector: &mut dyn SinglePassCollector = &mut observer;
        let cached = PendingMetrics {
            bases: Some(b"A"),
            mate_length: 1,
            mate_quality: Some(30),
            qualities: Some(&[12]),
        };
        let external = MetricsRead::new(&record);
        assert!(external.tags.set(Some(cached)).is_ok());
        assert!(external.tags().unwrap().qualities.is_none());

        let mut scratch = Vec::new();
        let input = MetricsRead::from_reader(&record, &mut scratch);
        assert!(input.tags.set(Some(cached)).is_ok());
        assert_eq!(input.tags().unwrap().qualities, Some(&[12][..]));
        collector.accept_cached(&input, Some(&reference)).unwrap();
        assert_eq!(observer.2, 1);
        assert!(input.tags().unwrap().qualities.is_none());
        assert!(input.tags_with_bases().unwrap().bases.is_none());
        assert_eq!(record.getBaseQualities(), Some(&[30][..]));
    }
}
