//! Port of picard/sam/markduplicates/SimpleMarkDuplicatesWithMateCigar.java (owner: T17).
#![allow(non_snake_case)]

use super::{
    umi_aware_mark_duplicates_with_mate_cigar::{UmiAwareMarkDuplicatesWithMateCigar, UmiOptions},
    util::{
        abstract_mark_duplicates_command_line_program::{
            AbstractMarkDuplicatesCommandLineProgram as Shared, DuplicationMetricsFile,
            InputReaders, SamHeaderAndIterator,
        },
        abstract_optical_duplicate_finder_command_line_program::AbstractOpticalDuplicateFinderCommandLineProgram as OpticalOptions,
        library_id_generator::LibraryIdGenerator,
        optical_duplicate_finder::OpticalDuplicateFinder,
        read_ends::ReadEnds,
    },
};
use crate::{
    helpers::{
        exceptions,
        hts_records::AlignmentIo,
        lifecycle::log,
        progress::{RecordForms, progress_logger},
    },
    picard::cmdline::command_line_program::NativeResult,
};
use ruhtsjdk::htsjdk::samtools::{
    BAMRecordCodec, DuplicateSet, DuplicateSetIterator, DuplicateSetIteratorError, SAMFileHeader,
    SAMFileWriter, SAMFileWriterImpl, SAMRecord, SAMRecordComparator, SAMRecordDuplicateComparator,
    SAMRecordError, SAMTagValue, ScoringStrategy, SortOrder,
    metrics::MetricsFile,
    util::{CloseableIterator, IOUtil, ProgressLogger, SortingCollection, SortingError},
};
use std::{
    collections::{BTreeMap, HashSet},
    sync::{Arc, OnceLock},
};

pub struct SimpleMarkDuplicatesWithMateCigar<'a> {
    pub inputs: &'a [String],
    pub output: &'a str,
    pub metrics: &'a str,
    pub comments: &'a [String],
    pub io: AlignmentIo,
    pub headers: MetricsFile<i32>,
    pub assume: Option<&'a str>,
    pub scoring: Option<&'a str>,
    pub remove: bool,
    pub program_record_id: Option<&'a str>,
    pub regex: Option<&'a str>,
    pub distance: i32,
    pub max_set: i64,
}

struct Mark<'a> {
    progress: ProgressLogger,
    duplicates: i32,
    header: &'a SAMFileHeader,
    writer: &'a mut dyn SAMFileWriter,
    libraries: LibraryIdGenerator,
    optical: OpticalDuplicateFinder,
    track: bool,
    remove: bool,
    programs: Option<BTreeMap<Option<String>, String>>,
}
impl Mark<'_> {
    // Equivalence: EQP-UMI-SINGLE
    fn accept(&mut self, set: DuplicateSet) -> NativeResult<()> {
        let representative = set.getRepresentative().ok_or("Missing representative")?;
        let optical = self.track
            && SimpleMarkDuplicatesWithMateCigar::isPairedAndBothMapped(representative)?
            && representative.getFirstOfPairFlag()?;
        // One name must be new, and the finder needs two locations.
        // Parsing it and looking up its library still have effects.
        let single = set.size() == 1;
        let mut names = HashSet::new();
        let mut locations = Vec::new();
        for mut record in set.intoRecords()? {
            let library = LibraryIdGenerator::getLibraryName(self.header, &record)?;
            let mut row = self.libraries.row(library, false);
            let m = row.base_mut();
            if record.isSecondaryOrSupplementary() {
                m.secondary_or_supplementary_rds = m.secondary_or_supplementary_rds.wrapping_add(1);
            } else {
                if record.getReadUnmappedFlag() {
                    m.unmapped_reads = m.unmapped_reads.wrapping_add(1);
                } else if !record.getReadPairedFlag() || record.getMateUnmappedFlag()? {
                    m.unpaired_reads_examined = m.unpaired_reads_examined.wrapping_add(1);
                } else {
                    m.read_pairs_examined = m.read_pairs_examined.wrapping_add(1);
                }
                // Even an unmapped read can retain its incoming duplicate flag.
                if record.getDuplicateReadFlag() {
                    self.duplicates = self.duplicates.wrapping_add(1);
                    if !record.getReadPairedFlag() || record.getMateUnmappedFlag()? {
                        m.unpaired_read_duplicates = m.unpaired_read_duplicates.wrapping_add(1);
                    } else {
                        m.read_pair_duplicates = m.read_pair_duplicates.wrapping_add(1);
                    }
                }
                drop(row);
                if optical
                    && SimpleMarkDuplicatesWithMateCigar::isPairedAndBothMapped(&record)?
                    && {
                        let name = record.tryGetReadName()?;
                        single || names.insert(name.map(str::to_owned))
                    }
                {
                    let (neg, mate) = (
                        record.getReadNegativeStrandFlag(),
                        record.getMateNegativeStrandFlag()?,
                    );
                    let orientation = if record.getFirstOfPairFlag()? {
                        ReadEnds::getOrientationByte(neg, mate)
                    } else {
                        ReadEnds::getOrientationByte(mate, neg)
                    };
                    let mut end = ReadEnds {
                        orientation_for_optical_duplicates: orientation,
                        ..Default::default()
                    };
                    let name = record.tryGetReadName()?.ok_or_else(|| {
                        exceptions::without_message("java.lang.NullPointerException")
                    })?;
                    if self.optical.parser.addLocationInformation(name, &mut end)?
                        && record.getReadGroup()?.is_some()
                    {
                        end.library_id = self.libraries.getLibraryId(&record)?;
                    }
                    if !single {
                        locations.push(end);
                    }
                }
            }
            if !self.remove || !record.getDuplicateReadFlag() {
                if let Some(pg) = &self.programs {
                    let prior = record.getStringAttribute("PG")?.map(str::to_owned);
                    record.setAttribute("PG", pg.get(&prior).cloned().map(SAMTagValue::String))?;
                }
                self.progress
                    .addAndRecord(record, |record| self.writer.addAlignment(record))?;
            }
        }
        if self.track && locations.len() > 1 {
            Shared::trackOpticalDuplicates(
                &mut locations,
                Some(0),
                &self.optical,
                &mut self.libraries,
                &String::new,
            )?;
        }
        Ok(())
    }
}

// DuplicateSetIterator reads the library's process-wide RAM limit during
// construction. Restore it even when the constructor rejects the input.
struct SortingLimit(i32);
impl Drop for SortingLimit {
    fn drop(&mut self) {
        SAMFileWriterImpl::setDefaultMaxRecordsInRam(self.0);
    }
}
impl SimpleMarkDuplicatesWithMateCigar<'_> {
    pub fn isPairedAndBothMapped(record: &SAMRecord) -> NativeResult<bool> {
        Ok(record.getReadPairedFlag()
            && !record.getReadUnmappedFlag()
            && !record.getMateUnmappedFlag()?)
    }

    pub fn doWork(&mut self) -> NativeResult<i32> {
        self.run(None)
    }

    // Equivalence: EQP-SORT-USERS
    /// doWork for this class and for UmiAwareMarkDuplicatesWithMateCigar, which
    /// in Java overrides getDuplicateSetIterator.
    pub(super) fn run(&mut self, umi: Option<UmiOptions<'_>>) -> NativeResult<i32> {
        let mut optical = OpticalOptions {
            READ_NAME_REGEX: self.regex.map(str::to_owned),
            OPTICAL_DUPLICATE_PIXEL_DISTANCE: self.distance,
            MAX_OPTICAL_DUPLICATE_SET_SIZE: self.max_set,
            ..Default::default()
        };
        optical.customCommandLineValidation();
        IOUtil::assertInputsAreValid(self.inputs)?;
        IOUtil::assertFileIsWritable(self.output)?;
        self.io.refuse_input(self.inputs, self.output)?;
        IOUtil::assertFileIsWritable(self.metrics)?;
        let mut shared = Shared {
            inputs: self.inputs.to_vec(),
            reference: self.io.reference.clone(),
            stringency: self.io.stringency()?,
            assume_sort_order: self.assume.map(SortOrder::valueOf).transpose()?,
            program_record_id: self.program_record_id.map(str::to_owned),
            ..Default::default()
        };
        let mut owners = InputReaders::default();
        let input = shared.openInputs(true, &mut owners)?;
        let header = input.header.clone();
        let mut output = header.tryClone()?;
        if output.getSortOrder() != SortOrder::coordinate {
            return Err(Box::new(exceptions::error(
                "picard.PicardException",
                "This program requires inputs in coordinate SortOrder",
            )));
        }
        for comment in self.comments {
            output.addComment(comment);
        }
        // This subclass never adds source program IDs to pgIdsSeen.
        let programs = shared.getChainedPgIds(&mut output)?;
        let mut writer = self.io.writer(output, false, self.output)?;
        let comparator = Arc::new(SAMRecordDuplicateComparator::withHeader(&header));
        if let Some(strategy) = self.scoring {
            comparator.setScoringStrategy(ScoringStrategy::valueOf(strategy)?);
        }
        let mut mark = Mark {
            progress: progress_logger("MarkDuplicatesWithMateCigar", 1_000_000, "Read", "records"),
            duplicates: 0,
            header: &header,
            writer: writer.as_mut(),
            libraries: LibraryIdGenerator::new(&header),
            optical: optical
                .opticalDuplicateFinder
                .expect("finder initialized during validation"),
            track: self.regex.is_some(),
            remove: self.remove,
            programs,
        };
        // Both implementations fully consume the source while sorting it.
        static LIMIT: std::sync::Mutex<()> = std::sync::Mutex::new(());
        let lock = LIMIT.lock().unwrap_or_else(|e| e.into_inner());
        let previous = SortingLimit(SAMFileWriterImpl::getDefaultMaxRecordsInRam());
        if let Some(max) = self.io.max_records {
            SAMFileWriterImpl::setDefaultMaxRecordsInRam(max);
        }
        let error = Arc::new(OnceLock::<SAMRecordError>::new());
        let mut sorter;
        let sets = if self.scoring.is_some() {
            Self::getDuplicateSetIterator(input, comparator)?
        } else {
            // HTSJDK accepts a null strategy. Only an actual tie in the
            // file-order comparison reaches the Java switch on that value.
            // Keep this separate from the normal non-null RuHTSJDK path.
            let cmp = comparator.clone();
            sorter = SortingCollection::newFallible(
                BAMRecordCodec::new(header.clone()),
                move |a: &SAMRecord, b: &SAMRecord| {
                    let result = cmp.fileOrderCompare(a, b)?;
                    if result != 0 {
                        return Ok(result);
                    }
                    let message = "Cannot invoke \"htsjdk.samtools.DuplicateScoringStrategy$ScoringStrategy.ordinal()\" because \"scoringStrategy\" is null";
                    Err(SAMRecordError::NullPointer(message.into()))
                },
                error.clone(),
                SAMFileWriterImpl::getDefaultMaxRecordsInRam(),
                [std::env::temp_dir()],
            )?;
            let mut records = input.iterator;
            while records.hasNext() {
                let Some(row) = records.next() else { break };
                let result = sorter.add(row?);
                if let Some(e) = error.get() {
                    return Err(Box::new(e.clone()));
                }
                result?;
            }
            records.close();
            let sorted = sorter.iterator();
            if let Some(e) = error.get() {
                return Err(Box::new(e.clone()));
            }
            DuplicateSetIterator::withComparator(
                CheckedMerge(sorted?, &error),
                input.header,
                true,
                Some(comparator),
            )?
        };
        drop(previous);
        drop(lock);
        if let Some(opts) = umi {
            let mut sets =
                UmiAwareMarkDuplicatesWithMateCigar::getDuplicateSetIterator(sets, opts)?;
            while sets.hasNext() {
                mark.accept(sets.next()?)?;
            }
            sets.close();
        } else {
            let mut sets = sets;
            for set in sets.by_ref() {
                mark.accept(set?)?;
            }
            sets.close();
        }
        mark.writer.close()?;
        // Picard logs under the name of the other class here.
        let log = log("MarkDuplicatesWithMateCigar");
        if self.regex.is_none() {
            log.warn([super::mark_duplicates::NO_OPTICAL_DISCOVERY]);
        } else {
            log.info([format!(
                "Found {} optical duplicate clusters.",
                mark.libraries.getNumberOfOpticalDuplicateClusters()
            )]);
        }
        log.info([format!("Processed {} records", mark.progress.getCount())]);
        log.info([format!(
            "Marking {} records as duplicates.",
            mark.duplicates
        )]);
        let mut file = DuplicationMetricsFile::new();
        for h in self.headers.getHeaders() {
            file.addHeader(h.clone());
        }
        Shared::finalizeAndWriteMetrics(&mut mark.libraries, &mut file, self.metrics)?;
        Ok(0)
    }

    // Equivalence: EQP-SORT-USERS
    pub fn getDuplicateSetIterator<'r>(
        input: SamHeaderAndIterator<'r>,
        comparator: Arc<SAMRecordDuplicateComparator>,
    ) -> NativeResult<DuplicateSetIterator<'r>> {
        Ok(DuplicateSetIterator::withComparator(
            input.iterator,
            input.header,
            false,
            Some(comparator),
        )?)
    }
}

// Disk merges may encounter their first tied pair while pulling a row.
struct CheckedMerge<'a, I>(I, &'a OnceLock<SAMRecordError>);
impl<I: Iterator<Item = Result<SAMRecord, SortingError>>> Iterator for CheckedMerge<'_, I> {
    type Item = Result<SAMRecord, DuplicateSetIteratorError>;
    fn next(&mut self) -> Option<Self::Item> {
        let row = self.0.next();
        if let Some(e) = self.1.get() {
            return Some(Err(e.clone().into()));
        }
        row.map(|r| r.map_err(Into::into))
    }
}
impl<I: CloseableIterator<Item = Result<SAMRecord, SortingError>>> CloseableIterator
    for CheckedMerge<'_, I>
{
    fn hasNext(&mut self) -> bool {
        self.0.hasNext()
    }
    fn close(&mut self) {
        self.0.close()
    }
}
