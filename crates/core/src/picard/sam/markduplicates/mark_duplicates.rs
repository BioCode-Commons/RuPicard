//! Port of `picard/sam/markduplicates/MarkDuplicates.java` (owner: T15).

/*
 * The MIT License
 *
 * Copyright (c) 2009-2016 The Broad Institute
 *
 * Permission is hereby granted, free of charge, to any person obtaining a copy
 * of this software and associated documentation files (the "Software"), to deal
 * in the Software without restriction, including without limitation the rights
 * to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
 * copies of the Software, and to permit persons to whom the Software is
 * furnished to do so, subject to the following conditions:
 *
 * The above copyright notice and this permission notice shall be included in
 * all copies or substantial portions of the Software.
 *
 * THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
 * IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
 * FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
 * AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
 * LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
 * OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN
 * THE SOFTWARE.
 */

#![allow(non_snake_case)]
use super::{
    mark_duplicates_for_flow_helper::{FlowHost, MarkDuplicatesForFlowHelper},
    mark_duplicates_helper::{MarkDuplicatesHelper, SharedReadEnds},
    umi_util::UmiUtil,
    util::{
        abstract_mark_duplicates_command_line_program::{
            AbstractMarkDuplicatesCommandLineProgram as Shared, DuplicationMetricsFile,
            InputReaders,
        },
        disk_based_read_ends_for_mark_duplicates_map::{
            DiskBasedReadEndsForMarkDuplicatesMap as DiskMap, EndCodec,
        },
        memory_based_read_ends_for_mark_duplicates_map::MemoryBasedReadEndsForMarkDuplicatesMap as MemoryMap,
        read_ends_for_mark_duplicates_codec::ReadEndsForMarkDuplicatesCodec as PlainCodec,
        read_ends_for_mark_duplicates_map::ReadEndsForMarkDuplicatesMap as EndMap,
        read_ends_for_mark_duplicates_with_barcodes_codec::ReadEndsForMarkDuplicatesWithBarcodesCodec as BarcodeCodec,
        representative_read_indexer_codec::RepresentativeReadIndexerCodec,
    },
};
use crate::{
    helpers::{
        exceptions::{self, Outcome, null, record_error, sorting_error},
        hts_records::{AlignmentIo, OnInputError},
        jvm_heap::max_memory,
        lifecycle::log,
        progress::{RecordForms, progress_logger},
        work_memory::{RunLength, run_length, run_length_for_ties},
    },
    picard::{
        cmdline::command_line_program::NativeResult,
        sam::util::representative_read_indexer::RepresentativeReadIndexer as Member,
    },
};
use ruhtsjdk::htsjdk::samtools::{
    DuplicateScoringStrategy, GroupOrder, ReadEndInput, SAMFileHeader, SAMRecord, SAMTag,
    SAMTagValue, SortOrder,
    metrics::MetricsFile,
    util::{
        IOUtil, SortingCollection, SortingCollectionCodec, SortingError, SortingLongCollection,
        parallelism::java_processors,
    },
};
pub use ruhtsjdk::htsjdk::samtools::{ScoringStrategy, ValidationStringency};
use std::{
    cell::RefCell,
    cmp::Ordering,
    collections::HashSet,
    io::{self, Read, Write},
    path::PathBuf,
    rc::Rc,
};

use super::mark_duplicates_for_flow_argument_collection::MarkDuplicatesForFlowArgumentCollection;
use super::util::{
    disk_based_read_ends_for_mark_duplicates_map::Record, library_id_generator::LibraryIdGenerator,
    optical_duplicate_finder::OpticalDuplicateFinder, read_ends::ReadEnds,
    read_ends_for_mark_duplicates::ReadEndsForMarkDuplicates as Plain,
    read_ends_for_mark_duplicates_with_barcodes::ReadEndsForMarkDuplicatesWithBarcodes as Barcoded,
};

use rupicard_jdk::java::lang::throwable::JResult;

const CLASS: &str = "MarkDuplicates";
pub(super) const NO_OPTICAL_DISCOVERY: &str =
    "Skipped optical duplicate cluster discovery; library size estimation may be inaccurate!";

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub struct DuplicateType(&'static str);
impl DuplicateType {
    pub const LIBRARY: Self = Self::new("LB");
    pub const SEQUENCING: Self = Self::new("SQ");
    const fn new(code: &'static str) -> Self {
        Self(code)
    }
    pub const fn code(self) -> &'static str {
        self.0
    }
}

fn base_end(record: &Record) -> &Plain {
    match record {
        Record::Plain(x) => x,
        Record::Barcoded(x) => x,
    }
}

fn with_barcodes(record: &Record) -> JResult<&Barcoded> {
    match record {
        Record::Barcoded(x) => Ok(x),
        Record::Plain(_) => Err(exceptions::error(
            "java.lang.ClassCastException",
            "class picard.sam.markduplicates.util.ReadEndsForMarkDuplicates cannot be cast to class picard.sam.markduplicates.util.ReadEndsForMarkDuplicatesWithBarcodes (picard.sam.markduplicates.util.ReadEndsForMarkDuplicates and picard.sam.markduplicates.util.ReadEndsForMarkDuplicatesWithBarcodes are in unnamed module of loader 'app')",
        )),
    }
}

pub struct ReadEndsMDComparator {
    pub use_barcodes: bool,
}
impl ReadEndsMDComparator {
    pub fn new(use_barcodes: bool) -> Self {
        Self { use_barcodes }
    }
    pub fn compare(&self, lhs: &Record, rhs: &Record) -> JResult<i32> {
        let (l, r) = (base_end(lhs), base_end(rhs));
        let mut delta = i32::from(l.library_id) - i32::from(r.library_id);
        if self.use_barcodes {
            // Java casts both operands even when library IDs have already decided the result.
            let (a, b) = (with_barcodes(lhs)?, with_barcodes(rhs)?);
            if delta == 0 {
                delta = (a.barcode, a.read_one_barcode, a.read_two_barcode).cmp(&(
                    b.barcode,
                    b.read_one_barcode,
                    b.read_two_barcode,
                )) as i32;
            }
        }
        Ok(Self::compare_positions(l, r, delta))
    }

    #[inline]
    fn compare_positions(l: &Plain, r: &Plain, mut delta: i32) -> i32 {
        // Only the barcode and file-offset fields use Integer/Long.compare.
        // The coordinate fields use Java int subtraction, which can overflow.
        if delta == 0 {
            delta = l
                .read1_reference_index
                .wrapping_sub(r.read1_reference_index)
        }
        if delta == 0 {
            delta = l.read1_coordinate.wrapping_sub(r.read1_coordinate)
        }
        if delta == 0 {
            delta = i32::from(l.orientation) - i32::from(r.orientation)
        }
        if delta == 0 {
            delta = l
                .read2_reference_index
                .wrapping_sub(r.read2_reference_index)
        }
        if delta == 0 {
            delta = l.read2_coordinate.wrapping_sub(r.read2_coordinate)
        }
        if delta == 0 {
            delta = i32::from(l.tile) - i32::from(r.tile)
        }
        if delta == 0 {
            delta = l.x.wrapping_sub(r.x)
        }
        if delta == 0 {
            delta = l.y.wrapping_sub(r.y)
        }
        if delta == 0 {
            delta = (l.read1_index_in_file, l.read2_index_in_file)
                .cmp(&(r.read1_index_in_file, r.read2_index_in_file)) as i32;
        }
        delta
    }
}

pub struct MarkDuplicates {
    pub scoring: Option<ScoringStrategy>,
    pub shared: Shared,
    pub io: AlignmentIo,
    pub headers: MetricsFile<i32>,
    pub comments: Vec<String>,
    pub output: String,
    pub metrics: String,
    pub molecular_identifier_tag: Option<String>,
    pub tagging_policy: Option<String>,
    pub remove_duplicates: bool,
    pub remove_sequencing_duplicates: bool,
    pub clear_dt: bool,
    pub tag_duplicate_set_members: bool,
    pub add_pg_tag_to_reads: bool,
    pub max_file_handles: i32,
    pub max_sequences: i32,
    pub sorting_collection_size_ratio: f64,
    pub tmp_dirs: Vec<PathBuf>,
    pair_sort: Option<EndSorter>,
    frag_sort: Option<EndSorter>,
    representative_read_indices_for_duplicates: Option<MemberSorter>,
    /// Whether all records of a read name have the index of the first one.
    indexes_by_name: bool,

    pub library_id_generator: Option<LibraryIdGenerator>,
    pub optical_duplicate_finder: OpticalDuplicateFinder,
    pub flow_arguments: MarkDuplicatesForFlowArgumentCollection,
    pub barcode_tag: Option<String>,
    pub read_one_barcode_tag: Option<String>,
    pub read_two_barcode_tag: Option<String>,
    pub duplex_umi: bool,
    pub duplicate_indexes: Option<SortingLongCollection>,
    pub optical_duplicate_indexes: Option<SortingLongCollection>,
    pub num_duplicate_indices: i32,
}

impl Default for MarkDuplicates {
    fn default() -> Self {
        Self::new()
    }
}
#[allow(non_snake_case)]
impl MarkDuplicates {
    pub fn new() -> Self {
        Self {
            scoring: Some(ScoringStrategy::SUM_OF_BASE_QUALITIES),
            shared: Shared::default(),
            io: AlignmentIo::default(),
            headers: MetricsFile::new(),
            comments: Vec::new(),
            output: String::new(),
            metrics: String::new(),
            molecular_identifier_tag: None,
            tagging_policy: Some("DontTag".into()),
            remove_duplicates: false,
            remove_sequencing_duplicates: false,
            clear_dt: true,
            tag_duplicate_set_members: false,
            add_pg_tag_to_reads: true,
            max_file_handles: 8000,
            max_sequences: 50000,
            sorting_collection_size_ratio: 0.25,
            tmp_dirs: vec![std::env::temp_dir()],
            pair_sort: None,
            frag_sort: None,
            representative_read_indices_for_duplicates: None,
            indexes_by_name: false,

            library_id_generator: None,
            optical_duplicate_finder: OpticalDuplicateFinder::new(),
            flow_arguments: Default::default(),
            barcode_tag: None,
            read_one_barcode_tag: None,
            read_two_barcode_tag: None,
            duplex_umi: false,
            duplicate_indexes: None,
            optical_duplicate_indexes: None,
            num_duplicate_indices: 0,
        }
    }
    pub fn numOpticalDuplicates(&self) -> JResult<i64> {
        self.library_id_generator.as_ref().map(LibraryIdGenerator::getNumberOfOpticalDuplicateClusters).ok_or_else(||null(r#"Cannot invoke "picard.sam.markduplicates.util.LibraryIdGenerator.getOpticalDuplicatesByLibraryIdMap()" because "this.libraryIdGenerator" is null"#))
    }
    pub fn getReadOneBarcodeValue(&self, r: &SAMRecord) -> JResult<i32> {
        super::estimate_library_complexity::EstimateLibraryComplexity::getReadBarcodeValue(
            r,
            self.read_one_barcode_tag.as_deref(),
        )
    }
    pub fn getReadTwoBarcodeValue(&self, r: &SAMRecord) -> JResult<i32> {
        super::estimate_library_complexity::EstimateLibraryComplexity::getReadBarcodeValue(
            r,
            self.read_two_barcode_tag.as_deref(),
        )
    }
    pub fn getReadDuplicateScore(
        &self,
        r: &SAMRecord,
        _paired_ends: Option<&Record>,
    ) -> JResult<i16> {
        let strategy=self.scoring.ok_or_else(||null(r#"Cannot invoke "htsjdk.samtools.DuplicateScoringStrategy$ScoringStrategy.ordinal()" because "scoringStrategy" is null"#))?;
        DuplicateScoringStrategy::computeDuplicateScore(r, strategy).map_err(record_error)
    }
    /// `group` is the RG value if the caller has already read it.
    pub fn buildReadEnds(
        &mut self,
        header: Option<&SAMFileHeader>,
        index: i64,
        rec: &SAMRecord,
        use_barcodes: bool,
        group: Option<Option<&str>>,
    ) -> Outcome<Record> {
        let mut end = Plain::new();
        end.read1_reference_index = rec.getReferenceIndex().map_err(record_error)?;
        let reverse = rec.getReadNegativeStrandFlag();
        end.read1_coordinate = if reverse {
            rec.getUnclippedEnd()
        } else {
            rec.getUnclippedStart()
        }
        .map_err(record_error)?;
        end.orientation = if reverse { ReadEnds::R } else { ReadEnds::F };
        end.read1_index_in_file = index;
        // Only the streaming first pass supplies projected IDs. It owns
        // this input row and carries the score in the read end from here on.
        end.score = match (group, self.scoring) {
            (Some(_), Some(strategy)) => {
                DuplicateScoringStrategy::score_for_read_end(rec, strategy).map_err(record_error)?
            }
            _ => self.getReadDuplicateScore(rec, None)?,
        };
        if rec.getReadPairedFlag() && !rec.getMateUnmappedFlag().map_err(record_error)? {
            end.read2_reference_index = rec.getMateReferenceIndex().map_err(record_error)?;
        }
        let libraries=self.library_id_generator.as_mut().ok_or_else(||null(r#"Cannot invoke "picard.sam.markduplicates.util.LibraryIdGenerator.getLibraryId(htsjdk.samtools.SAMRecord)" because "this.libraryIdGenerator" is null"#))?;
        let rg = match group {
            Some(rg) => rg,
            None => rec.castString(SAMTag::RG).map_err(record_error)?,
        };
        end.library_id = libraries.id_for_group(rg);
        let parser = &mut self.optical_duplicate_finder.parser;
        let name = rec.tryGetReadName().map_err(record_error)?.ok_or_else(|| {
            null(r#"Cannot invoke "String.equals(Object)" because "readName" is null"#)
        })?;
        if parser.addLocationInformation(name, &mut end)? {
            let groups=header.ok_or_else(||null(r#"Cannot invoke "htsjdk.samtools.SAMFileHeader.getReadGroups()" because "header" is null"#))?.getReadGroups();
            end.read_group = rg.map_or(0, |id| {
                groups
                    .iter()
                    .position(|g| g.getReadGroupId() == Some(id))
                    .unwrap_or(groups.len()) as i16
            });
        }
        if !use_barcodes {
            return Ok(Record::Plain(end));
        }
        let umi = UmiUtil::normalized_umi(Some(rec), self.barcode_tag.as_deref(), self.duplex_umi)
            .map_err(|e| e.as_exception())?;
        let mut tagged = Barcoded {
            read: end,
            // The validated UMI alphabet is ASCII. Each byte is exactly
            // one Java char, so hash it without allocating a UTF-16 copy.
            barcode: 31_i32.wrapping_add(umi.as_deref().map_or(0, |s| {
                s.bytes()
                    .fold(0_i32, |h, b| h.wrapping_mul(31).wrapping_add(i32::from(b)))
            })),
            read_one_barcode: 0,
            read_two_barcode: 0,
        };
        if !rec.getReadPairedFlag() || rec.getFirstOfPairFlag().map_err(record_error)? {
            tagged.read_one_barcode = self.getReadOneBarcodeValue(rec)?;
        } else {
            tagged.read_two_barcode = self.getReadTwoBarcodeValue(rec)?;
        }
        Ok(Record::Barcoded(tagged))
    }
    pub fn areComparableForDuplicates(
        &self,
        lhs: &Record,
        rhs: &Record,
        compare_read2: bool,
        use_barcodes: bool,
    ) -> Outcome<bool> {
        let (l, r) = (base_end(lhs), base_end(rhs));
        if l.library_id != r.library_id {
            return Ok(false);
        }
        if use_barcodes {
            let (a, b) = (with_barcodes(lhs)?, with_barcodes(rhs)?);
            if a.barcode != b.barcode
                || a.read_one_barcode != b.read_one_barcode
                || a.read_two_barcode != b.read_two_barcode
            {
                return Ok(false);
            }
        }
        Ok(l.read1_reference_index == r.read1_reference_index
            && l.read1_coordinate == r.read1_coordinate
            && l.orientation == r.orientation
            && (!compare_read2
                || (l.read2_reference_index == r.read2_reference_index
                    && l.read2_coordinate == r.read2_coordinate)))
    }
    pub fn addIndexAsDuplicate(&mut self, index: i64) -> Outcome<()> {
        self.duplicate_indexes.as_mut().ok_or_else(||null(r#"Cannot invoke "htsjdk.samtools.util.SortingLongCollection.add(long)" because "this.duplicateIndexes" is null"#))?.add(index).map_err(sorting_error)?;
        self.num_duplicate_indices = self.num_duplicate_indices.wrapping_add(1);
        Ok(())
    }
    pub fn nextIndexIfNeeded(
        order: SortOrder,
        index: i64,
        next: i64,
        last: Option<&str>,
        rec: &SAMRecord,
        indexes: &mut SortingLongCollection,
    ) -> Outcome<i64> {
        if index > next && (order == SortOrder::coordinate || Some(read_name(rec)?) != last) {
            if indexes.hasNext().map_err(sorting_error)? {
                indexes.next().map_err(sorting_error)
            } else {
                Ok(i64::MAX)
            }
        } else {
            Ok(next)
        }
    }
}

type EndStream<'a> = Box<dyn Iterator<Item = Result<Record, SortingError>> + 'a>;
type EndRuns = SortingCollection<Record, SpillEnds, fn(&Record, &Record) -> i32>;

// Equivalence: EQP-READ-ENDS-SORTER
/// Yields the sequence of Java's `SortingCollection` with
/// `ReadEndsMDComparator`, but holds fewer entries in memory.
struct EndSorter {
    standard: EndRuns,
    length: RunLength,
    // The range of each of the six fields that the comparator subtracts.
    bounds: [(i32, i32); 6],
    // The input index of the last entry and its number among those with this index.
    last: (i64, i32),
    // Whether the order of equal entries can reach the output and is not yet Java's.
    watches_ties: bool,
    // Whether `compare_ends` may contradict itself here, so that `standard` sorts and
    // merges as Java does for every comparator.
    java_runs: bool,
    paths: Vec<PathBuf>,
    codec: SpillEnds,
}
impl EndSorter {
    // Equivalence: EQP-SORT-USERS
    /// `ties` says whether the order of equal entries can reach the output.
    fn new(
        codec: SpillEnds,
        length: RunLength,
        paths: &[PathBuf],
        ties: bool,
    ) -> Result<Self, SortingError> {
        let mut standard =
            EndRuns::newInstanceFromPaths(codec.clone(), compare_ends as _, length.limit, paths)?;
        // It receives only entries for which `compare_ends` is a total preorder.
        standard.parallel_stable_runs();
        let mut sorter = Self {
            standard,
            length,
            bounds: [(i32::MAX, i32::MIN); 6],
            last: (i64::MIN, 0),
            // Java's sort is stable on one or two processors, like that of `standard`.
            watches_ties: ties && java_processors() > 2,
            java_runs: false,
            paths: paths.to_vec(),
            codec,
        };
        if sorter.codec.loses_mates() {
            sorter.restart(true)?;
        }
        Ok(sorter)
    }
    // Equivalence: EQP-READ-ENDS-SORTER
    /// Starts an empty collection with Java's run length and returns the old one.
    /// `java_runs` also takes Java's sort and merge.
    fn restart(&mut self, java_runs: bool) -> Result<(EndRuns, RunLength), SortingError> {
        let limit = self.length.limit;
        let codec = self.codec.clone();
        let mut runs = EndRuns::newInstanceFromPaths(codec, compare_ends as _, limit, &self.paths)?;
        if java_runs {
            runs = runs.withJava17RunSort();
        }
        self.java_runs = java_runs;
        Ok((
            std::mem::replace(&mut self.standard, runs),
            std::mem::replace(&mut self.length, RunLength::with_length(limit, limit)),
        ))
    }
    fn add(&mut self, mut item: Record) -> Outcome<()> {
        if self.java_runs {
            return self.push(item);
        }
        let index = input_index(base_end(&item));
        self.last = match index.cmp(&self.last.0) {
            Ordering::Greater => (index, 0),
            Ordering::Equal => (index, self.last.1 + 1),
            // `replay` would give the wrong order.
            Ordering::Less => {
                return Err(exceptions::error(
                    "java.lang.IllegalStateException",
                    "Read ends were not added in the order of the input",
                )
                .into());
            }
        };
        // Only entries of one read name can compare equal, and they share their index.
        if self.watches_ties && self.last.1 > 0 {
            self.follow_ties()?;
        }
        let e = base_end_mut(&mut item);
        // MarkDuplicates has no other use for this field.
        e.duplicate_set_size = self.last.1;
        let values = [
            e.read1_reference_index,
            e.read1_coordinate,
            e.read2_reference_index,
            e.read2_coordinate,
            e.x,
            e.y,
        ];
        let unsafe_key = self.bounds.iter_mut().zip(values).any(|((lo, hi), v)| {
            *lo = (*lo).min(v);
            *hi = (*hi).max(v);
            hi.checked_sub(*lo).is_none()
        });
        if unsafe_key {
            let old = self.restart(true).map_err(sorting_error)?;
            self.replay(old)?;
        }
        self.push(item)
    }
    fn push(&mut self, item: Record) -> Outcome<()> {
        self.length
            .add(&mut self.standard, item)
            .map_err(sorting_error)
    }
    // Equivalence: EQP-READ-ENDS-SORTER
    /// Continues with Java's runs and its order of equal entries. On three or more
    /// processors that order depends on where the runs end.
    fn follow_ties(&mut self) -> Outcome<()> {
        self.watches_ties = false;
        let old = self.restart(false).map_err(sorting_error)?;
        self.replay(old)
    }
    /// Adds all entries of an earlier collection in the order in which they were added there.
    fn replay(&mut self, (mut sorted, length): (EndRuns, RunLength)) -> Outcome<()> {
        let mut length = length.restart();
        let mut added = EndRuns::newInstanceFromPaths(
            self.codec.clone(),
            |a, b| {
                let place = |r| (input_index(base_end(r)), base_end(r).duplicate_set_size);
                place(a).cmp(&place(b)) as i32
            },
            length.limit,
            &self.paths,
        )
        .map_err(sorting_error)?;
        for item in sorted.iterator().map_err(sorting_error)? {
            let item = item.map_err(sorting_error)?;
            length.add(&mut added, item).map_err(sorting_error)?;
        }
        sorted.cleanup();
        for item in added.iterator().map_err(sorting_error)? {
            self.push(item.map_err(sorting_error)?)?;
        }
        added.cleanup();
        Ok(())
    }
    fn doneAdding(&mut self) -> Outcome<()> {
        self.standard.doneAdding().map_err(sorting_error)
    }
    // Equivalence: EQP-PAIRED-FRAGMENTS
    /// Drops fragments that cannot lead to a mark. The caller ensures that there
    /// are no barcodes and no flow mode.
    fn prune_paired_fragments(&mut self) {
        if self.java_runs || self.codec.barcoded {
            return;
        }
        self.standard.retain_in_memory(|rows| {
            if rows.len() < 8192 {
                return None;
            }
            let slot = |r: &Record| {
                let p = base_end(r).read1_coordinate as u16;
                (usize::from(p >> 6), 1_u64 << (p & 63))
            };
            let mut occupied = Box::new([0_u64; 1024]);
            // Keep at least one complete group. Picard deliberately reuses
            // the last pair chunk when the original fragment stream is empty.
            let (i, bit) = slot(&rows[0]);
            occupied[i] |= bit;
            let mut singles = 0;
            for row in rows {
                if !base_end(row).isPaired() {
                    singles += 1;
                    if singles > rows.len() / 16 {
                        return None;
                    }
                    let (i, bit) = slot(row);
                    occupied[i] |= bit;
                }
            }
            Some(move |r: &Record| {
                let (i, bit) = slot(r);
                occupied[i] & bit != 0
            })
        });
    }

    fn iterator(&mut self) -> Outcome<EndStream<'_>> {
        Ok(Box::new(self.standard.iterator().map_err(sorting_error)?))
    }
    fn cleanup(&mut self) {
        self.standard.cleanup();
    }
}

type MemberSorter = SortingCollection<Member, SpillMember, fn(&Member, &Member) -> i32>;

// Equivalence: EQP-READ-ENDS-SORTER
/// The codecs of the port. An entry with barcodes also keeps
/// `duplicate_set_size`, which Java's reader drops and `EndSorter` needs.
#[derive(Clone)]
struct SpillEnds {
    barcoded: bool,
    force: bool,
}
impl SpillEnds {
    /// Whether Java misreads its own temporary files. It writes read 2 of every
    /// entry if `force` is set, but reads the file with a new barcode codec,
    /// for which `force` is not set.
    fn loses_mates(&self) -> bool {
        self.barcoded && self.force
    }
    fn codec(&self) -> EndCodec<'_> {
        if self.barcoded {
            let mut c = BarcodeCodec::default();
            if self.force {
                c.setForceSerialization();
            }
            EndCodec::Barcoded(c)
        } else {
            let mut c = PlainCodec::default();
            if self.force {
                c.setForceSerialization();
            }
            EndCodec::Plain(c)
        }
    }
}
impl SortingCollectionCodec<Record> for SpillEnds {
    fn encode(&mut self, value: &Record, stream: &mut dyn Write) -> io::Result<()> {
        match (self.codec(), value) {
            (EndCodec::Plain(mut c), record) => {
                c.setOutputStream(stream);
                c.encode(base_end(record)).map_err(io::Error::other)
            }
            (EndCodec::Barcoded(mut c), Record::Barcoded(record)) => {
                c.setOutputStream(stream);
                c.encode(record).map_err(io::Error::other)?;
                if self.loses_mates() {
                    return Ok(());
                }
                stream.write_all(&record.duplicate_set_size.to_be_bytes())
            }
            (EndCodec::Barcoded(mut c), Record::Plain(record)) => {
                c.setOutputStream(stream);
                c.encode(record).map_err(io::Error::other)
            }
        }
    }
    fn decode(&mut self, stream: &mut dyn Read) -> io::Result<Option<Record>> {
        if let EndCodec::Plain(mut c) = self.codec() {
            c.setInputStream(stream);
            let end = c.decode().map_err(io::Error::other)?;
            return Ok(end.map(Record::Plain));
        }
        let mut c = BarcodeCodec::default();
        c.setInputStream(stream);
        let mut end = c.decode().map_err(io::Error::other)?;
        if let Some(end) = &mut end
            && !self.loses_mates()
        {
            let mut size = [0; 4];
            stream.read_exact(&mut size)?;
            end.duplicate_set_size = i32::from_be_bytes(size);
        }
        Ok(end.map(Record::Barcoded))
    }
}
#[derive(Clone)]
struct SpillMember;
impl SortingCollectionCodec<Member> for SpillMember {
    fn encode(&mut self, value: &Member, stream: &mut dyn Write) -> io::Result<()> {
        let mut c = RepresentativeReadIndexerCodec::default();
        c.setOutputStream(stream);
        c.encode(value).map_err(io::Error::other)
    }
    fn decode(&mut self, stream: &mut dyn Read) -> io::Result<Option<Member>> {
        let mut c = RepresentativeReadIndexerCodec::default();
        c.setInputStream(stream);
        c.decode().map_err(io::Error::other)
    }
}
// Equivalence: EQP-READ-ENDS-SORTER
fn compare_ends(a: &Record, b: &Record) -> i32 {
    // A collection and all its runs have one fixed record representation.
    // Plain records need neither barcode casts nor a fallible comparison.
    if let (Record::Plain(l), Record::Plain(r)) = (a, b) {
        return ReadEndsMDComparator::compare_positions(
            l,
            r,
            i32::from(l.library_id) - i32::from(r.library_id),
        );
    }
    ReadEndsMDComparator::new(matches!(a, Record::Barcoded(_)))
        .compare(a, b)
        .expect("homogeneous read-end sorter")
}
/// The input index of the record that completed this entry.
fn input_index(end: &Plain) -> i64 {
    end.read1_index_in_file.max(end.read2_index_in_file)
}
fn compare_members(a: &Member, b: &Member) -> i32 {
    a.read_index_in_file.cmp(&b.read_index_in_file) as i32
}

fn best_index(chunk: &[Record]) -> Option<usize> {
    // Keep the first record on a tie, including when every score is negative.
    let mut best = None;
    for (i, r) in chunk.iter().enumerate() {
        if best.is_none_or(|j: usize| base_end(r).score > base_end(&chunk[j]).score) {
            best = Some(i)
        }
    }
    best
}
impl MarkDuplicates {
    // Equivalence: EQP-SORT-USERS
    pub fn sortIndicesForDuplicates(&mut self, optical: bool) -> Outcome<()> {
        let width = if self.tag_duplicate_set_members {
            16
        } else {
            SortingLongCollection::SIZEOF
        };
        let formula = |memory| {
            let limit = ((memory as f64 * 0.25 / f64::from(width)) as i32).min(i32::MAX - 32);
            if optical {
                // Picard does the division inside the parentheses with integer arithmetic.
                limit / ((width + SortingLongCollection::SIZEOF) / width)
            } else {
                limit
            }
        };
        let limit = run_length(formula);
        if optical {
            self.optical_duplicate_indexes =
                Some(SortingLongCollection::new(limit, &self.tmp_dirs).map_err(sorting_error)?);
        }
        log(CLASS).info([format!(
            "Will retain up to {} duplicate indices before spilling to disk.",
            formula(max_memory())
        )]);
        self.duplicate_indexes =
            Some(SortingLongCollection::new(limit, &self.tmp_dirs).map_err(sorting_error)?);
        if self.tag_duplicate_set_members {
            // In queryname order the pairs of one read name share their index, but they
            // can belong to different sets. The first entry decides about DI and DS.
            let limit = if self.indexes_by_name {
                run_length_for_ties(formula)
            } else {
                limit
            };
            self.representative_read_indices_for_duplicates = Some(
                MemberSorter::newInstanceFromPaths(
                    SpillMember,
                    compare_members,
                    limit,
                    &self.tmp_dirs,
                )
                .map_err(sorting_error)?,
            );
        }
        Ok(())
    }

    pub fn generateDuplicateIndexes(&mut self, use_barcodes: bool, optical: bool) -> Outcome<()> {
        self.sortIndicesForDuplicates(optical)?;
        let mut chunk = Vec::with_capacity(200);
        let mut pairs = self
            .pair_sort
            .take()
            .ok_or_else(|| null("this.pairSort is null"))?;
        let log = log(CLASS);
        log.info(["Traversing read pair information and detecting duplicates."]);
        for next in pairs.iterator()? {
            let next = next.map_err(sorting_error)?;
            if let Some(first) = chunk.first()
                && !self.areComparableForDuplicates(first, &next, true, use_barcodes)?
            {
                self.handleChunk(&mut chunk)?;
                chunk.clear();
            }
            chunk.push(next);
        }
        self.handleChunk(&mut chunk)?;
        pairs.cleanup();

        log.info(["Traversing fragment information and detecting duplicates."]);

        let mut fragments = self
            .frag_sort
            .take()
            .ok_or_else(|| null("this.fragSort is null"))?;
        if !use_barcodes && !self.flow_arguments.FLOW_MODE {
            fragments.prune_paired_fragments();
        }
        let (mut has_pairs, mut has_frags) = (false, false);
        let mut first_fragment = true;
        for next in fragments.iterator()? {
            let next = next.map_err(sorting_error)?;
            if first_fragment
                || !self.areComparableForDuplicates(&chunk[0], &next, false, use_barcodes)?
            {
                if chunk.len() > 1 && has_frags {
                    self.markDuplicateFragments(&chunk, has_pairs)?
                }
                first_fragment = false;
                chunk.clear();
                has_pairs = false;
                has_frags = false;
            }
            let paired = base_end(&next).isPaired();
            has_pairs |= paired;
            has_frags |= !paired;
            chunk.push(next);
        }
        // The final call is unconditional in the original, including an empty stream.
        self.markDuplicateFragments(&chunk, has_pairs)?;
        fragments.cleanup();
        log.info(["Sorting list of duplicate records."]);
        self.finish_indices()
    }
    fn finish_indices(&mut self) -> Outcome<()> {
        self.duplicate_indexes
            .as_mut()
            .ok_or_else(|| null("this.duplicateIndexes is null"))?
            .doneAddingStartIteration()
            .map_err(sorting_error)?;
        if let Some(optical) = &mut self.optical_duplicate_indexes {
            optical.doneAddingStartIteration().map_err(sorting_error)?
        }
        if self.tag_duplicate_set_members {
            self.representative_read_indices_for_duplicates
                .as_mut()
                .ok_or_else(|| null("this.representativeReadIndicesForDuplicates is null"))?
                .doneAdding()
                .map_err(sorting_error)?;
        }
        Ok(())
    }
    pub fn handleChunk(&mut self, chunk: &mut [Record]) -> Outcome<()> {
        if chunk.len() > 1 {
            self.markDuplicatePairs(chunk)?;
            if self.tag_duplicate_set_members {
                self.addRepresentativeReadIndex(chunk)?
            }
        } else if chunk.len() == 1 {
            Shared::addSingletonToCount(
                self.library_id_generator
                    .as_mut()
                    .ok_or_else(|| null("this.libraryIdGenerator is null"))?,
            );
        }
        Ok(())
    }
    fn addRepresentativeReadOfDuplicateSet(
        &mut self,
        representative: i64,
        size: i32,
        index: i64,
    ) -> Outcome<()> {
        let item = Member {
            read_index_in_file: index as i32,
            representative_read_index_in_file: representative as i32,
            set_size: size,
        };
        self.representative_read_indices_for_duplicates
            .as_mut()
            .ok_or_else(|| null("this.representativeReadIndicesForDuplicates is null"))?
            .add(item)
            .map_err(sorting_error)
    }
    fn addRepresentativeReadIndex(&mut self, chunk: &[Record]) -> Outcome<()> {
        let Some(keeper) = best_index(chunk) else {
            return Ok(());
        };
        let best = base_end(&chunk[keeper]).read1_index_in_file;
        for end in chunk.iter().map(base_end) {
            self.addRepresentativeReadOfDuplicateSet(
                best,
                chunk.len() as i32,
                end.read1_index_in_file,
            )?;
            if end.read1_index_in_file != end.read2_index_in_file {
                self.addRepresentativeReadOfDuplicateSet(
                    best,
                    chunk.len() as i32,
                    end.read2_index_in_file,
                )?;
            }
        }
        Ok(())
    }
    fn markDuplicatePairs(&mut self, chunk: &mut [Record]) -> Outcome<()> {
        let keeper = best_index(chunk);
        if self
            .optical_duplicate_finder
            .parser
            .read_name_regex
            .is_some()
        {
            let mut locations: Vec<_> = chunk.iter().map(|r| base_end(r).ends).collect();
            Shared::trackOpticalDuplicates(
                &mut locations,
                keeper,
                &self.optical_duplicate_finder,
                self.library_id_generator
                    .as_mut()
                    .ok_or_else(|| null("this.libraryIdGenerator is null"))?,
                &|| keeper.map_or_else(String::new, |i| base_end(&chunk[i]).toString()),
            )?;
            for (r, location) in chunk.iter_mut().zip(locations) {
                base_end_mut(r).is_optical_duplicate = location.is_optical_duplicate
            }
        }
        for (i, end) in chunk.iter().map(base_end).enumerate() {
            if Some(i) == keeper {
                continue;
            }
            let (one, two) = (end.read1_index_in_file, end.read2_index_in_file);
            self.addIndexAsDuplicate(one)?;
            if two != one {
                self.addIndexAsDuplicate(two)?
            }
            if end.is_optical_duplicate
                && let Some(optical) = &mut self.optical_duplicate_indexes
            {
                optical.add(one).map_err(sorting_error)?;
                if two != one {
                    optical.add(two).map_err(sorting_error)?
                }
            }
        }
        Ok(())
    }
    pub fn markDuplicateFragments(
        &mut self,
        chunk: &[Record],
        contains_pairs: bool,
    ) -> Outcome<()> {
        let keeper = if contains_pairs {
            None
        } else {
            best_index(chunk)
        };
        for (i, end) in chunk.iter().map(base_end).enumerate() {
            if Some(i) != keeper && !(contains_pairs && end.isPaired()) {
                self.addIndexAsDuplicate(end.read1_index_in_file)?;
            }
        }
        Ok(())
    }
}
fn base_end_mut(record: &mut Record) -> &mut Plain {
    match record {
        Record::Plain(x) => x,
        Record::Barcoded(x) => x,
    }
}

impl MarkDuplicates {
    // Equivalence: EQP-COMPACT-READ-ENDS
    fn buildSortedReadEndLists(&mut self, barcodes: bool) -> NativeResult<()> {
        let size = if barcodes {
            Barcoded::getSizeOf()
        } else {
            Plain::getSizeOf()
        };
        self.io.max_records =
            Some(((max_memory() / i64::from(size)) as i32 / 2).min(i32::MAX - 32));
        let ratio = self.sorting_collection_size_ratio;
        let length = RunLength::new(|memory| {
            ((memory as f64 * ratio / f64::from(size)) as i32).min(i32::MAX - 32)
        });
        let log = log(CLASS);
        log.info([format!(
            "Will retain up to {} data points before spilling to disk.",
            length.limit
        )]);
        let codec = || SpillEnds {
            barcoded: barcodes,
            force: self.flow_arguments.FLOW_USE_END_IN_UNPAIRED_READS,
        };
        // Fragments are marked by index only, but a pair can be the keeper among equal ones.
        let mut pairs = EndSorter::new(codec(), length.clone(), &self.tmp_dirs, true)?;
        let mut fragments = EndSorter::new(codec(), length.clone(), &self.tmp_dirs, false)?;
        let mut owners = InputReaders::default();
        let input = self.shared.open_first_pass(&mut owners)?;
        let header = input.header;
        let order = header.getSortOrder();
        self.indexes_by_name = order == SortOrder::queryname;
        let mut memory = MemoryMap::default();
        let mut disk = if order == SortOrder::queryname {
            None
        } else {
            Some(DiskMap::new(self.max_file_handles, codec().codec())?)
        };
        let flow = self.flow_arguments.FLOW_MODE;
        self.library_id_generator
            .get_or_insert_with(|| LibraryIdGenerator::withFlowMetrics(&header, flow));
        let project = !flow
            && !barcodes
            && order == SortOrder::coordinate
            && self.scoring == Some(ScoringStrategy::SUM_OF_BASE_QUALITIES);
        let mut records = input.iterator.into_read_ends(project);
        let mut index = 0i64;
        let mut duplicate_index = i64::MAX;
        let mut previous = None;
        let mut programs = HashSet::new();
        let mut progress = progress_logger(CLASS, 1_000_000, "Read", "records");
        let tracking = |pending: &dyn EndMap<Record>| {
            log.info([format!(
                "Tracking {} as yet unmatched pairs. {} records in RAM.",
                pending.size(),
                pending.sizeInRam()
            )]);
        };
        let mut pair_key = String::new();
        while records.hasNext() {
            let Some(row) = records.next() else { break };
            let mut rec = match row? {
                ReadEndInput::Full(record) => *record,
                // See EQP-COMPACT-READ-ENDS.
                ReadEndInput::Compact(r) => {
                    #[cfg(test)]
                    tests::COMPACT.with(|n| n.set(n.get() + 1));
                    let pg = r.program.as_deref();
                    if self.shared.program_record_id.is_some()
                        && self
                            .shared
                            .pg_ids_seen
                            .last()
                            .is_none_or(|x| x.as_deref() != pg)
                        && programs.insert(pg.map(str::to_owned))
                    {
                        self.shared.pg_ids_seen.push(pg.map(str::to_owned));
                    }
                    let (id, name) = r.key.split_at(r.group_len);
                    let shown_name = (progress.untilReport() == 1).then(|| name.to_owned());
                    let mut end = Plain::new();
                    end.read1_reference_index = r.reference;
                    end.read2_reference_index = r.reference;
                    end.read1_coordinate = r.coordinate;
                    end.read1_index_in_file = index;
                    end.orientation = if r.reverse { ReadEnds::R } else { ReadEnds::F };
                    end.score = r.score;
                    end.library_id = self
                        .library_id_generator
                        .as_mut()
                        .ok_or_else(|| null("this.libraryIdGenerator is null"))?
                        .id_for_group(Some(id));
                    if self
                        .optical_duplicate_finder
                        .parser
                        .addLocationInformation(name, &mut end)?
                    {
                        let groups = header.getReadGroups();
                        end.read_group = groups
                            .iter()
                            .position(|g| g.getReadGroupId() == Some(id))
                            .unwrap_or(groups.len())
                            as i16;
                    }
                    let fragment = Record::Plain(end);
                    let single = fragment.clone();
                    fragments.add(fragment)?;
                    let map = disk.as_mut().expect("coordinate pair map");
                    if let Some(mut ends) = map.remove_prepared(r.reference, &r.key)? {
                        let negative = base_end(&ends).orientation == ReadEnds::R;
                        base_end_mut(&mut ends).orientation_for_optical_duplicates = if r.first {
                            ReadEnds::getOrientationByte(r.reverse, negative)
                        } else {
                            ReadEnds::getOrientationByte(negative, r.reverse)
                        };
                        Self::finish_pair(
                            &mut ends,
                            index,
                            r.reference,
                            r.coordinate,
                            r.score,
                            r.reverse,
                            negative,
                        );
                        pairs.add(ends)?;
                    } else {
                        map.put(r.reference, r.key, single)?;
                    }
                    index = index.wrapping_add(1);
                    let chrom = header
                        .getSequenceByIndex(r.reference)
                        .and_then(|sequence| sequence.getSequenceName());
                    if progress.recordNamed(chrom, r.alignment_start, shown_name.as_deref()) {
                        tracking(map);
                    }
                    continue;
                }
            };
            // The ordinary first pass only consults RG and PG. Short,
            // validated scalar lists need no allocated tag nodes here.
            let ids = if flow || barcodes {
                None
            } else {
                rec.pending_group_and_program()
            };
            #[cfg(test)]
            if rec.getVariableBinaryRepresentation().is_some() {
                tests::PACKED.with(|n| n.set(n.get() + 1));
            }
            if self.shared.program_record_id.is_some() {
                let pg = match ids {
                    Some((_, pg)) => pg,
                    None => rec.getStringAttribute(SAMTag::PG)?,
                };
                if self
                    .shared
                    .pg_ids_seen
                    .last()
                    .is_none_or(|x| x.as_deref() != pg)
                    && programs.insert(pg.map(str::to_owned))
                {
                    self.shared.pg_ids_seen.push(pg.map(str::to_owned));
                }
            }
            if order == SortOrder::queryname {
                let name = read_name(&rec)?;
                if Some(name) != previous.as_deref() {
                    name.clone_into(previous.get_or_insert_with(String::new));
                    duplicate_index = index
                }
            }
            if rec.getReadUnmappedFlag() {
                if rec.getReferenceIndex()? == -1 && order == SortOrder::coordinate {
                    break;
                }
            } else if !rec.isSecondaryOrSupplementary() {
                let idx = if order == SortOrder::queryname {
                    duplicate_index
                } else {
                    index
                };
                if flow {
                    // The flow helper rejects mapped pairs before returning a fragment.
                    let mut context = FlowContext::new(self);
                    let mut helper = MarkDuplicatesForFlowHelper::new(&mut context)?;
                    let shared = Rc::new(RefCell::new(rec));
                    let end = helper
                        .buildReadEnds(Some(&header), idx, Some(shared.clone()), barcodes)?
                        .ok_or_else(|| null("fragmentEnd is null"))?;
                    fragments.add(Rc::unwrap_or_clone(end).into_inner())?;
                    rec = Rc::unwrap_or_clone(shared).into_inner();
                } else {
                    let fragment = self.buildReadEnds(
                        Some(&header),
                        idx,
                        &rec,
                        barcodes,
                        ids.map(|(group, _)| group),
                    )?;
                    let mate_ref = base_end(&fragment).read2_reference_index;
                    let mate_pos = base_end(&fragment).read1_coordinate;
                    let paired = rec.getReadPairedFlag() && !rec.getMateUnmappedFlag()?;
                    let pending = paired.then(|| fragment.clone());
                    fragments.add(fragment)?;
                    if let Some(single) = pending {
                        let group=match ids {
                            Some((group,_)) => group.and_then(|id| rec.getHeader()?.getReadGroup(id)),
                            None => rec.getReadGroup()?,
                        }.ok_or_else(||null(r#"Cannot invoke "htsjdk.samtools.SAMReadGroupRecord.getReadGroupId()" because the return value of "htsjdk.samtools.SAMRecord.getReadGroup()" is null"#))?;
                        // Picard concatenates these without a separator. Retain the buffer
                        // on hits and transfer it to the map only for an unmatched mate.
                        let id = group.getReadGroupId().unwrap_or("null");
                        let name = rec.tryGetReadName()?.unwrap_or("null");
                        pair_key.clear();
                        pair_key.reserve_exact(id.len() + name.len());
                        pair_key.push_str(id);
                        pair_key.push_str(name);
                        let reference = rec.getReferenceIndex()?;
                        let mate = match &mut disk {
                            Some(map) => map.remove_prepared(reference, &pair_key)?,
                            None => memory.remove(reference, &pair_key)?,
                        };
                        if let Some(mut ends) = mate {
                            // buildReadEnds has already scored this exact record.
                            // Reuse that value instead of locking its transient map.
                            self.join_pair(
                                &mut ends,
                                &rec,
                                idx,
                                reference,
                                mate_pos,
                                base_end(&single).score,
                            )?;
                            pairs.add(ends)?;
                        } else {
                            let key = std::mem::take(&mut pair_key);
                            match &mut disk {
                                Some(map) => map.put(mate_ref, key, single)?,
                                None => memory.put(mate_ref, key, single)?,
                            }
                        }
                    }
                }
            }
            index = index.wrapping_add(1);
            if progress.record(&rec)? {
                if let Some(map) = &disk {
                    tracking(map);
                } else {
                    tracking(&memory);
                }
            }
        }
        log.info([format!(
            "Read {index} records. {} pairs never matched.",
            disk.as_ref().map_or_else(|| memory.size(), EndMap::size)
        )]);
        records.close();
        pairs.doneAdding()?;
        fragments.doneAdding()?;
        self.pair_sort = Some(pairs);
        self.frag_sort = Some(fragments);
        Ok(())
    }
    fn join_pair(
        &self,
        pair: &mut Record,
        rec: &SAMRecord,
        index: i64,
        reference: i32,
        coordinate: i32,
        score: i16,
    ) -> Outcome<()> {
        let first = rec.getFirstOfPairFlag().map_err(record_error)?;
        let reverse = rec.getReadNegativeStrandFlag();
        let negative = base_end(pair).orientation == ReadEnds::R;
        base_end_mut(pair).orientation_for_optical_duplicates = if first {
            ReadEnds::getOrientationByte(reverse, negative)
        } else {
            ReadEnds::getOrientationByte(negative, reverse)
        };
        if let Record::Barcoded(b) = pair {
            if first {
                b.read_one_barcode = self.getReadOneBarcodeValue(rec)?
            } else {
                b.read_two_barcode = self.getReadTwoBarcodeValue(rec)?
            }
        }
        Self::finish_pair(pair, index, reference, coordinate, score, reverse, negative);
        Ok(())
    }
    // Equivalence: EQP-COMPACT-READ-ENDS
    fn finish_pair(
        pair: &mut Record,
        index: i64,
        reference: i32,
        coordinate: i32,
        score: i16,
        reverse: bool,
        negative: bool,
    ) {
        let e = base_end_mut(pair);
        let original = (e.read1_reference_index, e.read1_coordinate);
        if (reference, coordinate) >= original {
            e.read2_reference_index = reference;
            e.read2_coordinate = coordinate;
            e.read2_index_in_file = index;
            e.orientation = ReadEnds::getOrientationByte(negative, reverse);
            if (reference, coordinate) == original && e.orientation == ReadEnds::RF {
                e.orientation = ReadEnds::FR
            }
        } else {
            e.read2_reference_index = e.read1_reference_index;
            e.read2_coordinate = e.read1_coordinate;
            e.read2_index_in_file = e.read1_index_in_file;
            e.read1_reference_index = reference;
            e.read1_coordinate = coordinate;
            e.read1_index_in_file = index;
            e.orientation = ReadEnds::getOrientationByte(reverse, negative);
        }
        base_end_mut(pair).score = base_end(pair).score.wrapping_add(score);
    }
}
fn read_name(rec: &SAMRecord) -> JResult<&str> {
    rec.tryGetReadName().map_err(record_error)?.ok_or_else(||null(r#"Cannot invoke "String.equals(Object)" because the return value of "htsjdk.samtools.SAMRecord.getReadName()" is null"#))
}

struct FlowContext<'a> {
    md: &'a mut MarkDuplicates,
    fragments: Option<EndStream<'a>>,
}
impl<'a> FlowContext<'a> {
    fn new(md: &'a mut MarkDuplicates) -> Self {
        Self {
            md,
            fragments: None,
        }
    }
}
impl MarkDuplicatesHelper for FlowContext<'_> {
    fn generateDuplicateIndexes(&mut self, barcodes: bool, optical: bool) -> Outcome<()> {
        self.md.generateDuplicateIndexes(barcodes, optical)
    }
    fn buildReadEnds(
        &mut self,
        h: Option<&SAMFileHeader>,
        i: i64,
        r: Option<Rc<RefCell<SAMRecord>>>,
        b: bool,
    ) -> Outcome<Option<SharedReadEnds>> {
        let rec=r.ok_or_else(||null(r#"Cannot invoke "htsjdk.samtools.SAMRecord.getReferenceIndex()" because "rec" is null"#))?;
        let out = self.md.buildReadEnds(h, i, &rec.borrow(), b, None)?;
        Ok(Some(Rc::new(RefCell::new(out))))
    }
    fn getReadDuplicateScore(
        &mut self,
        r: Option<Rc<RefCell<SAMRecord>>>,
        p: Option<SharedReadEnds>,
    ) -> JResult<i16> {
        let rec = r.ok_or_else(|| null("rec is null"))?;
        let end = p.as_ref().map(|e| e.borrow());
        self.md.getReadDuplicateScore(&rec.borrow(), end.as_deref())
    }
}
impl FlowHost for FlowContext<'_> {
    fn flow_arguments(&self) -> &MarkDuplicatesForFlowArgumentCollection {
        &self.md.flow_arguments
    }
    fn sort_indices_for_duplicates(&mut self, optical: bool) -> Outcome<()> {
        self.md.sortIndicesForDuplicates(optical)
    }
    fn pairs_have_next(&mut self) -> Outcome<bool> {
        let s = self
            .md
            .pair_sort
            .as_mut()
            .ok_or_else(|| null("this.pairSort is null"))?;
        Ok(s.iterator()?
            .next()
            .transpose()
            .map_err(sorting_error)?
            .is_some())
    }
    fn cleanup_pairs(&mut self) -> Outcome<()> {
        if let Some(mut s) = self.md.pair_sort.take() {
            s.cleanup()
        }
        Ok(())
    }
    fn next_fragment(&mut self) -> Outcome<Option<SharedReadEnds>> {
        let stream = self
            .fragments
            .as_mut()
            .ok_or_else(|| null("this.fragSort is null"))?;
        Ok(stream
            .next()
            .transpose()
            .map_err(sorting_error)?
            .map(|x| Rc::new(RefCell::new(x))))
    }
    fn mark_duplicate_fragments(&mut self, chunk: &[SharedReadEnds], pairs: bool) -> Outcome<()> {
        let items: Vec<_> = chunk.iter().map(|x| x.borrow().clone()).collect();
        self.md.markDuplicateFragments(&items, pairs)
    }
    fn cleanup_fragments(&mut self) -> Outcome<()> {
        self.fragments = None;
        Ok(())
    }
    fn finish_indices(&mut self) -> Outcome<()> {
        self.md.finish_indices()
    }
}

impl MarkDuplicates {
    fn reportMemoryStats(&self, stage: &str) {
        log(CLASS).info([stage, " ", &memory_stats()]);
    }
    // Equivalence: EQP-TAGS-IN-PLACE
    pub fn doWork(&mut self) -> NativeResult<i32> {
        IOUtil::assertInputsAreValid(&self.shared.inputs)?;
        IOUtil::assertFileIsWritable(&self.output)?;
        self.io.refuse_input(&self.shared.inputs, &self.output)?;
        IOUtil::assertFileIsWritable(&self.metrics)?;
        let barcodes = self.barcode_tag.is_some()
            || self.read_one_barcode_tag.is_some()
            || self.read_two_barcode_tag.is_some();
        let flow = self.flow_arguments.FLOW_MODE;
        if flow {
            MarkDuplicatesForFlowHelper::new(&mut FlowContext::new(self))?;
        }
        if self.tmp_dirs.is_empty() {
            self.tmp_dirs.push(std::env::temp_dir())
        }
        self.reportMemoryStats("Start of doWork");
        let log = log(CLASS);
        log.info(["Reading input file and constructing read end information."]);
        self.buildSortedReadEndLists(barcodes)?;
        self.reportMemoryStats("After buildSortedReadEndLists");
        const DT: i16 = i16::from_le_bytes(*b"DT");
        let tag = self.tagging_policy.as_deref() != Some("DontTag");
        let optical = self.remove_sequencing_duplicates || tag;
        if flow {
            let mut fragments = self
                .frag_sort
                .take()
                .ok_or_else(|| null("this.fragSort is null"))?;
            {
                let mut host = FlowContext::new(self);
                host.fragments = Some(fragments.iterator()?);
                MarkDuplicatesForFlowHelper::new(&mut host)?
                    .generateDuplicateIndexes(barcodes, optical)?;
            }
            fragments.cleanup();
        } else {
            self.generateDuplicateIndexes(barcodes, optical)?;
        }
        self.reportMemoryStats("After generateDuplicateIndexes");
        log.info([format!(
            "Marking {} records as duplicates.",
            self.num_duplicate_indices
        )]);
        if self
            .optical_duplicate_finder
            .parser
            .read_name_regex
            .is_none()
        {
            log.warn([NO_OPTICAL_DISCOVERY]);
        } else if let Some(libs) = &self.library_id_generator {
            log.info([format!(
                "Found {} optical duplicate clusters.",
                libs.getNumberOfOpticalDuplicateClusters()
            )]);
        }
        let mut owners = InputReaders::default();
        let input = self.shared.openInputs(false, &mut owners)?;
        let header = input.header;
        let mut records = input.iterator;
        let order = header.getSortOrder();
        let mut output = header.tryClone()?;
        log.info(["Reads are assumed to be ordered by: ", order.name()]);
        let assumed = self.shared.assume_sort_order;
        if assumed == Some(SortOrder::queryname) {
            output.setGroupOrder(GroupOrder::query);
            output.setSortOrder(SortOrder::unknown);
            log.info([
                "Output will not be re-sorted. Output header will state SO:unknown GO:query",
            ]);
        }
        if !matches!(
            assumed.unwrap_or(order),
            SortOrder::coordinate | SortOrder::queryname
        ) {
            let assumed = assumed.map_or("null", |x| x.name());
            return Err(Box::new(exceptions::error(
                "picard.PicardException",
                format!(
                    "This program requires input that are either coordinate or query sorted (according to the header, or at least ASSUME_SORT_ORDER and the content.) Found ASSUME_SORT_ORDER={assumed} and header sortorder={}",
                    order.name()
                ),
            )));
        }
        for comment in &self.comments {
            output.addComment(comment);
        }
        let programs = self.shared.getChainedPgIds(&mut output)?;
        let new_pg = programs
            .as_ref()
            .and_then(|m| m.get(&None))
            .map(String::as_str);
        // See EQP-TAGS-IN-PLACE.
        let direct_tags = self.clear_dt
            && self.add_pg_tag_to_reads
            && new_pg.is_some()
            && self.output.ends_with(".bam")
            && !flow
            && !barcodes
            && !self.tag_duplicate_set_members
            && order == SortOrder::coordinate;
        let stage_program = new_pg.filter(|pg| direct_tags && !tag && pg.len() <= 60);
        if let Some(pg) = new_pg.filter(|pg| direct_tags && pg.len() <= 60) {
            // An optional DT:Z:LB or DT:Z:SQ takes six additional bytes.
            records.reserve_output_tags((4 + pg.len() + if tag { 6 } else { 0 }).min(64));
        }
        let (io, path) = (self.io.clone(), self.output.clone());
        io.write_records(output.into(), &path, OnInputError::Close, |emit| {
            let mut progress = progress_logger(CLASS, 10_000_000, "Written", "records");
            let mut scratch = Vec::new();
            let mut index = 0i64;
            let mut opt = first_index(self.optical_duplicate_indexes.as_mut())?;
            let mut dup = first_index(self.duplicate_indexes.as_mut())?;
            let mut member = Member {
                read_index_in_file: -1,
                set_size: -1,
                representative_read_index_in_file: -1,
            };
            let mut members = if self.tag_duplicate_set_members {
                let mut iter = self
                    .representative_read_indices_for_duplicates
                    .as_mut()
                    .ok_or_else(|| null("this.representativeReadIndicesForDuplicates is null"))?
                    .iterator()?;
                if let Some(m) = iter.next() {
                    member = m?;
                }
                Some(iter)
            } else {
                None
            };
            let mut last_dup = None;
            let mut last_member = None;
            let libs = self
                .library_id_generator
                .as_mut()
                .ok_or_else(|| null("this.libraryIdGenerator is null"))?;
            let indexes = self
                .duplicate_indexes
                .as_mut()
                .ok_or_else(|| null("this.duplicateIndexes is null"))?;
            while records.hasNext() {
                let Some(row) = records.next() else { break };
                let mut rec = row?;
                // In DontTag mode only the program needs to be inserted.
                // Reuse the verified RG from that same tag walk.
                let staged =
                    stage_program.and_then(|pg| rec.try_stage_bam_program(pg, &mut scratch));
                let projected = if staged.is_some() {
                    staged
                } else if direct_tags {
                    rec.pending_group_and_program()
                        .and_then(|(rg, pg)| pg.is_none().then_some(rg))
                } else {
                    None
                };
                let can_prepare = projected.is_some();
                let mut metrics = if let Some(rg) = projected {
                    let name = LibraryIdGenerator::library_for_group(&header, rg);
                    let mut counters = libs.row(name, flow);
                    counters.addReadToLibraryMetrics(&rec)?;
                    counters
                } else {
                    Shared::addReadToLibraryMetrics(&rec, &header, libs, flow)?
                };
                dup =
                    Self::nextIndexIfNeeded(order, index, dup, last_dup.as_deref(), &rec, indexes)?;
                let is_duplicate = at_index(order, index, dup, &rec, last_dup.as_deref())?;
                rec.setDuplicateReadFlag(is_duplicate);
                if is_duplicate {
                    metrics.addDuplicateReadToMetrics(&rec)?
                }
                if let Some(ids) = &mut self.optical_duplicate_indexes {
                    opt =
                        Self::nextIndexIfNeeded(order, index, opt, last_dup.as_deref(), &rec, ids)?;
                }
                let is_optical = at_index(order, index, opt, &rec, last_dup.as_deref())?;
                let duplicate_tag = if tag
                    && is_duplicate
                    && (is_optical || self.tagging_policy.as_deref() == Some("All"))
                {
                    Some(
                        if is_optical {
                            DuplicateType::SEQUENCING
                        } else {
                            DuplicateType::LIBRARY
                        }
                        .code(),
                    )
                } else {
                    None
                };
                // A clean, single-operation BAM frame with no prior program
                // or duplicate tag can be updated in one ordered pass.
                let prepared = staged.is_some()
                    || can_prepare
                        && rec.try_insert_bam_strings_with_buffer(
                            &[(i16::from_le_bytes(*b"PG"), new_pg), (DT, duplicate_tag)],
                            &mut scratch,
                        );
                if !prepared {
                    if self.clear_dt {
                        rec.setAttribute(DT, None)?;
                    }
                    if let Some(code) = duplicate_tag {
                        rec.setAttribute(DT, SAMTagValue::String(code.into()))?;
                    }
                }
                if let Some(iter) = &mut members {
                    if index > i64::from(member.read_index_in_file)
                        && (order == SortOrder::coordinate
                            || Some(read_name(&rec)?) != last_member.as_deref())
                        && let Some(m) = iter.next()
                    {
                        member = m?;
                    }
                    if at_index(
                        order,
                        index,
                        i64::from(member.read_index_in_file),
                        &rec,
                        last_member.as_deref(),
                    )? && !rec.isSecondaryOrSupplementary()
                        && !rec.getReadUnmappedFlag()
                    {
                        rec.setAttribute(
                            "DI",
                            SAMTagValue::Integer(member.representative_read_index_in_file),
                        )?;
                        rec.setAttribute("DS", SAMTagValue::Integer(member.set_size))?;
                        if order != SortOrder::coordinate {
                            last_member = rec.tryGetReadName()?.map(str::to_owned);
                        }
                    }
                }
                if self.barcode_tag.is_some() {
                    UmiUtil::setMolecularIdentifier(
                        Some(&mut rec),
                        Some(""),
                        self.molecular_identifier_tag.as_deref(),
                        self.duplex_umi,
                    )?;
                }
                // Coordinate-sorted inputs advance solely by index. Keep name
                // tracking for every other sort order, including assumed orders.
                if is_duplicate && order != SortOrder::coordinate {
                    last_dup = rec.tryGetReadName()?.map(str::to_owned)
                }
                index = index.wrapping_add(1);
                if self.remove_duplicates && is_duplicate
                    || self.remove_sequencing_duplicates && is_optical
                {
                    continue;
                }
                if !prepared
                    && self.add_pg_tag_to_reads
                    && let Some(pg) = &programs
                {
                    let prior = rec.getStringAttribute(SAMTag::PG)?.map(str::to_owned);
                    rec.setAttribute(SAMTag::PG, pg.get(&prior).cloned().map(SAMTagValue::String))?;
                }
                progress.addAndRecord(rec, &mut *emit)?;
            }
            log.info(["Writing complete. Closing input iterator."]);
            records.close();
            log.info(["Duplicate Index cleanup."]);
            indexes.cleanup();
            drop(members);
            if let Some(reps) = &mut self.representative_read_indices_for_duplicates {
                log.info(["Representative read Index cleanup."]);
                reps.cleanup()
            }
            log.info(["Getting Memory Stats."]);
            self.reportMemoryStats("Before output close");
            Ok(())
        })?;
        log.info(["Closed outputs. Getting more Memory Stats."]);
        self.reportMemoryStats("After output close");
        let mut file = DuplicationMetricsFile::new();
        for h in self.headers.getHeaders() {
            file.addHeader(h.clone());
        }
        Shared::finalizeAndWriteMetrics(
            self.library_id_generator
                .as_mut()
                .ok_or_else(|| null("this.libraryIdGenerator is null"))?,
            &mut file,
            &self.metrics,
        )?;
        Ok(0)
    }
}
/// The native process has no JVM heap. Report the configured heap budget,
/// and how much of it remains after the current resident set.
pub(super) fn memory_stats() -> String {
    let total = max_memory();
    let rss = std::fs::read_to_string("/proc/self/status")
        .ok()
        .and_then(|s| {
            s.lines()
                .find_map(|line| line.strip_prefix("VmRSS:"))?
                .split_whitespace()
                .next()?
                .parse::<i64>()
                .ok()
        })
        .unwrap_or_default()
        .saturating_mul(1024);
    let free = total.saturating_sub(rss).max(0);
    format!("freeMemory: {free}; totalMemory: {total}; maxMemory: {total}")
}

fn first_index(ids: Option<&mut SortingLongCollection>) -> Result<i64, SortingError> {
    if let Some(ids) = ids
        && ids.hasNext()?
    {
        return ids.next();
    }
    Ok(i64::MAX)
}
fn at_index(
    order: SortOrder,
    index: i64,
    next: i64,
    rec: &SAMRecord,
    last: Option<&str>,
) -> Outcome<bool> {
    Ok(index == next
        || (order == SortOrder::queryname && index > next && Some(read_name(rec)?) == last))
}

#[cfg(test)]
mod tests {
    use super::*;

    thread_local! {
        /// How many records the first pass took in the compact form.
        pub(super) static COMPACT: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
        /// How many of the others the reader has not decoded completely.
        pub(super) static PACKED: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
    }

    #[test]
    fn casts_in_sort_order_precede_the_library_shortcut() {
        let a = Record::Plain(Plain::new());
        let mut b = Plain::new();
        b.library_id = 1;
        let b = Record::Plain(b);
        let m = MarkDuplicates::new();
        assert!(!m.areComparableForDuplicates(&a, &b, true, true).unwrap());
        assert_eq!(
            ReadEndsMDComparator::new(true)
                .compare(&a, &b)
                .unwrap_err()
                .class,
            "java.lang.ClassCastException"
        );
        assert_eq!(
            ReadEndsMDComparator::new(false).compare(&a, &b).unwrap(),
            -1
        );
    }

    #[test]
    fn barcode_and_file_index_compare_while_coordinates_wrap() {
        let mut a = Barcoded::new();
        let mut b = Barcoded::new();
        a.barcode = i32::MAX;
        b.barcode = -1;
        a.read1_coordinate = i32::MAX;
        b.read1_coordinate = -1;
        a.read1_index_in_file = i64::MIN;
        b.read1_index_in_file = i64::MAX;
        let cmp = |x: &Barcoded, y: &Barcoded| {
            ReadEndsMDComparator::new(true)
                .compare(&Record::Barcoded(x.clone()), &Record::Barcoded(y.clone()))
                .unwrap()
        };
        assert_eq!(cmp(&a, &b), 1);
        a.barcode = b.barcode;
        assert_eq!(cmp(&a, &b), i32::MIN);
        a.read1_coordinate = b.read1_coordinate;
        assert_eq!(cmp(&a, &b), -1);
    }

    #[test]
    fn queryname_advances_at_most_one_index_for_a_new_name() {
        let mut rec = SAMRecord::new(None);
        rec.setReadName("same");
        let mut ids = SortingLongCollection::new(8, [std::env::temp_dir()]).unwrap();
        for i in [3, 2] {
            ids.add(i).unwrap()
        }
        ids.doneAddingStartIteration().unwrap();
        let mut check = |order, last| {
            MarkDuplicates::nextIndexIfNeeded(order, 10, 1, last, &rec, &mut ids).unwrap()
        };
        assert_eq!(check(SortOrder::queryname, Some("same")), 1);
        assert_eq!(check(SortOrder::queryname, Some("other")), 2);
        assert_eq!(check(SortOrder::coordinate, Some("same")), 3);
        assert_eq!(check(SortOrder::coordinate, None), i64::MAX);
    }

    /// 300 entries. From entry `wild` on, x takes values whose differences do
    /// not fit into an int. `shared` entries have the same input index.
    fn ends(wild: usize, shared: i64, barcoded: bool, seed: u32) -> Vec<Record> {
        let mut state = seed;
        let mut random = |n: u32| {
            state = state.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
            (state >> 16) % n
        };
        (0..300)
            .map(|i| {
                let mut end = Plain::new();
                end.read1_index_in_file = i as i64 / shared;
                end.x = random(5) as i32;
                if i >= wild {
                    end.x = [-2_000_000_000, 1_500_000_000, 900_000_000][random(3) as usize];
                }
                end.score = i as i16;
                if barcoded {
                    return Record::Barcoded(Barcoded::from_read(&end));
                }
                Record::Plain(end)
            })
            .collect()
    }

    #[test]
    fn length_of_runs_does_not_change_the_order_of_read_ends() {
        let scores = |stream: EndStream<'_>| -> Vec<i16> {
            stream.map(|r| base_end(&r.unwrap()).score).collect()
        };
        // Java's sort rejects an inconsistent order only in longer runs.
        let limit = 24;
        let paths = [std::env::temp_dir()];
        for (barcoded, shared, seed) in [
            (false, 1, 1),
            (false, 3, 2),
            (false, 3, 3),
            (true, 1, 4),
            (true, 3, 5),
            (true, 3, 6),
        ] {
            for wild in [0, 1, 5, 20, 23, 24, 25, 40, 48, 49, 200, 300] {
                let items = ends(wild, shared, barcoded, seed);
                let sorter = |length| {
                    let codec = SpillEnds {
                        barcoded,
                        force: false,
                    };
                    EndSorter::new(codec, RunLength::with_length(limit, length), &paths, false)
                        .unwrap()
                };
                let mut java = sorter(limit);
                java.restart(true).unwrap();
                for item in &items {
                    java.push(item.clone()).unwrap();
                }
                java.doneAdding().unwrap();
                let expected = scores(java.iterator().unwrap());
                for length in [1, 5, 8, 23, limit] {
                    let mut sorter = sorter(length);
                    for item in &items {
                        sorter.add(item.clone()).unwrap();
                    }
                    assert_eq!(sorter.java_runs, wild < 300);
                    sorter.doneAdding().unwrap();
                    assert_eq!(
                        scores(sorter.iterator().unwrap()),
                        expected,
                        "barcoded={barcoded} shared={shared} wild={wild} length={length}"
                    );
                    sorter.cleanup();
                }
            }
        }
    }

    /// Java sorts a run once. If the process may use three or more CPUs, a second sort would
    /// move equal entries again.
    #[test]
    fn a_long_run_is_written_in_the_order_of_one_sort() {
        let score = |r: &Record| base_end(r).score;
        // `ends` gives up to 300 entries. Repeat them with other scores.
        let items: Vec<_> = (0..100)
            .flat_map(|round| {
                let mut part = ends(200, 3, false, 7);
                for (i, end) in part.iter_mut().enumerate() {
                    let end = base_end_mut(end);
                    end.score = (round * 300 + i) as i16;
                    // The differences fit into an int, but not those to entries of other runs.
                    end.x /= 2;
                }
                part
            })
            .collect();
        let codec = SpillEnds {
            barcoded: false,
            force: false,
        };
        let limit = items.len() as i32;
        let paths = [std::env::temp_dir()];
        let scores = |spill: bool| {
            let length = RunLength::with_length(limit, limit);
            let mut sorter = EndSorter::new(codec.clone(), length, &paths, false).unwrap();
            sorter.restart(true).unwrap();
            for item in items.clone() {
                sorter.push(item).unwrap();
            }
            if spill {
                sorter.standard.spillToDisk().unwrap();
            }
            sorter.doneAdding().unwrap();
            let sorted = sorter.iterator().unwrap().map(|r| score(&r.unwrap()));
            sorted.collect::<Vec<_>>()
        };
        assert!(scores(true) == scores(false));
    }

    /// On three or more processors, equal pairs do not stay in the order of their addition.
    #[test]
    fn equal_pairs_have_the_order_of_picards_runs() {
        let paths = [std::env::temp_dir()];
        let codec = SpillEnds {
            barcoded: false,
            force: false,
        };
        // All entries from 5,000 on are equal.
        let items: Vec<_> = (0..30_000_i32)
            .map(|i| {
                let mut end = Plain::new();
                end.read1_index_in_file = i.min(5000).into();
                end.x = i.min(5000) % 7;
                end.score = i as i16;
                Record::Plain(end)
            })
            .collect();
        let limit = 20_000;
        let scores = |stream: EndStream<'_>| -> Vec<i16> {
            stream.map(|r| base_end(&r.unwrap()).score).collect()
        };
        let sorted = |length, ties| {
            let length = RunLength::with_length(limit, length);
            let mut sorter = EndSorter::new(codec.clone(), length, &paths, ties).unwrap();
            for item in &items {
                sorter.add(item.clone()).unwrap();
            }
            assert!(sorter.add(items[0].clone()).is_err(), "not in input order");
            sorter.doneAdding().unwrap();
            let sorted = scores(sorter.iterator().unwrap());
            sorter.cleanup();
            sorted
        };
        let mut picard =
            EndRuns::newInstanceFromPaths(codec.clone(), compare_ends as _, limit, &paths).unwrap();
        for item in &items {
            picard.add(item.clone()).unwrap();
        }
        let expected = scores(Box::new(picard.iterator().unwrap()));
        for length in [700, 9000, limit] {
            assert!(sorted(length, true) == expected, "length={length}");
            let stable = sorted(length, false);
            assert_eq!(stable == expected, java_processors() <= 2);
        }
    }

    /// 24,000 records of 1 to 2 MB: enough for the packed scan of a SILENT run. With `marked`
    /// nearly all of them have a PG, as after MergeBamAlignment or an earlier MarkDuplicates.
    fn write_marking_input(path: &str, marked: bool) -> NativeResult<()> {
        use ruhtsjdk::htsjdk::samtools::{SAMProgramRecord, SAMReadGroupRecord, SAMSequenceRecord};
        let mut state = 11_u32;
        let mut random = move |n: u32| {
            state = state.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
            (state >> 16) % n
        };
        let mut header = SAMFileHeader::new();
        header.setSortOrder(SortOrder::coordinate);
        for name in ["1", "2"] {
            header.addSequence(SAMSequenceRecord::new(name, 100_000)?)?;
        }
        for (id, library) in [("a", "x"), ("b", "x"), ("c", "y")] {
            let mut group = SAMReadGroupRecord::new(id);
            group.setLibrary(Some(library));
            group.setSample(Some("s"));
            header.addReadGroup(group)?;
        }
        header.addProgramRecord(SAMProgramRecord::new("bwa"))?;
        let header = std::sync::Arc::new(header);
        let mut writer = AlignmentIo::default().writer(header.clone(), false, path)?;
        for _ in 0..12_000 {
            // Few positions, so that there are many duplicates.
            let start = 1 + random(300) as i32 * 200;
            let name = format!(
                "m:1:{}:{}:{}",
                1101 + random(3),
                random(20_000),
                random(20_000)
            );
            let group = ["a", "b", "c"][random(3) as usize];
            let mate = [start, start + random(3) as i32 * 50];
            let other_reference = random(20) == 0;
            let unmapped = random(20) == 0;
            let reverse = [random(4) == 0, random(4) != 0];
            for end in 0..2 {
                let mut row = SAMRecord::new(header.clone());
                row.setReadName(name.as_str());
                let bases: String = (0..100)
                    .map(|_| ['A', 'C', 'G', 'T'][random(4) as usize])
                    .collect();
                row.setReadString(bases.as_str());
                row.setBaseQualities((0..100).map(|_| random(41) as u8).collect::<Vec<_>>());
                row.setReadPairedFlag(true);
                row.setFirstOfPairFlag(end == 0);
                row.setSecondOfPairFlag(end == 1);
                let reference = |end| i32::from(end == 1 && other_reference);
                row.setReferenceIndex(reference(end))?;
                row.setMateReferenceIndex(reference(1 - end))?;
                row.setAlignmentStart(mate[end]);
                row.setMateAlignmentStart(mate[1 - end]);
                if unmapped && end == 1 {
                    row.setReadUnmappedFlag(true);
                    row.setReferenceIndex(reference(0))?;
                    row.setAlignmentStart(mate[0]);
                } else {
                    row.setMappingQuality(60);
                    // Most rows have the one CIGAR that the compact form takes.
                    row.setCigarString(match random(12) {
                        0 => "10S90M",
                        1 => "50M2I48M",
                        2 => "95M5S",
                        _ => "100M",
                    });
                    row.setReadNegativeStrandFlag(reverse[end]);
                }
                row.setMateUnmappedFlag(unmapped && end == 0);
                row.setMateNegativeStrandFlag(reverse[1 - end] && !(unmapped && end == 0));
                row.setReadFailsVendorQualityCheckFlag(random(30) == 0);
                row.setAttribute("RG", SAMTagValue::String(group.into()))?;
                row.setAttribute("NM", SAMTagValue::Integer(random(300) as i32))?;
                if marked {
                    // An empty name and one that the header does not have are ordinary values.
                    let program = ["", "gone", "bwa", "bwa", "bwa", "bwa"][random(6) as usize];
                    row.setAttribute("PG", SAMTagValue::String(program.into()))?;
                }
                // Each of these makes the reader or the tag edit refuse the row.
                match random(10) {
                    0 => row.setAttribute("PG", SAMTagValue::String("bwa".into()))?,
                    1 => row.setAttribute("DT", SAMTagValue::String("LB".into()))?,
                    2 => row.setAttribute("XI", SAMTagValue::Integer(70_000))?,
                    3 => row.setAttribute("ZZ", SAMTagValue::String("last".into()))?,
                    _ => {}
                }
                writer.addAlignment(row)?;
            }
        }
        writer.close()?;
        Ok(())
    }

    #[test]
    fn short_cuts_of_the_first_pass_change_nothing() {
        use ValidationStringency::{LENIENT, SILENT, STRICT};
        let dir = std::env::temp_dir().join(format!("rupicard-mark-{}", std::process::id()));
        std::fs::create_dir(&dir).unwrap();
        let path = |name: &str| dir.join(name).to_str().unwrap().to_owned();
        // Runs of 5,000 read ends, which are spilled and therefore not pruned.
        let spilling = 5000.0 * f64::from(Plain::getSizeOf()) / max_memory() as f64;
        for (input, policy) in [
            ("in.bam", "DontTag"),
            ("in.bam", "All"),
            ("marked.bam", "DontTag"),
            ("marked.bam", "All"),
        ] {
            write_marking_input(&path(input), input == "marked.bam").unwrap();
            assert!(std::fs::metadata(path(input)).unwrap().len() > 1 << 20);
            let run = |stringency: ValidationStringency, ratio, ordinary: bool| {
                COMPACT.set(0);
                PACKED.set(0);
                let mut job = MarkDuplicates::new();
                // With an assumed order the first pass has the ordinary reader.
                job.shared.assume_sort_order = ordinary.then_some(SortOrder::coordinate);
                job.shared.inputs = vec![path(input)];
                job.shared.stringency = Some(stringency);
                job.io.policy = stringency.to_string();
                job.output = path("out.bam");
                job.metrics = path("metrics.txt");
                job.tagging_policy = Some(policy.into());
                job.sorting_collection_size_ratio = ratio;
                assert_eq!(job.doWork().unwrap(), 0);
                assert!(job.num_duplicate_indices > 1000);
                let counts = (COMPACT.get(), PACKED.get());
                match stringency {
                    _ if ordinary => assert_eq!(counts, (0, 0), "{input}"),
                    SILENT => assert!(counts.0 > 12_000, "{input}: {counts:?} of 24,000"),
                    _ => assert!(counts.0 == 0 && counts.1 > 20_000, "{input}: {counts:?}"),
                }
                ["out.bam", "metrics.txt"].map(|name| {
                    let bytes = std::fs::read(path(name)).unwrap();
                    std::fs::remove_file(path(name)).unwrap();
                    bytes
                })
            };
            let expected = run(LENIENT, 0.25, true);
            for stringency in [SILENT, LENIENT, STRICT] {
                for ratio in [0.25, spilling] {
                    let found = run(stringency, ratio, false) == expected;
                    assert!(found, "{input}, {policy}, {stringency}, {ratio}");
                }
            }
        }
        std::fs::remove_dir_all(dir).unwrap();
    }
}
