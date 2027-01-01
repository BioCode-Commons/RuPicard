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
    helpers::hts_records::{AlignmentIo, OnInputError},
    picard::{
        cmdline::command_line_program::NativeResult,
        sam::util::representative_read_indexer::RepresentativeReadIndexer as Member,
    },
};
use ruhtsjdk::htsjdk::samtools::{
    BAMProgramEditor, DuplicateScoringStrategy, GroupOrder, ReadEndInput, SAMFileHeader, SAMRecord,
    SAMRecordError, SAMTag, SAMTagValue, SortOrder,
    metrics::MetricsFile,
    util::{
        IOUtil, Log, LogLevel, SortingCollection, SortingCollectionCodec, SortingError,
        SortingLongCollection,
    },
};
pub use ruhtsjdk::htsjdk::samtools::{ScoringStrategy, ValidationStringency};
use std::{
    cell::RefCell,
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

use rupicard_jdk::java::lang::throwable::{JResult, JavaException};

static LOG: std::sync::LazyLock<Log> =
    std::sync::LazyLock::new(|| Log::getInstance("picard.sam.markduplicates.MarkDuplicates"));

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
 Record::Barcoded(x)=>Ok(x),
 Record::Plain(_)=>Err(JavaException{class:"java.lang.ClassCastException", message:Some("class picard.sam.markduplicates.util.ReadEndsForMarkDuplicates cannot be cast to class picard.sam.markduplicates.util.ReadEndsForMarkDuplicatesWithBarcodes (picard.sam.markduplicates.util.ReadEndsForMarkDuplicates and picard.sam.markduplicates.util.ReadEndsForMarkDuplicatesWithBarcodes are in unnamed module of loader 'app')".into())}),
 }
}

fn missing(detail: &str) -> JavaException {
    JavaException {
        class: "java.lang.NullPointerException",
        message: Some(detail.into()),
    }
}
fn record_error(e: SAMRecordError) -> JavaException {
    JavaException {
        class: e.className(),
        message: e.getMessageOrNull().map(Into::into),
    }
}
fn sorting_error(e: SortingError) -> JavaException {
    JavaException {
        class: e.className(),
        message: e.getMessage().map(Into::into),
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
    pub max_memory: i64,
    pair_sort: Option<EndSorter>,
    frag_sort: Option<EndSorter>,
    representative_read_indices_for_duplicates: Option<MemberSorter>,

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
            max_memory: 1 << 30,
            pair_sort: None,
            frag_sort: None,
            representative_read_indices_for_duplicates: None,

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
        self.library_id_generator.as_ref().map(LibraryIdGenerator::getNumberOfOpticalDuplicateClusters).ok_or_else(||missing(r#"Cannot invoke "picard.sam.markduplicates.util.LibraryIdGenerator.getOpticalDuplicatesByLibraryIdMap()" because "this.libraryIdGenerator" is null"#))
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
        let strategy=self.scoring.ok_or_else(||missing(r#"Cannot invoke "htsjdk.samtools.DuplicateScoringStrategy$ScoringStrategy.ordinal()" because "scoringStrategy" is null"#))?;
        DuplicateScoringStrategy::computeDuplicateScore(r, strategy).map_err(record_error)
    }
    pub fn buildReadEnds(
        &mut self,
        header: Option<&SAMFileHeader>,
        index: i64,
        rec: &SAMRecord,
        use_barcodes: bool,
    ) -> JResult<Record> {
        self.build_read_ends(header, index, rec, use_barcodes, None)
    }
    fn build_read_ends(
        &mut self,
        header: Option<&SAMFileHeader>,
        index: i64,
        rec: &SAMRecord,
        use_barcodes: bool,
        group: Option<Option<&str>>,
    ) -> JResult<Record> {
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
        let libraries=self.library_id_generator.as_mut().ok_or_else(||missing(r#"Cannot invoke "picard.sam.markduplicates.util.LibraryIdGenerator.getLibraryId(htsjdk.samtools.SAMRecord)" because "this.libraryIdGenerator" is null"#))?;
        let rg = match group {
            Some(rg) => rg,
            None => rec.read_group_id_cast().map_err(record_error)?,
        };
        end.library_id = libraries.id_for_group(rg);
        let parser = &mut self.optical_duplicate_finder.parser;
        let name = rec.getReadName().ok_or_else(|| {
            missing(r#"Cannot invoke "String.equals(Object)" because "readName" is null"#)
        })?;
        if parser.addLocationInformation(name, &mut end)? {
            let groups=header.ok_or_else(||missing(r#"Cannot invoke "htsjdk.samtools.SAMFileHeader.getReadGroups()" because "header" is null"#))?.getReadGroups();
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
    ) -> JResult<bool> {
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
    pub fn addIndexAsDuplicate(&mut self, index: i64) -> JResult<()> {
        self.duplicate_indexes.as_mut().ok_or_else(||missing(r#"Cannot invoke "htsjdk.samtools.util.SortingLongCollection.add(long)" because "this.duplicateIndexes" is null"#))?.add(index).map_err(sorting_error)?;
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
    ) -> JResult<i64> {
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

use rupicard_jdk::java::util::{comparator_tree::ComparatorTree, tim_sort};
use std::sync::{
    Arc as SharedFlag,
    atomic::{AtomicBool, Ordering as AtomicOrdering},
};

type EndStream<'a> = Box<dyn Iterator<Item = Result<Record, SortingError>> + 'a>;
type Order = Box<dyn Fn(&Record, &Record) -> i32 + Sync>;
type StandardSort = SortingCollection<Record, SpillEnds, Order>;
type DiskRun = SortingCollection<Record, SpillEnds, fn(&Record, &Record) -> i32>;

// Subtraction on coordinates is a total order only while the span fits
// into a signed int. Keep the ordinary sorter until the first unsafe key.
struct EndSorter {
    standard: StandardSort,
    replay: SharedFlag<AtomicBool>,
    bounds: [(i32, i32); 6],
    overflow: Option<Box<WrappingRuns>>,
    limit: i32,
    paths: Vec<PathBuf>,
    codec: SpillEnds,
}
impl SpillEnds {
    fn for_write(&self) -> Self {
        Self {
            barcoded: self.barcoded,
            force: self.force,
        }
    }
}
impl EndSorter {
    fn new(codec: SpillEnds, limit: i32, paths: &[PathBuf]) -> Result<Self, SortingError> {
        let replay = SharedFlag::new(AtomicBool::new(false));
        let read_back = replay.clone();
        let compare: Order = Box::new(move |a, b| {
            if read_back.load(AtomicOrdering::Relaxed) {
                0
            } else {
                compare_ends(a, b)
            }
        });
        let mut standard =
            StandardSort::newInstanceFromPaths(codec.for_write(), compare, limit, paths)?;
        // Full runs can spill during add, before iterator() is reached.
        // Equal keys retain input order, including during overflow replay.
        standard.parallel_stable_runs();
        #[cfg(target_pointer_width = "64")]
        if !codec.barcoded {
            standard.set_checked_run_order(Some(Self::coordinate_order));
        }
        Ok(Self {
            standard,
            replay,
            bounds: [(i32::MAX, i32::MIN); 6],
            overflow: None,
            limit,
            paths: paths.to_vec(),
            codec,
        })
    }
    // Only the checked, non-wrapping sorter registers this projection.
    // Pack the library, reference, signed coordinate and original position
    // into one word. The remaining fields matter only inside coordinate ties.
    #[cfg(target_pointer_width = "64")]
    fn coordinate_order(rows: &[Record]) -> Option<Vec<usize>> {
        if rows.len() < 32768 || rows.len() > u32::MAX as usize {
            return None;
        }
        let bits = rows.len().next_power_of_two().trailing_zeros();
        let mask = (1usize << bits) - 1;
        let space = 1usize << (32 - bits);
        // Endpoints only estimate a useful range. Check every row below:
        // a run may be unsorted or contain mates on other references.
        let first = base_end(&rows[0]);
        let a = i64::from(first.read1_reference_index);
        let b = i64::from(base_end(rows.last()?).read1_reference_index);
        let span = (a.max(b) - a.min(b) + 1) as usize;
        if span > space {
            return None;
        }
        let refs = span.max(32).min(space);
        let ref_base = a.min(b) - i64::from(refs > span);
        let libraries = space / refs;
        let lib = i64::from(first.library_id);
        let lib_base = if (1..=libraries as i64).contains(&lib) {
            1
        } else {
            lib
        };
        let mut order = Vec::with_capacity(rows.len());
        for (i, row) in rows.iter().enumerate() {
            let Record::Plain(end) = row else {
                return None;
            };
            let library = (i64::from(end.library_id) - lib_base) as usize;
            let reference = (i64::from(end.read1_reference_index) - ref_base) as usize;
            if library >= libraries || reference >= refs {
                return None;
            }
            let prefix = library * refs + reference;
            let coordinate = ((end.read1_coordinate as u32) ^ (1 << 31)) as usize;
            order.push((((prefix << 32) | coordinate) << bits) | i);
        }
        order.sort_unstable();
        for group in order.chunk_by_mut(|a, b| *a >> bits == *b >> bits) {
            for i in group.iter_mut() {
                *i &= mask;
            }
            if group.len() > 1 {
                group.sort_unstable_by(|&a, &b| {
                    compare_ends(&rows[a], &rows[b]).cmp(&0).then(a.cmp(&b))
                });
            }
        }
        Some(order)
    }

    fn add(&mut self, item: Record) -> JResult<()> {
        if let Some(sort) = &mut self.overflow {
            return sort.add(item);
        }
        let e = base_end(&item);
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
        if !unsafe_key {
            return self.standard.add(item).map_err(sorting_error);
        }
        // Equal comparisons recover the unsorted tail in insertion order.
        // Earlier complete runs were safe and remain in creation order.
        self.standard.set_checked_run_order(None);
        self.replay.store(true, AtomicOrdering::Relaxed);
        let mut runs = Box::new(WrappingRuns {
            parallelism: 1,
            limit: self.limit,
            paths: self.paths.clone(),
            codec: self.codec.for_write(),
            buffer: Vec::new(),
            runs: Vec::new(),
        });
        for rec in self.standard.iterator().map_err(sorting_error)? {
            runs.add(rec.map_err(sorting_error)?)?;
        }
        self.standard.cleanup();
        // Replay restored the original run boundaries. Only the current
        // and subsequent runs can contain a wrapping comparison. Match
        // Arrays.parallelSort's default common pool for those runs.
        runs.parallelism =
            std::thread::available_parallelism().map_or(1, |n| n.get().saturating_sub(1).max(1));
        runs.add(item)?;
        self.overflow = Some(runs);
        Ok(())
    }
    fn doneAdding(&mut self) -> JResult<()> {
        if let Some(runs) = &mut self.overflow {
            if !runs.runs.is_empty() && !runs.buffer.is_empty() {
                runs.spill()?;
            }
            Ok(())
        } else {
            self.standard.doneAdding().map_err(sorting_error)
        }
    }
    // Pair decisions are already final. A fragment group containing only
    // paired ends cannot emit a duplicate index. Equal groups must have the
    // same read1 coordinate. Hash collisions only retain extra whole groups.
    fn prune_paired_fragments(&mut self) {
        if self.overflow.is_some() || self.codec.barcoded {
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

    fn iterator(&mut self) -> JResult<EndStream<'_>> {
        if let Some(runs) = &mut self.overflow {
            runs.stream()
        } else {
            // All checked coordinate differences fit in i32.
            self.standard.parallel_stable_runs();
            Ok(Box::new(self.standard.iterator().map_err(sorting_error)?))
        }
    }
    fn cleanup(&mut self) {
        self.standard.cleanup();
        if let Some(mut runs) = self.overflow.take() {
            for run in &mut runs.runs {
                run.cleanup()
            }
        }
    }
}

struct WrappingRuns {
    parallelism: usize,
    limit: i32,
    paths: Vec<PathBuf>,
    codec: SpillEnds,
    buffer: Vec<Record>,
    runs: Vec<DiskRun>,
}
struct Head {
    run: usize,
    value: Record,
}
fn compare_heads(a: &Head, b: &Head) -> i32 {
    let cmp = compare_ends(&a.value, &b.value);
    if cmp != 0 {
        cmp
    } else {
        a.run.cmp(&b.run) as i32
    }
}
impl WrappingRuns {
    fn add(&mut self, item: Record) -> JResult<()> {
        if self.buffer.len() == self.limit as usize {
            self.spill()?
        }
        self.buffer.push(item);
        Ok(())
    }
    fn parallel_run(&self) -> bool {
        self.parallelism > 1 && self.buffer.len() > 8192
    }

    fn make_run(&mut self) -> JResult<DiskRun> {
        // Wrapping subtraction can be non-transitive. Sorting the buffer
        // before partitioning it would change the representative chosen
        // for equal scores. Preserve the JDK comparison sequence instead.
        let parallel = self.parallel_run();
        let compare: fn(&Record, &Record) -> i32 = if parallel {
            compare_ends
        } else {
            tim_sort::sort_by(&mut self.buffer, compare_ends)?;
            |_, _| 0
        };
        let mut run =
            DiskRun::newInstanceFromPaths(self.codec.for_write(), compare, self.limit, &self.paths)
                .map_err(sorting_error)?;
        if parallel {
            run = run.withJava17RunSortForParallelism(self.parallelism);
        }
        for item in std::mem::take(&mut self.buffer) {
            run.add(item).map_err(sorting_error)?
        }
        Ok(run)
    }

    fn spill(&mut self) -> JResult<()> {
        let mut run = self.make_run()?;
        run.spillToDisk().map_err(sorting_error)?;
        run.doneAdding().map_err(sorting_error)?;
        self.runs.push(run);
        Ok(())
    }
    fn stream(&mut self) -> JResult<EndStream<'_>> {
        if self.runs.is_empty() {
            if self.parallel_run() {
                let run = self.make_run()?;
                self.runs.push(run);
                return Ok(Box::new(self.runs[0].iterator().map_err(sorting_error)?));
            }
            tim_sort::sort_by(&mut self.buffer, compare_ends)?;
            return Ok(Box::new(self.buffer.drain(..).map(Ok)));
        }
        let mut streams = Vec::with_capacity(self.runs.len());
        let mut queue = ComparatorTree::new();
        for (run, disk) in self.runs.iter_mut().enumerate() {
            let mut stream = disk.iterator().map_err(sorting_error)?;
            if let Some(rec) = stream.next() {
                queue.insert(
                    Head {
                        run,
                        value: rec.map_err(sorting_error)?,
                    },
                    compare_heads,
                );
            }
            streams.push(stream);
        }
        Ok(Box::new(std::iter::from_fn(move || {
            let Head { run, value } = queue.poll_first()?;
            match streams[run].next() {
                Some(Ok(next)) => {
                    queue.insert(Head { run, value: next }, compare_heads);
                }
                Some(Err(e)) => return Some(Err(e)),
                None => {}
            }
            Some(Ok(value))
        })))
    }
}

type MemberSorter = SortingCollection<Member, SpillMember, fn(&Member, &Member) -> i32>;

struct SpillEnds {
    barcoded: bool,
    force: bool,
}
impl Clone for SpillEnds {
    fn clone(&self) -> Self {
        // The barcode subclass creates a fresh codec when reading spill runs.
        Self {
            barcoded: self.barcoded,
            force: self.force && !self.barcoded,
        }
    }
}
impl SpillEnds {
    fn codec(&self) -> EndCodec<'_> {
        if self.barcoded {
            let mut c = BarcodeCodec::default();
            if self.force {
                c.setForceSerialization();
            }
            EndCodec::Barcoded(c)
        } else {
            let mut c = PlainCodec::default();
            c.batch_io = true;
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
                c.encode(base_end(record))
            }
            (EndCodec::Barcoded(mut c), Record::Barcoded(record)) => {
                c.setOutputStream(stream);
                c.encode(record)
            }
            (EndCodec::Barcoded(mut c), Record::Plain(record)) => {
                c.setOutputStream(stream);
                c.encode(record)
            }
        }
        .map_err(io::Error::other)
    }
    fn decode(&mut self, stream: &mut dyn Read) -> io::Result<Option<Record>> {
        match self.codec() {
            EndCodec::Plain(mut c) => {
                c.setInputStream(stream);
                c.decode().map(|v| v.map(Record::Plain))
            }
            EndCodec::Barcoded(mut c) => {
                c.setInputStream(stream);
                c.decode().map(|v| v.map(Record::Barcoded))
            }
        }
        .map_err(io::Error::other)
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
    pub fn sortIndicesForDuplicates(&mut self, optical: bool) -> JResult<()> {
        let width = if self.tag_duplicate_set_members {
            16
        } else {
            SortingLongCollection::SIZEOF
        };
        let mut limit =
            ((self.max_memory as f64 * 0.25 / f64::from(width)) as i32).min(i32::MAX - 32);
        if optical {
            // Picard does the division inside the parentheses with integer arithmetic.
            limit /= (width + SortingLongCollection::SIZEOF) / width;
            self.optical_duplicate_indexes =
                Some(SortingLongCollection::new(limit, &self.tmp_dirs).map_err(sorting_error)?);
        }
        self.duplicate_indexes =
            Some(SortingLongCollection::new(limit, &self.tmp_dirs).map_err(sorting_error)?);
        if self.tag_duplicate_set_members {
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

    pub fn generateDuplicateIndexes(&mut self, use_barcodes: bool, optical: bool) -> JResult<()> {
        self.sortIndicesForDuplicates(optical)?;
        let mut chunk = Vec::with_capacity(200);
        LOG.info(["Traversing read pair information and detecting duplicates."]);
        let mut pairs = self
            .pair_sort
            .take()
            .ok_or_else(|| missing("this.pairSort is null"))?;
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

        LOG.info(["Traversing fragment information and detecting duplicates."]);
        let mut fragments = self
            .frag_sort
            .take()
            .ok_or_else(|| missing("this.fragSort is null"))?;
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
        LOG.info(["Sorting list of duplicate records."]);
        self.finish_indices()
    }
    fn finish_indices(&mut self) -> JResult<()> {
        self.duplicate_indexes
            .as_mut()
            .ok_or_else(|| missing("this.duplicateIndexes is null"))?
            .doneAddingStartIteration()
            .map_err(sorting_error)?;
        if let Some(optical) = &mut self.optical_duplicate_indexes {
            optical.doneAddingStartIteration().map_err(sorting_error)?
        }
        if self.tag_duplicate_set_members {
            self.representative_read_indices_for_duplicates
                .as_mut()
                .ok_or_else(|| missing("this.representativeReadIndicesForDuplicates is null"))?
                .doneAdding()
                .map_err(sorting_error)?;
        }
        Ok(())
    }
    pub fn handleChunk(&mut self, chunk: &mut [Record]) -> JResult<()> {
        if chunk.len() > 1 {
            self.markDuplicatePairs(chunk)?;
            if self.tag_duplicate_set_members {
                self.addRepresentativeReadIndex(chunk)?
            }
        } else if chunk.len() == 1 {
            Shared::addSingletonToCount(
                self.library_id_generator
                    .as_mut()
                    .ok_or_else(|| missing("this.libraryIdGenerator is null"))?,
            );
        }
        Ok(())
    }
    fn addRepresentativeReadOfDuplicateSet(
        &mut self,
        representative: i64,
        size: i32,
        index: i64,
    ) -> JResult<()> {
        let item = Member {
            read_index_in_file: index as i32,
            representative_read_index_in_file: representative as i32,
            set_size: size,
        };
        self.representative_read_indices_for_duplicates
            .as_mut()
            .ok_or_else(|| missing("this.representativeReadIndicesForDuplicates is null"))?
            .add(item)
            .map_err(sorting_error)
    }
    fn addRepresentativeReadIndex(&mut self, chunk: &[Record]) -> JResult<()> {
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
    fn markDuplicatePairs(&mut self, chunk: &mut [Record]) -> JResult<()> {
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
                    .ok_or_else(|| missing("this.libraryIdGenerator is null"))?,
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
    ) -> JResult<()> {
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
    fn buildSortedReadEndLists(&mut self, barcodes: bool) -> NativeResult<()> {
        let size = if barcodes {
            Barcoded::getSizeOf()
        } else {
            Plain::getSizeOf()
        };
        self.io.max_records =
            Some(((self.max_memory / i64::from(size)) as i32 / 2).min(i32::MAX - 32));
        let limit =
            ((self.max_memory as f64 * self.sorting_collection_size_ratio / f64::from(size))
                as i32)
                .min(i32::MAX - 32);
        let codec = || SpillEnds {
            barcoded: barcodes,
            force: self.flow_arguments.FLOW_USE_END_IN_UNPAIRED_READS,
        };
        let mut pairs = EndSorter::new(codec(), limit, &self.tmp_dirs)?;
        let mut fragments = EndSorter::new(codec(), limit, &self.tmp_dirs)?;
        let mut owners = InputReaders::default();
        let input = self.shared.open_mark_pass(true, &mut owners)?;
        let header = input.header;
        let order = header.getSortOrder();
        let mut memory = MemoryMap::default();
        let mut disk = if order == SortOrder::queryname {
            None
        } else {
            Some(DiskMap::new(self.max_file_handles, codec().codec())?)
        };
        let flow = self.flow_arguments.FLOW_MODE;
        self.library_id_generator
            .get_or_insert_with(|| LibraryIdGenerator::withFlowMetrics(&header, flow));
        let project = !flow && !barcodes && order == SortOrder::coordinate;
        let mut records =
            if project && self.scoring == Some(ScoringStrategy::TOTAL_MAPPED_REFERENCE_LENGTH) {
                input.iterator.into_mapped_length_ends()
            } else {
                input
                    .iterator
                    .into_read_ends(
                        project && self.scoring == Some(ScoringStrategy::SUM_OF_BASE_QUALITIES),
                    )
                    .with_fragments()
                    .with_program_ids()
                    .with_checked_mark_pairs()
                    .with_checked_mark_programs()
            };
        if project
            && self.shared.stringency == ValidationStringency::STRICT
            && self.shared.assume_sort_order.is_none()
            && !self.shared.assume_sorted
            && self.shared.inputs.len() == 1
            && self.shared.inputs[0].ends_with(".bam")
            && std::thread::available_parallelism().is_ok_and(|n| n.get() >= 4)
            && std::fs::metadata(&self.shared.inputs[0])
                .is_ok_and(|m| m.is_file() && m.len() >= 1024 * 1024)
        {
            records = records.with_mark_inflate();
        }
        let mut index = 0i64;
        let mut duplicate_index = i64::MAX;
        let mut previous = None;
        let mut programs = HashSet::new();
        let mut pair_key = String::new();
        while records.hasNext() {
            let Some(row) = records.next() else { break };
            let (row, is_fragment, program) = row?;
            let rec = match row {
                ReadEndInput::Full(record) => *record,
                ReadEndInput::Compact(r) => {
                    // Account for PG before processing this row. Absent
                    // and empty IDs are distinct, as on the full path.
                    if self.shared.program_record_id.is_some()
                        && self
                            .shared
                            .pg_ids_seen
                            .last()
                            .is_none_or(|last| last.as_deref() != program.as_deref())
                        && programs.insert(program.as_deref().map(str::to_owned))
                    {
                        self.shared.pg_ids_seen.push(program.map(String::from));
                    }
                    let (id, name) = r.key.split_at(r.group_len);
                    let mut end = Plain::new();
                    end.read1_reference_index = r.reference;
                    if !is_fragment {
                        end.read2_reference_index = r.reference;
                    }
                    end.read1_coordinate = r.coordinate;
                    end.read1_index_in_file = index;
                    end.orientation = if r.reverse { ReadEnds::R } else { ReadEnds::F };
                    end.score = r.score;
                    end.library_id = self
                        .library_id_generator
                        .as_mut()
                        .ok_or_else(|| missing("this.libraryIdGenerator is null"))?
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
                    // A single-end read contributes one fragment and has no
                    // mate key. Keep the default second reference untouched.
                    if is_fragment {
                        fragments.add(fragment)?;
                        index = index.wrapping_add(1);
                        continue;
                    }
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
            if self.shared.program_record_id.is_some() {
                let pg = match ids {
                    Some((_, pg)) => pg,
                    None => rec
                        .getStringAttribute(SAMTag::PG)
                        .map_err(|e| record_error(e.into()))?,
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
                    let end = helper
                        .buildReadEnds(
                            Some(&header),
                            idx,
                            Some(Rc::new(RefCell::new(rec))),
                            barcodes,
                        )?
                        .ok_or_else(|| missing("fragmentEnd is null"))?;
                    fragments.add(Rc::unwrap_or_clone(end).into_inner())?;
                } else {
                    let fragment = self.build_read_ends(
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
                        }.ok_or_else(||missing(r#"Cannot invoke "htsjdk.samtools.SAMReadGroupRecord.getReadGroupId()" because the return value of "htsjdk.samtools.SAMRecord.getReadGroup()" is null"#))?;
                        // Picard concatenates these without a separator. Retain the buffer
                        // on hits and transfer it to the map only for an unmatched mate.
                        let id = group.getReadGroupId().unwrap_or("null");
                        let name = rec.getReadName().unwrap_or("null");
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
        }
        LOG.infoLazy(|| {
            let unmatched = match &disk {
                Some(map) => map.size(),
                None => memory.size(),
            };
            format!("Read {index} records. {unmatched} pairs never matched.")
        });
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
    ) -> JResult<()> {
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
    rec.getReadName().ok_or_else(||missing(r#"Cannot invoke "String.equals(Object)" because the return value of "htsjdk.samtools.SAMRecord.getReadName()" is null"#))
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
    fn generateDuplicateIndexes(&mut self, barcodes: bool, optical: bool) -> JResult<()> {
        self.md.generateDuplicateIndexes(barcodes, optical)
    }
    fn buildReadEnds(
        &mut self,
        h: Option<&SAMFileHeader>,
        i: i64,
        r: Option<Rc<RefCell<SAMRecord>>>,
        b: bool,
    ) -> JResult<Option<SharedReadEnds>> {
        let rec=r.ok_or_else(||missing(r#"Cannot invoke "htsjdk.samtools.SAMRecord.getReferenceIndex()" because "rec" is null"#))?;
        let out = self.md.buildReadEnds(h, i, &rec.borrow(), b)?;
        Ok(Some(Rc::new(RefCell::new(out))))
    }
    fn getReadDuplicateScore(
        &mut self,
        r: Option<Rc<RefCell<SAMRecord>>>,
        p: Option<SharedReadEnds>,
    ) -> JResult<i16> {
        let rec = r.ok_or_else(|| missing("rec is null"))?;
        let end = p.as_ref().map(|e| e.borrow());
        self.md.getReadDuplicateScore(&rec.borrow(), end.as_deref())
    }
}
impl FlowHost for FlowContext<'_> {
    fn flow_arguments(&self) -> &MarkDuplicatesForFlowArgumentCollection {
        &self.md.flow_arguments
    }
    fn sort_indices_for_duplicates(&mut self, optical: bool) -> JResult<()> {
        self.md.sortIndicesForDuplicates(optical)
    }
    fn pairs_have_next(&mut self) -> JResult<bool> {
        let s = self
            .md
            .pair_sort
            .as_mut()
            .ok_or_else(|| missing("this.pairSort is null"))?;
        Ok(s.iterator()?
            .next()
            .transpose()
            .map_err(sorting_error)?
            .is_some())
    }
    fn cleanup_pairs(&mut self) -> JResult<()> {
        if let Some(mut s) = self.md.pair_sort.take() {
            s.cleanup()
        }
        Ok(())
    }
    fn next_fragment(&mut self) -> JResult<Option<SharedReadEnds>> {
        let stream = self
            .fragments
            .as_mut()
            .ok_or_else(|| missing("this.fragSort is null"))?;
        Ok(stream
            .next()
            .transpose()
            .map_err(sorting_error)?
            .map(|x| Rc::new(RefCell::new(x))))
    }
    fn mark_duplicate_fragments(&mut self, chunk: &[SharedReadEnds], pairs: bool) -> JResult<()> {
        let items: Vec<_> = chunk.iter().map(|x| x.borrow().clone()).collect();
        self.md.markDuplicateFragments(&items, pairs)
    }
    fn cleanup_fragments(&mut self) -> JResult<()> {
        self.fragments = None;
        Ok(())
    }
    fn finish_indices(&mut self) -> JResult<()> {
        self.md.finish_indices()
    }
}

impl MarkDuplicates {
    fn reportMemoryStats(&self, stage: &str) {
        // Native allocations have no JVM heap counters. Only collect the
        // resident size when memory logging is requested.
        if std::env::var_os("RUPICARD_LOG_MEMORY").is_some()
            && let Ok(status) = std::fs::read_to_string("/proc/self/status")
            && let Some(rss) = status.lines().find(|s| s.starts_with("VmRSS:"))
        {
            eprintln!("{stage} {rss} maxMemory: {}", self.max_memory);
        }
    }
    pub fn doWork(&mut self) -> NativeResult<i32> {
        self.execute().map_err(|error| {
            if error.is::<ruhtsjdk::htsjdk::samtools::SAMWriterError>() {
                return crate::helpers::hts_records::alignment_error(
                    error,
                    self.io.md5.then_some(self.output.as_str()),
                );
            }
            if let Some(e) = error.downcast_ref::<ruhtsjdk::htsjdk::io::HtsPathError>() {
                return Box::new(JavaException {
                    class: e.className(),
                    message: Some(e.to_string().into()),
                });
            }
            super::simple_mark_duplicates_with_mate_cigar::with_exception_class(
                error,
                self.io.reference.as_deref(),
            )
        })
    }
    // MarkDuplicates.doWork checks the three paths before reportMemoryStats
    // reaches the first log statement. Never open or truncate an output here.
    #[doc(hidden)]
    pub fn checkFilesBeforeLogging(&self) -> NativeResult<()> {
        self.check_files()
            .map_err(|e| crate::helpers::hts_records::alignment_error(e, None))
    }
    fn check_files(&self) -> NativeResult<()> {
        IOUtil::assertInputsAreValid(&self.shared.inputs)?;
        IOUtil::assertFileIsWritable(&self.output)?;
        IOUtil::assertFileIsWritable(&self.metrics)?;
        Ok(())
    }
    fn execute(&mut self) -> NativeResult<i32> {
        self.check_files()?;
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
        LOG.info(["Reading input file and constructing read end information."]);
        self.buildSortedReadEndLists(barcodes)?;
        self.reportMemoryStats("After buildSortedReadEndLists");
        const DT: i16 = i16::from_le_bytes(*b"DT");
        let tag = self.tagging_policy.as_deref() != Some("DontTag");
        let optical = self.remove_sequencing_duplicates || tag;
        if flow {
            let mut fragments = self
                .frag_sort
                .take()
                .ok_or_else(|| missing("this.fragSort is null"))?;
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
        LOG.infoLazy(|| {
            format!(
                "Marking {} records as duplicates.",
                self.num_duplicate_indices
            )
        });
        if self
            .optical_duplicate_finder
            .parser
            .read_name_regex
            .is_none()
        {
            LOG.warn(["Skipped optical duplicate cluster discovery; library size estimation may be inaccurate!"]);
        } else if Log::isEnabled(LogLevel::INFO) {
            let clusters = self.numOpticalDuplicates()?;
            LOG.info([format!("Found {clusters} optical duplicate clusters.")]);
        }
        let mut owners = InputReaders::default();
        owners.strict_mark_output = !flow
            && !barcodes
            && !tag
            && !self.tag_duplicate_set_members
            && self.clear_dt
            && self.output.ends_with(".bam");
        let input = self.shared.open_mark_pass(false, &mut owners)?;
        let header = input.header;
        let mut records = input.iterator;
        let order = header.getSortOrder();
        let mut output = header.tryClone()?;
        let assumed = self.shared.assume_sort_order;
        if assumed == Some(SortOrder::queryname) {
            output.setGroupOrder(GroupOrder::query);
            output.setSortOrder(SortOrder::unknown);
        }
        if !matches!(
            assumed.unwrap_or(order),
            SortOrder::coordinate | SortOrder::queryname
        ) {
            let assumed = assumed.map_or("null", |x| x.name());
            return Err(Box::new(JavaException{class:"picard.PicardException",message:Some(format!("This program requires input that are either coordinate or query sorted (according to the header, or at least ASSUME_SORT_ORDER and the content.) Found ASSUME_SORT_ORDER={assumed} and header sortorder={}",order.name()).into())}));
        }
        for comment in &self.comments {
            output.addComment(comment);
        }
        let programs = self.shared.getChainedPgIds(&mut output)?;
        // A String input may name a file URL or include a trailing separator.
        // Check the resolved input before any output or sidecar is opened.
        for input in &self.shared.inputs {
            use crate::picard::cmdline::command_line_program::{check_output_alias, local_path};
            let path = local_path(input)?;
            let path = path.to_str().ok_or("Non-UTF8 input")?;
            self.io.check_writer_aliases(path, &self.output)?;
            check_output_alias(&[path], &self.metrics)?;
        }
        let writer = self
            .io
            .marked_output(&self.shared.inputs, &self.output, output);
        // The program chain is immutable during this pass. Borrow the sole
        // mapping, including the distinction between an absent and empty ID.
        let singleton_pg = programs
            .as_ref()
            .filter(|m| m.len() == 1)
            .and_then(|m| m.first_key_value())
            .map(|(previous, next)| (previous.as_deref(), next));
        let new_pg = programs
            .as_ref()
            .and_then(|m| m.get(&None))
            .map(String::as_str);
        let editable_tags = self.clear_dt
            && self.output.ends_with(".bam")
            && !flow
            && !barcodes
            && !self.tag_duplicate_set_members
            && order == SortOrder::coordinate;
        // Even removing an absent DT normalizes numeric widths and tag order.
        // Keep existing PG values if there is no program edit on this pass.
        let stage_without_dt =
            editable_tags && !tag && (!self.add_pg_tag_to_reads || programs.is_none());
        let allow_tags = editable_tags && self.add_pg_tag_to_reads;
        let direct_tags = allow_tags && new_pg.is_some();
        // A single mapped previous program is distinct from a missing PG.
        // Commit only after checking this record's old tag and the full table.
        let replace_program = match singleton_pg {
            Some((Some(old), next)) if allow_tags && !tag && next.len() <= 60 => {
                Some((old, next.as_str()))
            }
            _ => None,
        };
        let stage_program = new_pg.filter(|pg| direct_tags && !tag && pg.len() <= 60);
        if let Some(pg) = new_pg.filter(|pg| direct_tags && pg.len() <= 60) {
            // An optional DT:Z:LB or DT:Z:SQ takes six additional bytes.
            records.reserve_output_tags((4 + pg.len() + if tag { 6 } else { 0 }).min(64));
        } else if let Some((previous, next)) = replace_program {
            records.reserve_output_tags(next.len().saturating_sub(previous.len()));
        }
        writer.write(OnInputError::Close, |emit| {
            if order == SortOrder::coordinate
                && self.shared.stringency == ValidationStringency::STRICT
                && self.shared.assume_sort_order.is_none()
                && !self.shared.assume_sorted
                && self.shared.inputs.len() == 1
                && !flow
                && !barcodes
                && self.shared.inputs[0].ends_with(".bam")
                && std::thread::available_parallelism().is_ok_and(|n| n.get() >= 32)
                && std::fs::metadata(&self.shared.inputs[0])
                    .is_ok_and(|m| m.is_file() && m.len() >= 1024 * 1024)
            {
                records.start_marking_inflate();
            }
            let mut scratch = Vec::new();
            let mut program_editor = stage_program.map(BAMProgramEditor::new);
            let mut xt_scratch = Vec::new();
            let stage_xt = self.shared.stringency == ValidationStringency::SILENT
                && (stage_without_dt || stage_program.is_some());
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
                    .ok_or_else(|| missing("this.representativeReadIndicesForDuplicates is null"))?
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
                .ok_or_else(|| missing("this.libraryIdGenerator is null"))?;
            let indexes = self
                .duplicate_indexes
                .as_mut()
                .ok_or_else(|| missing("this.duplicateIndexes is null"))?;
            while records.hasNext() {
                let Some(row) = records.next() else { break };
                let mut rec = row?;
                // In DontTag mode reuse the RG from the verified program edit.
                // On a miss all original getters run in their previous order.
                let staged = if stage_xt
                    && let Some(group) = rec.try_stage_bam_with_xt(stage_program, &mut xt_scratch)
                {
                    Some(group)
                } else if let Some(editor) = &mut program_editor {
                    editor.stage_mark_output(&mut rec)
                } else if let Some((previous, next)) = replace_program {
                    rec.try_replace_mark_program(previous, next, &mut xt_scratch)
                        .or_else(|| rec.try_replace_bam_program(previous, next, &mut scratch))
                } else if stage_without_dt {
                    rec.try_stage_bam_without_dt(&mut scratch)
                } else {
                    None
                };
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
                // Only the missing-program case can still use the two-tag edit.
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
                            last_member = rec.getReadName().map(str::to_owned);
                        }
                    }
                }
                if self.barcode_tag.is_some() {
                    UmiUtil::setMolecularIdentifier(
                        Some(&mut rec),
                        Some(""),
                        self.molecular_identifier_tag.as_deref(),
                        self.duplex_umi,
                    )
                    .map_err(|e| e.as_exception())?;
                }
                // Coordinate-sorted inputs advance solely by index. Keep name
                // tracking for every other sort order, including assumed orders.
                if is_duplicate && order != SortOrder::coordinate {
                    last_dup = rec.getReadName().map(str::to_owned)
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
                    let prior = rec
                        .getStringAttribute(SAMTag::PG)
                        .map_err(|e| record_error(e.into()))?;
                    let next = if let Some((previous, next)) = singleton_pg {
                        (prior == previous).then_some(next)
                    } else {
                        pg.get(&prior.map(str::to_owned))
                    };
                    rec.setAttribute(SAMTag::PG, next.cloned().map(SAMTagValue::String))?;
                }
                emit(rec)?;
            }
            // The last record has been handed to the writer. As in Picard,
            // the output stream itself is closed only after input cleanup.
            LOG.info(["Writing complete. Closing input iterator."]);
            records.close();
            LOG.info(["Duplicate Index cleanup."]);
            indexes.cleanup();
            drop(members);
            if let Some(reps) = &mut self.representative_read_indices_for_duplicates {
                reps.cleanup()
            }
            self.reportMemoryStats("Before output close");
            Ok(())
        })?;
        self.reportMemoryStats("After output close");
        let mut file = DuplicationMetricsFile::new();
        for h in self.headers.getHeaders() {
            file.addHeader(h.clone());
        }
        Shared::finalizeAndWriteMetrics(
            self.library_id_generator
                .as_mut()
                .ok_or_else(|| missing("this.libraryIdGenerator is null"))?,
            &mut file,
            &self.metrics,
        )?;
        Ok(0)
    }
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
) -> JResult<bool> {
    Ok(index == next
        || (order == SortOrder::queryname && index > next && Some(read_name(rec)?) == last))
}

#[cfg(test)]
mod tests {
    use super::*;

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
}
