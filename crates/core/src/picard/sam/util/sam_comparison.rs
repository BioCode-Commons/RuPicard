//! Port of picard/sam/util/SamComparison.java (owner: T22).
#![allow(non_snake_case)]

use super::sam_comparison_argument_collection::SAMComparisonArgumentCollection as Options;
use crate::helpers::{
    bam_projection::Scan,
    exceptions::{self, library_error},
    strings::encoded,
};
pub use crate::picard::sam::sam_comparison_metric::AlignmentComparison;
use crate::picard::sam::sam_comparison_metric::SamComparisonMetric;
use ruhtsjdk::htsjdk::samtools::{
    BAMRecordCodec, DuplicateSetIterator, FactorySamReader, SAMFileHeader, SAMFileWriterImpl,
    SAMProgramRecord, SAMReadGroupRecord, SAMRecord, SAMRecordComparator,
    SAMRecordDuplicateComparator, SAMRecordError, SAMSequenceRecord, SAMWriterError,
    SamReadIterator, SamReader, SamReaderType, SortOrder,
    metrics::{MetricBase, MetricField, MetricsFile, StringHeader},
    util::{
        FallibleComparator, FormatValue, Histogram, SortingCollection, SortingError, parallelism,
    },
};
use rupicard_jdk::java::{
    io::streams::TextOutput,
    lang::{
        j_str::JStr,
        throwable::{JavaException, ThrowableRef},
    },
};
use std::{
    cmp::Ordering,
    collections::{HashMap, HashSet},
    io::Write,
    path::Path,
    rc::Rc,
    sync::{Arc, OnceLock},
};

fn failure(class: &'static str, msg: Option<String>) -> ThrowableRef {
    match msg {
        Some(msg) => exceptions::error(class, msg).into(),
        None => exceptions::without_message(class).into(),
    }
}
fn bad_input(s: impl Into<String>) -> ThrowableRef {
    failure("picard.PicardException", Some(s.into()))
}
fn null(msg: &str) -> ThrowableRef {
    failure("java.lang.NullPointerException", Some(msg.to_owned()))
}
fn record_error(e: &SAMRecordError) -> ThrowableRef {
    failure(e.className(), e.getMessageOrNull().map(str::to_owned))
}
fn java(e: JavaException) -> ThrowableRef {
    e.into()
}
/// An error of a record that is written to a run keeps its class.
fn sorting_error(e: SortingError) -> ThrowableRef {
    library_error(SAMWriterError::from(e))
}
type Checked<T> = Result<T, ThrowableRef>;

// PrimaryAlignmentKey orders UNPAIRED < FIRST < SECOND. SAM QNAMEs are ASCII.
// The two maps that Picard iterates have insertion order, including on replacement.
// These keys and references are created and consumed on the calling
// thread. Workers return only ranges into their batch's byte buffer.
type Key = (Rc<str>, u8);
fn pair_status(rec: &Alignment) -> u8 {
    if !rec.getReadPairedFlag() {
        0
    } else if rec.getFlags() & 0x80 != 0 {
        2
    } else {
        1
    }
}
fn readable_name(rec: &Alignment) -> Checked<&str> {
    if let Some(name) = &rec.name {
        return Ok(name);
    }
    let original = rec.full.as_ref().expect("unprojected alignment");
    record_name(original)
}
fn record_name(record: &SAMRecord) -> Checked<&str> {
    Ok(record
        .tryGetReadName()
        .map_err(exceptions::record_error)?
        .unwrap_or_default())
}
fn key(rec: &Alignment) -> Checked<Key> {
    let name = match &rec.name {
        Some(name) => Rc::clone(name),
        None => Rc::from(readable_name(rec)?),
    };
    Ok((name, pair_status(rec)))
}

#[derive(Default)]
struct Pending {
    keys: Vec<Key>,
    records: HashMap<Key, Alignment>,
}
impl Pending {
    fn insert(&mut self, rec: Alignment) -> Checked<()> {
        let k = key(&rec)?;
        if !self.records.contains_key(&k) {
            self.keys.push(k.clone());
        }
        self.records.insert(k, rec);
        Ok(())
    }
    // All insertions precede the first removal for each of these maps.
    fn remaining(mut self) -> impl Iterator<Item = Alignment> {
        self.keys
            .into_iter()
            .filter_map(move |k| self.records.remove(&k))
    }
}

// Equivalence: EQP-BAM-PROJECTION
// The key can be needed much later, or never (countRemaining).
// Keep the original on a name error to raise it only at that lookup.
// LENIENT_DUP also needs the entire record for its sorting collection.
struct Alignment {
    name: Option<Rc<str>>,
    reference: Rc<str>,
    flags: i32,
    start: i32,
    mapq: i32,
    full: Option<Box<SAMRecord>>,
}
impl Alignment {
    fn getReferenceName(&self) -> &str {
        &self.reference
    }
    fn getAlignmentStart(&self) -> i32 {
        self.start
    }
    fn getFlags(&self) -> i32 {
        self.flags
    }
    fn getMappingQuality(&self) -> i32 {
        self.mapq
    }
    fn getReadPairedFlag(&self) -> bool {
        self.flags & 1 != 0
    }
    fn getReadUnmappedFlag(&self) -> bool {
        self.flags & 4 != 0
    }
    fn getDuplicateReadFlag(&self) -> bool {
        self.flags & 0x400 != 0
    }
}
struct Fields {
    name: std::ops::Range<usize>,
    reference: std::ops::Range<usize>,
    flags: i32,
    start: i32,
    mapq: i32,
}
enum Read {
    Skip,
    Full(Box<SAMRecord>),
    Fields(Fields),
}
fn project(r: &SAMRecord, bytes: &mut Vec<u8>) -> Read {
    if r.isSecondaryOrSupplementary() {
        return Read::Skip;
    }
    let Ok(Some(name)) = r.tryGetReadName() else {
        return Read::Full(Box::new(r.clone()));
    };
    let mut put = |s: &str| {
        let start = bytes.len();
        bytes.extend_from_slice(s.as_bytes());
        start..bytes.len()
    };
    Read::Fields(Fields {
        name: put(name),
        reference: put(r.getReferenceName()),
        flags: r.getFlags(),
        start: r.getAlignmentStart(),
        mapq: r.getMappingQuality(),
    })
}
enum Input<'a> {
    Ordinary(Box<SamReadIterator<'a>>),
    Batches(Box<Scan<'a, Read>>),
}
struct Primary<'a> {
    input: Input<'a>,
    current: Option<Alignment>,
    reference: Rc<str>,
    #[cfg(test)]
    singletons: usize,
    /// A test can turn the short way for singletons off.
    #[cfg(test)]
    general: bool,
}
impl<'a> Primary<'a> {
    fn new(reader: &'a mut FactorySamReader<'_>, keep: bool) -> Checked<Self> {
        let iter = reader.iterator().map_err(library_error)?;
        let input = if !keep && parallelism::threads() > 1 && iter.is_bam() {
            Input::Batches(Box::new(Scan::new(iter, project)))
        } else {
            Input::Ordinary(Box::new(iter))
        };
        let mut stream = Self {
            input,
            current: None,
            reference: Rc::from(""),
            #[cfg(test)]
            singletons: 0,
            #[cfg(test)]
            general: false,
        };
        stream.advance()?;
        Ok(stream)
    }
    // Equivalence: EQP-BAM-PROJECTION
    fn advance(&mut self) -> Checked<()> {
        self.current = None;
        loop {
            let record = match &mut self.input {
                Input::Ordinary(iter) => {
                    let Some(row) = iter.next() else {
                        return Ok(());
                    };
                    let row = row.map_err(library_error)?;
                    if row.isSecondaryOrSupplementary() {
                        continue;
                    }
                    row
                }
                Input::Batches(scan) => {
                    let Some((row, bytes)) = scan.next().map_err(library_error)? else {
                        return Ok(());
                    };
                    match row {
                        Read::Skip => continue,
                        Read::Full(row) => *row,
                        Read::Fields(f) => {
                            let text = |range: std::ops::Range<usize>| {
                                std::str::from_utf8(&bytes[range]).expect("copied str")
                            };
                            let chrom = text(f.reference);
                            if self.reference.as_ref() != chrom {
                                self.reference = Rc::from(chrom)
                            }
                            self.current = Some(Alignment {
                                name: Some(Rc::from(text(f.name))),
                                reference: Rc::clone(&self.reference),
                                flags: f.flags,
                                start: f.start,
                                mapq: f.mapq,
                                full: None,
                            });
                            return Ok(());
                        }
                    }
                }
            };
            let r = record;
            // Leave the name deferred on records kept for comparison or counting.
            if self.reference.as_ref() != r.getReferenceName() {
                self.reference = Rc::from(r.getReferenceName())
            }
            let reference = Rc::clone(&self.reference);
            let flags = r.getFlags();
            let start = r.getAlignmentStart();
            let mapq = r.getMappingQuality();
            self.current = Some(Alignment {
                name: None,
                reference,
                flags,
                start,
                mapq,
                full: Some(Box::new(r)),
            });
            return Ok(());
        }
    }
}

struct Duplicates {
    header: Arc<SAMFileHeader>,
    sorted: SortingCollection<SAMRecord, BAMRecordCodec<'static>, FallibleComparator<SAMRecord>>,
    failed: Arc<OnceLock<SAMRecordError>>,
}

impl Duplicates {
    // Equivalence: EQP-SORT-USERS
    fn new(header: Arc<SAMFileHeader>, limit: i32, dir: &str) -> Result<Self, ThrowableRef> {
        let cmp = SAMRecordDuplicateComparator::withHeader(&header);
        let failed = Arc::new(OnceLock::new());
        let sorted = SortingCollection::newFallible(
            BAMRecordCodec::new(header.clone()),
            move |a: &SAMRecord, b: &SAMRecord| cmp.compare(a, b),
            failed.clone(),
            limit,
            [dir],
        )
        .map_err(library_error)?;
        Ok(Self {
            header,
            sorted,
            failed,
        })
    }

    fn add(&mut self, rec: SAMRecord) -> Result<(), ThrowableRef> {
        self.sorted.add(rec).map_err(sorting_error)?;
        if let Some(e) = self.failed.get() {
            return Err(record_error(e));
        }
        Ok(())
    }

    // Equivalence: EQP-SORT-USERS
    fn sets(&mut self) -> Result<DuplicateSetIterator<'_>, ThrowableRef> {
        let records = self.sorted.iterator().map_err(sorting_error)?;
        if let Some(e) = self.failed.get() {
            return Err(record_error(e));
        }
        DuplicateSetIterator::withPresorted(records, self.header.clone(), true)
            .map_err(library_error)
    }
}

fn count_swaps(left: &mut Duplicates, right: &mut Duplicates) -> Result<i64, ThrowableRef> {
    let mut targets = HashMap::new();
    let mut matched = HashSet::new();
    let mut differences = 0i64;
    // Use the default comparator again inside DuplicateSetIterator. Asking for
    // the unsorted records preserves the input duplicate marks.
    let left_sets = left.sets()?;
    let right_sets = right.sets()?;
    for set in left_sets {
        let mut set = set.map_err(library_error)?;
        let reads = set
            .getRecordsWithSort(false)
            .map_err(|e| record_error(&e))?;
        if reads.len() > 1 {
            let duplicates = Rc::new(
                reads
                    .iter()
                    .filter(|r| r.getDuplicateReadFlag())
                    .map(|r| record_name(r).map(str::to_owned))
                    .collect::<Result<HashSet<_>, _>>()?,
            );
            for r in reads.iter().filter(|r| !r.getDuplicateReadFlag()) {
                targets.insert(record_name(r)?.to_owned(), duplicates.clone());
            }
        }
    }
    for set in right_sets {
        let mut set = set.map_err(library_error)?;
        let reads = set
            .getRecordsWithSort(false)
            .map_err(|e| record_error(&e))?;
        if reads.len() > 1 {
            let mut candidates = Vec::new();
            for r in reads.iter().filter(|r| r.getDuplicateReadFlag()) {
                let name = record_name(r)?;
                if let Some(allowed) = targets.get(name) {
                    candidates.push((name, allowed));
                }
            }
            for rep in reads.iter().filter(|r| !r.getDuplicateReadFlag()) {
                let rep = record_name(rep)?;
                if !matched.contains(rep)
                    && let Some((partner, _)) = candidates
                        .iter()
                        .find(|(n, allowed)| !matched.contains(*n) && allowed.contains(rep))
                {
                    matched.insert((*partner).to_owned());
                    matched.insert(rep.to_owned());
                }
            }
        }
        for r in reads {
            differences = differences.wrapping_add(i64::from(!matched.contains(record_name(r)?)));
        }
    }
    for side in [left, right] {
        if let Some(e) = side.failed.get() {
            return Err(record_error(e));
        }
        side.sorted.cleanup();
    }
    Ok(differences)
}

pub struct SamComparison {
    options: Options,
    metric: SamComparisonMetric,
    duplicates: Option<(Duplicates, Duplicates)>,
    sequence_dictionaries_differ: bool,
    messages: String,
}

impl SamComparison {
    pub fn new(
        left: Option<&mut FactorySamReader<'_>>,
        right: Option<&mut FactorySamReader<'_>>,
    ) -> Checked<Self> {
        Self::with_options(left, right, None, None, Some(&Options::default()))
    }
    pub fn with_options(
        left: Option<&mut FactorySamReader<'_>>,
        right: Option<&mut FactorySamReader<'_>>,
        left_name: Option<JStr>,
        right_name: Option<JStr>,
        options: Option<&Options>,
    ) -> Checked<Self> {
        Self::try_with_output(
            left,
            right,
            left_name,
            right_name,
            options,
            &mut crate::helpers::lifecycle::system_out(),
        )
    }
    pub fn try_with_output(
        left: Option<&mut FactorySamReader<'_>>,
        right: Option<&mut FactorySamReader<'_>>,
        left_name: Option<JStr>,
        right_name: Option<JStr>,
        options: Option<&Options>,
        out: &mut impl Write,
    ) -> Checked<Self> {
        let options=*options.ok_or_else(||null(r#"Cannot read field "LENIENT_DUP" because "samComparisonArgumentCollection" is null"#))?;
        let a=left.ok_or_else(||null(r#"Cannot invoke "htsjdk.samtools.SamReader.getFileHeader()" because "this.leftReader" is null"#))?;
        let b=right.ok_or_else(||null(r#"Cannot invoke "htsjdk.samtools.SamReader.getFileHeader()" because "this.rightReader" is null"#))?;
        let ha = a
            .getSharedFileHeader()
            .ok_or_else(|| null("Missing left header"))?;
        let hb = b
            .getSharedFileHeader()
            .ok_or_else(|| null("Missing right header"))?;
        let mut current = Self {
            options,
            metric: SamComparisonMetric {
                left_file: left_name,
                right_file: right_name,
                ..Default::default()
            },
            sequence_dictionaries_differ: false,
            messages: String::new(),
            duplicates: None,
        };
        if options.LENIENT_DUP {
            current.setupLenientDuplicateChecking(&ha, &hb)?;
        }
        current.metric.equal = current.compareHeaders(&ha, &hb);
        let result =
            current.compareAlignmentsAndCatalogDuplicateMarkingDifferences(a, b, [&ha, &hb]);
        // PrintStream stores its write error rather than throwing an IOException.
        let _ = out.write_all(current.messages.as_bytes());
        let _ = out.flush();
        current.metric.equal &= result?;
        if options.LENIENT_DUP {
            current.countLenientDuplicateMarkingDifferences()?;
        }
        current.metric.equal &= current.metric.duplicate_markings_differ == 0;
        Ok(current)
    }

    fn setupLenientDuplicateChecking(
        &mut self,
        left: &Arc<SAMFileHeader>,
        right: &Arc<SAMFileHeader>,
    ) -> Checked<()> {
        let limit = SAMFileWriterImpl::getDefaultMaxRecordsInRam();
        let dir = std::env::temp_dir();
        let dir = dir.to_string_lossy();
        self.duplicates = Some((
            Duplicates::new(left.clone(), limit, &dir)?,
            Duplicates::new(right.clone(), limit, &dir)?,
        ));
        Ok(())
    }
    fn countLenientDuplicateMarkingDifferences(&mut self) -> Checked<()> {
        let (mut a,mut b)=self.duplicates.take().ok_or_else(||bad_input("Should only use countLenientDuplicateMarkingDifferences when in lenient duplicate marking mode."))?;
        self.metric.duplicate_markings_differ = count_swaps(&mut a, &mut b)?;
        Ok(())
    }
    fn compareAlignmentsAndCatalogDuplicateMarkingDifferences(
        &mut self,
        left: &mut FactorySamReader<'_>,
        right: &mut FactorySamReader<'_>,
        headers: [&SAMFileHeader; 2],
    ) -> Checked<bool> {
        let order = headers[0].getSortOrder();
        if !self.compareValues(
            "Sort Order",
            Some(order.name()),
            Some(headers[1].getSortOrder().name()),
        ) {
            self.messages
                .push_str("Cannot compare alignments if sort orders differ.\n");
            return Ok(false);
        }
        if order == SortOrder::coordinate && self.sequence_dictionaries_differ {
            self.messages.push_str("Cannot compare coordinate-sorted SAM files because sequence dictionaries differ.\n");
            return Ok(false);
        }
        if order == SortOrder::unknown {
            return Err(bad_input("Unrecognized sort order (unknown) found."));
        }
        let binary = order == SortOrder::queryname
            && matches!(
                left.r#type().map_err(library_error)?,
                SamReaderType::BAM_TYPE | SamReaderType::BAM_CSI_TYPE
            );
        let mut a = Primary::new(left, self.options.LENIENT_DUP)?;
        let mut b = Primary::new(right, self.options.LENIENT_DUP)?;
        match order {
            SortOrder::coordinate => {
                self.compareCoordinateSortedAlignments(&mut a, &mut b, headers)?
            }
            SortOrder::queryname => {
                self.compareQueryNameSortedAlignments(&mut a, &mut b, binary)?
            }
            _ => self.compareUnsortedAlignments(&mut a, &mut b)?,
        }
        Ok(self.metric.allVisitedAlignmentsEqual())
    }
    // Even when comparing two left records Java looks up the second
    // sequence name in the right dictionary.
    fn compareAlignmentCoordinates(
        left: (i32, i32),
        right: &Alignment,
        header: &SAMFileHeader,
    ) -> i32 {
        let delta = left
            .0
            .wrapping_sub(header.getSequenceIndex(right.getReferenceName()));
        if delta == 0 {
            left.1.wrapping_sub(right.getAlignmentStart())
        } else {
            delta
        }
    }
    fn compareQueryNameSortedAlignments(
        &mut self,
        a: &mut Primary<'_>,
        b: &mut Primary<'_>,
        binary: bool,
    ) -> Checked<()> {
        while let Some(l) = a.current.as_ref() {
            let Some(r) = b.current.as_ref() else {
                self.metric.missing_right += Self::countRemaining(a)?;
                // Picard 3.5.0 attempts getCurrent again after draining the left.
                return Err(if binary {
                    null(
                        r#"Cannot invoke "htsjdk.samtools.SAMRecord.isSecondaryOrSupplementary()" because "rec" is null"#,
                    )
                } else {
                    failure(
                        "java.lang.IllegalStateException",
                        Some("Cannot call next() on exhausted iterator".into()),
                    )
                });
            };
            let (left_name, right_name) = (readable_name(l)?, readable_name(r)?);
            let cmp = if left_name == right_name {
                pair_status(l).cmp(&pair_status(r))
            } else {
                left_name.encode_utf16().cmp(right_name.encode_utf16())
            };
            match cmp {
                Ordering::Less => {
                    self.metric.missing_right += 1;
                    a.advance()?;
                }
                Ordering::Greater => {
                    self.metric.missing_left += 1;
                    b.advance()?;
                }
                Ordering::Equal => {
                    self.tallyAlignmentRecords(
                        a.current.take().unwrap(),
                        b.current.take().unwrap(),
                    )?;
                    a.advance()?;
                    b.advance()?;
                }
            }
        }
        self.metric.missing_left += Self::countRemaining(b)?;
        Ok(())
    }
    fn compareUnsortedAlignments(
        &mut self,
        left: &mut Primary<'_>,
        right: &mut Primary<'_>,
    ) -> Checked<()> {
        let mut pending = HashMap::new();
        Self::consumeAll(left, |mut r, k| {
            // The key has already checked the name. Only duplicate comparison
            // needs a full record while we wait for the right input.
            if !self.options.LENIENT_DUP {
                r.name = Some(Rc::clone(&k.0));
                r.full = None;
            }
            pending.insert(k, r);
            Ok(())
        })?;
        self.consumeUnmatchedRights(&mut pending, right)?;
        self.metric.missing_right += pending.len() as i64;
        Ok(())
    }
    fn consumeUnmatchedRights(
        &mut self,
        pending: &mut HashMap<Key, Alignment>,
        right: &mut Primary<'_>,
    ) -> Checked<()> {
        Self::consumeAll(right, |r, k| {
            if let Some(l) = pending.remove(&k) {
                self.tallyAlignmentRecords(l, r)?;
            } else {
                self.metric.missing_left += 1;
            }
            Ok(())
        })
    }
    fn consumeAll(
        it: &mut Primary<'_>,
        mut consume: impl FnMut(Alignment, Key) -> Checked<()>,
    ) -> Checked<()> {
        while let Some(r) = it.current.take() {
            let k = key(&r)?;
            consume(r, k)?;
            it.advance()?;
        }
        Ok(())
    }
    fn countRemaining(it: &mut Primary<'_>) -> Checked<i64> {
        let mut count = 0i64;
        while it.current.is_some() {
            count += 1;
            it.advance()?;
        }
        Ok(count)
    }
    fn compareAlignmentRecords(&self, a: &Alignment, b: &Alignment) -> AlignmentComparison {
        use AlignmentComparison::*;
        match (a.getReadUnmappedFlag(), b.getReadUnmappedFlag()) {
            (true, true) => UNMAPPED_BOTH,
            (true, false) => UNMAPPED_LEFT,
            (false, true) => UNMAPPED_RIGHT,
            _ if self.alignmentsMatch(a, b) => MAPPINGS_MATCH,
            _ => MAPPINGS_DIFFER,
        }
    }
    fn alignmentsMatch(&self, a: &Alignment, b: &Alignment) -> bool {
        let opts = &self.options;
        let (x, y) = (a.getMappingQuality(), b.getMappingQuality());
        // In the original both strand operands are s1, so strand never changes this result.
        (a.getReferenceName() == b.getReferenceName()
            && a.getAlignmentStart() == b.getAlignmentStart())
            || (opts.LENIENT_LOW_MQ_ALIGNMENT
                && x <= opts.LOW_MQ_THRESHOLD
                && y <= opts.LOW_MQ_THRESHOLD)
            || (opts.LENIENT_UNKNOWN_MQ_ALIGNMENT && x == 255 && y == 255)
    }
    fn compareAndUpdateMappingQualityConcordance(&mut self, a: &Alignment, b: &Alignment) {
        *self
            .metric
            .mq
            .entry(format!(
                "{},{}",
                a.getMappingQuality(),
                b.getMappingQuality()
            ))
            .or_default() += 1.;
    }
    fn tallyAlignmentRecords(&mut self, a: Alignment, b: Alignment) -> Checked<()> {
        let left = readable_name(&a)?;
        let right = readable_name(&b)?;
        if left != right {
            return Err(bad_input(format!(
                "Read names do not match: {left} : {right}"
            )));
        }
        self.catalogDuplicateDifferences(&a, &b)?;
        let kind = self.compareAlignmentRecords(&a, &b);
        self.metric.updateMetric(Some(kind)).map_err(java)?;
        if self.options.COMPARE_MQ {
            self.compareAndUpdateMappingQualityConcordance(&a, &b);
        }
        Ok(())
    }
    fn catalogDuplicateDifferences(&mut self, a: &Alignment, b: &Alignment) -> Checked<()> {
        if a.getDuplicateReadFlag() != b.getDuplicateReadFlag() {
            if let Some((left, right)) = &mut self.duplicates {
                left.add(a.full.as_deref().expect("lenient").clone())?;
                right.add(b.full.as_deref().expect("lenient").clone())?;
            } else {
                self.metric.duplicate_markings_differ =
                    self.metric.duplicate_markings_differ.wrapping_add(1);
            }
        }
        Ok(())
    }
    // Equivalence: EQP-BAM-PROJECTION
    fn compareCoordinateSortedAlignments(
        &mut self,
        left: &mut Primary<'_>,
        right: &mut Primary<'_>,
        headers: [&SAMFileHeader; 2],
    ) -> Result<(), ThrowableRef> {
        let mut saved_left = Pending::default();
        let mut saved_right = HashMap::new();
        while let Some(a) = left.current.take() {
            if right.current.is_none() {
                self.find_right(a, &mut saved_right)?;
                left.advance()?;
                continue;
            }
            let position = (
                headers[0].getSequenceIndex(a.getReferenceName()),
                a.getAlignmentStart(),
            );
            let compare =
                |r: &Alignment| Self::compareAlignmentCoordinates(position, r, headers[1]);
            // See EQP-BAM-PROJECTION
            // A singleton group matching the first right at this position
            // would insert once, remove once and leave no saved left.
            let first = key(&a)?;
            left.advance()?;
            let alone = left.current.as_ref().is_none_or(|row| compare(row) != 0);
            #[cfg(test)]
            let alone = alone && !left.general;
            if alone
                && let Some(b) = right.current.as_ref()
                && compare(b) == 0
                && first.1 == pair_status(b)
                && &*first.0 == readable_name(b)?
            {
                #[cfg(test)]
                {
                    left.singletons += 1;
                }
                self.tallyAlignmentRecords(a, right.current.take().unwrap())?;
                right.advance()?;
                while let Some(b) = right.current.as_ref() {
                    if compare(b) != 0 {
                        break;
                    }
                    saved_right.insert(key(b)?, right.current.take().unwrap());
                    right.advance()?;
                }
                continue;
            }
            let mut group = Pending::default();
            group.keys.push(first.clone());
            group.records.insert(first, a);
            while let Some(next) = left.current.take() {
                if compare(&next) != 0 {
                    left.current = Some(next);
                    break;
                }
                group.insert(next)?;
                left.advance()?;
            }
            // Picard skips earlier positions only before the equal-position
            // run. An unmapped tail can compare earlier after a match.
            while let Some(b) = right.current.take() {
                if compare(&b) <= 0 {
                    right.current = Some(b);
                    break;
                }
                saved_right.insert(key(&b)?, b);
                right.advance()?;
            }
            while let Some(b) = right.current.take() {
                if compare(&b) != 0 {
                    right.current = Some(b);
                    break;
                }
                let k = key(&b)?;
                if let Some(a) = group.records.remove(&k) {
                    self.tallyAlignmentRecords(a, b)?;
                } else {
                    saved_right.insert(k, b);
                }
                right.advance()?;
            }
            for a in group.remaining() {
                saved_left.insert(a)?;
            }
        }
        self.consumeUnmatchedRights(&mut saved_left.records, right)?;
        for a in saved_left.remaining() {
            self.find_right(a, &mut saved_right)?;
        }
        self.metric.missing_left += saved_right.len() as i64;
        Ok(())
    }

    fn find_right(
        &mut self,
        a: Alignment,
        right: &mut HashMap<Key, Alignment>,
    ) -> Result<(), ThrowableRef> {
        if let Some(b) = right.remove(&key(&a)?) {
            self.tallyAlignmentRecords(a, b)?;
        } else {
            self.metric.missing_right += 1;
        }
        Ok(())
    }
    fn compareHeaders(&mut self, a: &SAMFileHeader, b: &SAMFileHeader) -> bool {
        let mut equal = self.compareValues("File format version", a.getVersion(), b.getVersion());
        equal &= self.compareValues("File creator", a.getCreator(), b.getCreator());
        equal &= self.compareValues("Sort order", a.getAttribute("SO"), b.getAttribute("SO"));
        self.sequence_dictionaries_differ = !self.compareSequenceDictionaries(a, b);
        equal &= !self.sequence_dictionaries_differ;
        equal &= self.compareReadGroups(a, b);
        if !self.options.LENIENT_HEADER {
            equal &= self.compareProgramRecords(a, b);
        }
        equal
    }
    fn compareProgramRecords(&mut self, a: &SAMFileHeader, b: &SAMFileHeader) -> bool {
        let (left, right) = (a.getProgramRecords(), b.getProgramRecords());
        if !self.sameSize("Number of program records", left.len(), right.len()) {
            return false;
        }
        let mut equal = true;
        for (l, r) in left.iter().zip(right) {
            equal &= self.compareProgramRecord(Some(l), Some(r));
        }
        equal
    }
    fn compareProgramRecord(
        &mut self,
        l: Option<&SAMProgramRecord>,
        r: Option<&SAMProgramRecord>,
    ) -> bool {
        let (Some(l), Some(r)) = (l, r) else {
            if l.is_none() && r.is_none() {
                return true;
            }
            self.reportDifferenceObjects(
                l.and_then(|v| v.getProgramGroupId()),
                r.and_then(|v| v.getProgramGroupId()),
                "Program Record",
            );
            return false;
        };
        let mut equal =
            self.compareValues("Program Name", l.getProgramGroupId(), r.getProgramGroupId());
        for tag in ["VN", "CL"] {
            equal &= self.compareValues(
                &format!("{tag} Program Record attribute"),
                l.getAttribute(tag),
                r.getAttribute(tag),
            );
        }
        equal
    }
    fn compareReadGroups(&mut self, a: &SAMFileHeader, b: &SAMFileHeader) -> bool {
        let (left, right) = (a.getReadGroups(), b.getReadGroups());
        if !self.sameSize("Number of read groups", left.len(), right.len()) {
            return false;
        }
        let mut equal = true;
        for (l, r) in left.iter().zip(right) {
            equal &= self.compareReadGroup(l, r);
        }
        equal
    }
    fn compareReadGroup(&mut self, a: &SAMReadGroupRecord, b: &SAMReadGroupRecord) -> bool {
        let mut equal = self.compareValues("Read Group ID", a.getReadGroupId(), b.getReadGroupId());
        let id = a.getReadGroupId().unwrap_or("null");
        for (tag, label) in [
            ("SM", "Sample"),
            ("LB", "Library"),
            ("DS", "DS"),
            ("PU", "PU"),
            ("PI", "PI"),
            ("CN", "CN"),
            ("DT", "DT"),
            ("PL", "PL"),
        ] {
            equal &= self.compareValues(
                &format!("{label} for read group {id}"),
                a.getAttribute(tag),
                b.getAttribute(tag),
            );
        }
        equal
    }
    fn compareSequenceDictionaries(&mut self, a: &SAMFileHeader, b: &SAMFileHeader) -> bool {
        let left = a.getSequenceDictionary().getSequences();
        let right = b.getSequenceDictionary().getSequences();
        if !self.sameSize("Length of sequence dictionaries", left.len(), right.len()) {
            return false;
        }
        let mut equal = true;
        for (i, (l, r)) in left.iter().zip(right).enumerate() {
            equal &= self.compareSequenceRecord(l, r, i + 1);
        }
        equal
    }
    fn compareSequenceRecord(
        &mut self,
        a: &SAMSequenceRecord,
        b: &SAMSequenceRecord,
        which: usize,
    ) -> bool {
        let seq = a.getSequenceName();
        if !self.compareValues(
            &format!("Name of sequence record {which}"),
            seq,
            b.getSequenceName(),
        ) {
            return false;
        }
        let name = seq.unwrap_or("null");
        let mut equal = self.compareValues(
            &format!("Length of sequence {name}"),
            Some(&a.getSequenceLength().to_string()),
            Some(&b.getSequenceLength().to_string()),
        );
        if !self.options.LENIENT_HEADER {
            for (tag, label) in [
                ("SP", "Species"),
                ("AS", "Assembly"),
                ("M5", "MD5"),
                ("UR", "URI"),
            ] {
                equal &= self.compareValues(
                    &format!("{label} of sequence {name}"),
                    a.getAttribute(tag),
                    b.getAttribute(tag),
                );
            }
        }
        equal
    }
    fn sameSize(&mut self, label: &str, a: usize, b: usize) -> bool {
        a == b || self.compareValues(label, Some(&a.to_string()), Some(&b.to_string()))
    }
    fn compareValues(&mut self, label: &str, a: Option<&str>, b: Option<&str>) -> bool {
        if a == b {
            return true;
        }
        self.reportDifferenceObjects(a, b, label);
        false
    }
    fn reportDifference(&mut self, a: &str, b: &str, label: &str) {
        self.messages
            .push_str(&format!("{label} differs.\nFile 1: {a}\nFile 2: {b}\n"));
    }
    fn reportDifferenceObjects(&mut self, a: Option<&str>, b: Option<&str>, label: &str) {
        self.reportDifference(a.unwrap_or("null"), b.unwrap_or("null"), label);
    }

    pub fn writeReport(&self, output: Option<&Path>) -> Checked<()> {
        self.writeReportWithHeaders(output, Some(&[]))
    }
    pub fn writeReportWithHeaders(
        &self,
        output: Option<&Path>,
        headers: Option<&[Option<JStr>]>,
    ) -> Checked<()> {
        let mut file = MetricsFile::<String>::new();
        let headers=headers.ok_or_else(||null(r#"Cannot invoke "java.util.List.forEach(java.util.function.Consumer)" because "headers" is null"#))?;
        let dest = output.ok_or_else(|| {
            ThrowableRef::from(exceptions::without_message(
                "java.lang.NullPointerException",
            ))
        })?;
        let converted = headers
            .iter()
            .map(|h| {
                h.as_ref()
                    .map(|v| {
                        StringHeader::withValue(&encoded(v))
                            .map_err(|s| failure("java.lang.IllegalArgumentException", Some(s)))
                    })
                    .transpose()
            })
            .collect::<Checked<Vec<_>>>()?;
        let written = |e: std::io::Error| exceptions::metrics_file(dest, e);
        if let Some(stop) = converted.iter().position(Option::is_none) {
            let mut stream = TextOutput::new(std::fs::File::create(dest).map_err(written)?);
            let mut headers = converted[..stop].iter().flatten();
            // The headers before the null one. Java closes only the FileWriter.
            let _ = headers.try_for_each(|header| {
                stream.write_str(&format!(
                    "{}htsjdk.samtools.metrics.StringHeader\n{}{}\n",
                    MetricsFile::<String>::MAJOR_HEADER_PREFIX,
                    MetricsFile::<String>::MINOR_HEADER_PREFIX,
                    header.getValue().unwrap_or("null")
                ))
            });
            let _ = stream.close_encoder();
            return Err(null(
                r#"Cannot invoke "Object.getClass()" because "h" is null"#,
            ));
        }
        for h in converted.into_iter().flatten() {
            file.addHeader(h);
        }
        let m = &self.metric;
        let as_value = |value: &Option<JStr>| {
            value
                .as_ref()
                .map_or(FormatValue::Null, |v| FormatValue::String(encoded(v)))
        };
        file.addMetric(MetricBase::withFields(
            "picard.sam.SamComparisonMetric",
            [
                MetricField::new("LEFT_FILE", as_value(&m.left_file)),
                MetricField::new("RIGHT_FILE", as_value(&m.right_file)),
                MetricField::new("MAPPINGS_MATCH", m.mappings_match),
                MetricField::new("MAPPINGS_DIFFER", m.mappings_differ),
                MetricField::new("UNMAPPED_BOTH", m.unmapped_both),
                MetricField::new("UNMAPPED_LEFT", m.unmapped_left),
                MetricField::new("UNMAPPED_RIGHT", m.unmapped_right),
                MetricField::new("MISSING_LEFT", m.missing_left),
                MetricField::new("MISSING_RIGHT", m.missing_right),
                MetricField::new("DUPLICATE_MARKINGS_DIFFER", m.duplicate_markings_differ),
                MetricField::new("ARE_EQUAL", m.equal),
            ],
        ));
        if self.options.COMPARE_MQ {
            let mut bins = Histogram::new();
            for (k, v) in &m.mq {
                bins.incrementBy(k.clone(), *v);
            }
            file.addHistogram(bins);
        }
        file.writeFile(dest).map_err(written)
    }
    pub fn getMappingsMatch(&self) -> i64 {
        self.metric.mappings_match
    }
    pub fn getUnmappedBoth(&self) -> i64 {
        self.metric.unmapped_both
    }
    pub fn getUnmappedLeft(&self) -> i64 {
        self.metric.unmapped_left
    }
    pub fn getUnmappedRight(&self) -> i64 {
        self.metric.unmapped_right
    }
    pub fn getMappingsDiffer(&self) -> i64 {
        self.metric.mappings_differ
    }
    pub fn getMissingLeft(&self) -> i64 {
        self.metric.missing_left
    }
    pub fn getMissingRight(&self) -> i64 {
        self.metric.missing_right
    }
    pub fn getDuplicateMarkingsDiffer(&self) -> i64 {
        self.metric.duplicate_markings_differ
    }
    pub fn areEqual(&self) -> bool {
        self.metric.equal
    }
}

#[test]
fn an_error_of_a_record_in_a_run_keeps_its_class() {
    let text = "Unrecognized CigarOperator: 15";
    let record = SAMRecordError::IllegalArgument(text.into());
    let run = SortingError::RuntimeIOException(std::io::Error::other(record));
    let error = sorting_error(run);
    assert_eq!(error.class(), "java.lang.IllegalArgumentException");
    assert_eq!(error.getMessage().unwrap().to_string_lossy(), text);
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::helpers::bam_projection::tests::{Random, directory, reads, write};
    use ruhtsjdk::htsjdk::samtools::SamReaderFactory;

    /// SAM text takes the sequential way with complete records.
    #[test]
    fn bam_batches_and_sam_text_compare_equal() {
        let directory = directory("comparison");
        let path = |name: &str| directory.join(name);
        let mut random = Random(77);
        let mut differing = 0;
        for round in 0..36 {
            let order = ["coordinate", "queryname", "unsorted"][round % 3];
            let (header, left) = reads(order, 60 + random.below(200), round as u32);
            let mut right = Vec::new();
            for read in &left {
                let mut read = read.clone();
                match random.below(60) {
                    0 => continue,
                    1 => read.setDuplicateReadFlag(!read.getDuplicateReadFlag()),
                    2 if !read.getReadUnmappedFlag() => {
                        read.setMappingQuality(random.below(61) as i32)
                    }
                    3 => read.setReadName(format!("s{}", random.below(99)).as_str()),
                    4 => read.setFlags(read.getFlags() ^ 192),
                    5 => right.push(read.clone()),
                    6 if right.last().is_some_and(|last: &SAMRecord| {
                        last.getAlignmentStart() == read.getAlignmentStart()
                    }) =>
                    {
                        right.insert(right.len() - 1, read.clone());
                        continue;
                    }
                    _ => {}
                }
                right.push(read);
            }
            if order == "queryname" {
                right.sort_by(|a, b| {
                    a.tryGetReadName()
                        .unwrap()
                        .cmp(&b.tryGetReadName().unwrap())
                });
            }
            for (name, reads) in [("left", &left), ("right", &right)] {
                for form in ["bam", "sam"] {
                    write(&path(&format!("{name}.{form}")), &header, reads);
                }
            }
            for options in [
                Options {
                    COMPARE_MQ: true,
                    ..Options::default()
                },
                Options {
                    LENIENT_DUP: true,
                    LENIENT_LOW_MQ_ALIGNMENT: true,
                    ..Options::default()
                },
            ] {
                let compare = |forms: [&str; 2]| {
                    let factory = SamReaderFactory::makeDefault();
                    let mut a = factory.open(path(&format!("left.{}", forms[0]))).unwrap();
                    let mut b = factory.open(path(&format!("right.{}", forms[1]))).unwrap();
                    let mut out = Vec::new();
                    let names = [JStr::from("left"), JStr::from("right")].map(Some);
                    let [x, y] = names;
                    let result = SamComparison::try_with_output(
                        Some(&mut a),
                        Some(&mut b),
                        x,
                        y,
                        Some(&options),
                        &mut out,
                    );
                    let report = path("report.txt");
                    let result = result.map(|c| {
                        c.writeReport(Some(&report)).unwrap();
                        std::fs::read_to_string(&report).unwrap()
                    });
                    (result.map_err(|e| e.to_string()), out)
                };
                let expected = compare(["sam", "sam"]);
                differing += usize::from(!expected.1.is_empty() || expected.0.is_err());
                for forms in [["bam", "bam"], ["bam", "sam"], ["sam", "bam"]] {
                    assert_eq!(compare(forms), expected, "{round} {forms:?}");
                }
            }
        }
        std::fs::remove_dir_all(directory).unwrap();
        assert!(differing > 5, "{differing}");
    }

    /// Few positions and names, so that groups, repeated keys and other mates meet.
    #[test]
    fn singletons_give_the_result_of_the_general_way() {
        let directory = directory("singletons");
        let mut random = Random(13);
        let (mut singletons, mut others) = (0, 0);
        for round in 0..300 {
            let (header, _) = reads("coordinate", 0, 0);
            let names = 1 + random.below(300);
            let places = 1 + random.below(300);
            let files = ["left.bam", "right.bam"].map(|name| directory.join(name));
            for file in &files {
                let mut all = Vec::new();
                for _ in 0..random.below(150) {
                    let mut read = SAMRecord::new(Some(header.clone()));
                    let name = random.below(names);
                    read.setReadName(format!("r{name}").as_str());
                    let mate = if random.below(5) == 0 {
                        random.below(3)
                    } else {
                        name % 3
                    };
                    read.setFlags([65, 129, 0][mate as usize]);
                    read.setMateUnmappedFlag(read.getReadPairedFlag());
                    read.setReadBases(b"ACGT".to_vec());
                    read.setBaseQualities(vec![30; 4]);
                    // Most names keep to one mate and one place.
                    let place = if random.below(4) == 0 {
                        random.below(places)
                    } else {
                        name * 7 % places
                    };
                    if random.below(12) == 0 {
                        read.setReadUnmappedFlag(true);
                    } else {
                        read.setReferenceIndex((place % 3) as i32).unwrap();
                        read.setAlignmentStart(place as i32 + 1);
                        read.setMappingQuality(random.below(3) as i32);
                        read.setCigarString("4M");
                    }
                    all.push(read);
                }
                all.sort_by_key(|r| {
                    let index = r.getReferenceIndex().unwrap();
                    (index < 0, index, r.getAlignmentStart())
                });
                write(file, &header, &all);
            }
            let mut compare = |general: bool| {
                let factory = SamReaderFactory::makeDefault();
                let mut readers = files.each_ref().map(|f| factory.open(f).unwrap());
                let [a, b] = &mut readers;
                // Only its options and its counts so far are used again.
                let mut comparison = SamComparison::new(Some(a), Some(b)).unwrap();
                comparison.metric = SamComparisonMetric::default();
                comparison.options.COMPARE_MQ = true;
                let mut readers = files.each_ref().map(|f| factory.open(f).unwrap());
                let [a, b] = readers.each_mut().map(|r| Primary::new(r, false).unwrap());
                let (mut a, mut b) = (a, b);
                a.general = general;
                let headers = [header.as_ref(); 2];
                comparison
                    .compareCoordinateSortedAlignments(&mut a, &mut b, headers)
                    .unwrap();
                singletons += a.singletons;
                let m = &comparison.metric;
                let counts = [m.missing_left, m.missing_right, m.duplicate_markings_differ];
                let mut qualities: Vec<_> = m.mq.iter().map(|q| format!("{q:?}")).collect();
                qualities.sort();
                let mappings = [
                    comparison.getMappingsMatch(),
                    comparison.getMappingsDiffer(),
                    comparison.getUnmappedBoth(),
                    comparison.getUnmappedLeft(),
                    comparison.getUnmappedRight(),
                ];
                (counts, mappings, qualities)
            };
            let expected = compare(true);
            others += expected.0[0] + expected.1[1];
            assert_eq!(compare(false), expected, "{round}");
        }
        std::fs::remove_dir_all(directory).unwrap();
        assert!(singletons > 500 && others > 500, "{singletons} {others}");
    }
}
