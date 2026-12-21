//! Port of picard/sam/util/SamComparison.java (owner: T22).
#![allow(non_snake_case)]

use super::sam_comparison_argument_collection::SAMComparisonArgumentCollection as Options;
pub use crate::picard::sam::sam_comparison_metric::AlignmentComparison;
use crate::picard::sam::sam_comparison_metric::SamComparisonMetric;
use ruhtsjdk::htsjdk::samtools::{
    BAMRecordCodec, DuplicateSetIterator, FactorySamReader, SAMFileHeader, SAMFileWriterImpl,
    SAMProgramRecord, SAMReadGroupRecord, SAMRecord, SAMRecordComparator,
    SAMRecordDuplicateComparator, SAMRecordError, SAMSequenceRecord, SamReadIterator, SamReader,
    SamReaderType, SortOrder,
    metrics::{MetricBase, MetricField, MetricsFile, StringHeader},
    util::{FormatValue, Histogram, SortingCollection},
};
use rupicard_jdk::java::lang::{
    j_str::JStr,
    throwable::{JavaException, ThrowableRef},
};
use std::{
    cell::OnceCell,
    cmp::Ordering,
    collections::{HashMap, HashSet},
    io::Write,
    path::Path,
    rc::Rc,
    sync::Arc,
};

fn failure(class: &'static str, msg: Option<String>) -> ThrowableRef {
    ThrowableRef::message(class, msg.map(|s| Arc::new(JStr::from(s))))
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
    ThrowableRef::message(e.class, e.message.map(Arc::new))
}
fn text(value: &JStr) -> String {
    char::decode_utf16(value.as_units().iter().copied())
        .map(|c| c.unwrap_or('?'))
        .collect()
}
type Checked<T> = Result<T, ThrowableRef>;

// When validation fails, BufferedWriter discards its pending characters.
// FileWriter closes independently, draining complete UTF-16 blocks only.
// Closing the encoder replaces any trailing high surrogate with '?'.
fn committed_prefix(data: &[u8]) -> Vec<u8> {
    let value = std::str::from_utf8(data).expect("metrics text is UTF-8");
    let units = value.encode_utf16().count() / 8192 * 8192;
    char::decode_utf16(value.encode_utf16().take(units))
        .map(|c| c.unwrap_or('?'))
        .collect::<String>()
        .into_bytes()
}
fn write_committed_prefix(stream: &mut std::fs::File, data: &[u8]) -> Checked<()> {
    write_bytes(stream, &committed_prefix(data))
}
fn write_bytes(stream: &mut std::fs::File, data: &[u8]) -> Checked<()> {
    stream
        .write_all(data)
        .and_then(|()| stream.flush())
        .map_err(|e| {
            let detail = e.to_string();
            let cause = failure(
                "java.io.IOException",
                Some(
                    detail
                        .split(" (os error ")
                        .next()
                        .unwrap_or(&detail)
                        .to_owned(),
                ),
            );
            ThrowableRef::with_cause(
                "htsjdk.samtools.SAMException",
                Some(Arc::new(JStr::from("Could not write metrics file."))),
                Some(cause),
            )
        })
}
// PrimaryAlignmentKey orders UNPAIRED < FIRST < SECOND. SAM QNAMEs are ASCII.
// The two maps that Picard iterates have insertion order, including on replacement.
type Key = (String, u8);
fn pair_status(rec: &SAMRecord) -> u8 {
    if !rec.getReadPairedFlag() {
        0
    } else if rec.getFlags() & 0x80 != 0 {
        2
    } else {
        1
    }
}
fn key(rec: &SAMRecord) -> Key {
    (
        rec.getReadName().unwrap_or_default().to_owned(),
        pair_status(rec),
    )
}

#[derive(Default)]
struct Pending {
    keys: Vec<Key>,
    records: HashMap<Key, SAMRecord>,
}
impl Pending {
    fn insert(&mut self, rec: SAMRecord) {
        let k = key(&rec);
        if !self.records.contains_key(&k) {
            self.keys.push(k.clone());
        }
        self.records.insert(k, rec);
    }
    // All insertions precede the first removal for each of these maps.
    fn remaining(mut self) -> impl Iterator<Item = SAMRecord> {
        self.keys
            .into_iter()
            .filter_map(move |k| self.records.remove(&k))
    }
}

struct Primary<'a> {
    iter: SamReadIterator<'a>,
    current: Option<SAMRecord>,
}

impl<'a> Primary<'a> {
    fn new(reader: &'a mut FactorySamReader<'_>) -> Result<Self, ThrowableRef> {
        let iter = reader
            .iterator()
            .map_err(|e| failure(e.className(), e.getMessage()))?;
        let mut stream = Self {
            iter,
            current: None,
        };
        stream.advance()?;
        Ok(stream)
    }
    fn advance(&mut self) -> Result<(), ThrowableRef> {
        loop {
            self.current = self
                .iter
                .next()
                .transpose()
                .map_err(|e| failure(e.className(), e.getMessage()))?;
            if !self
                .current
                .as_ref()
                .is_some_and(SAMRecord::isSecondaryOrSupplementary)
            {
                return Ok(());
            }
        }
    }
}

type Compare = Box<dyn Fn(&SAMRecord, &SAMRecord) -> i32>;
struct Duplicates {
    header: Arc<SAMFileHeader>,
    sorted: SortingCollection<SAMRecord, BAMRecordCodec<'static>, Compare>,
    failed: Rc<OnceCell<SAMRecordError>>,
}

impl Duplicates {
    fn new(header: Arc<SAMFileHeader>, limit: i32, dir: &str) -> Result<Self, ThrowableRef> {
        let cmp = SAMRecordDuplicateComparator::withHeader(&header);
        let failed = Rc::new(OnceCell::new());
        let error = failed.clone();
        let compare: Compare = Box::new(move |a, b| {
            if error.get().is_some() {
                return 0;
            }
            cmp.compare(a, b).unwrap_or_else(|e| {
                let _ = error.set(e);
                0
            })
        });
        let sorted = SortingCollection::newInstanceFromPaths(
            BAMRecordCodec::new(header.clone()),
            compare,
            limit,
            [dir],
        )
        .map_err(|e| failure(e.className(), e.getMessage()))?;
        Ok(Self {
            header,
            sorted,
            failed,
        })
    }

    fn add(&mut self, rec: SAMRecord) -> Result<(), ThrowableRef> {
        self.sorted
            .add(rec)
            .map_err(|e| failure(e.className(), e.getMessage()))?;
        if let Some(e) = self.failed.get() {
            return Err(record_error(e));
        }
        Ok(())
    }

    fn sets(&mut self) -> Result<DuplicateSetIterator<'_>, ThrowableRef> {
        let records = self
            .sorted
            .iterator()
            .map_err(|e| failure(e.className(), e.getMessage()))?;
        if let Some(e) = self.failed.get() {
            return Err(record_error(e));
        }
        DuplicateSetIterator::withPresorted(records, self.header.clone(), true)
            .map_err(|e| failure(e.className(), e.getMessage()))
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
        let mut set = set.map_err(|e| failure(e.className(), e.getMessage()))?;
        let reads = set
            .getRecordsWithSort(false)
            .map_err(|e| record_error(&e))?;
        if reads.len() > 1 {
            let duplicates = Rc::new(
                reads
                    .iter()
                    .filter(|r| r.getDuplicateReadFlag())
                    .map(|r| name(r).to_owned())
                    .collect::<HashSet<_>>(),
            );
            for r in reads.iter().filter(|r| !r.getDuplicateReadFlag()) {
                targets.insert(name(r).to_owned(), duplicates.clone());
            }
        }
    }
    for set in right_sets {
        let mut set = set.map_err(|e| failure(e.className(), e.getMessage()))?;
        let reads = set
            .getRecordsWithSort(false)
            .map_err(|e| record_error(&e))?;
        if reads.len() > 1 {
            let candidates: Vec<_> = reads
                .iter()
                .filter(|r| r.getDuplicateReadFlag())
                .map(name)
                .filter_map(|n| targets.get(n).map(|allowed| (n, allowed)))
                .collect();
            for rep in reads.iter().filter(|r| !r.getDuplicateReadFlag()).map(name) {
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
        differences = differences
            .wrapping_add(reads.iter().filter(|r| !matched.contains(name(r))).count() as i64);
    }
    for side in [left, right] {
        if let Some(e) = side.failed.get() {
            return Err(record_error(e));
        }
        side.sorted.cleanup();
    }
    Ok(differences)
}
fn name(record: &SAMRecord) -> &str {
    record.getReadName().unwrap_or_default()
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
            &mut std::io::stdout().lock(),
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
    pub fn metric(&self) -> &SamComparisonMetric {
        &self.metric
    }
    pub fn into_metric(self) -> SamComparisonMetric {
        self.metric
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
                left.r#type()
                    .map_err(|e| failure(e.className(), e.getMessage()))?,
                SamReaderType::BAM_TYPE | SamReaderType::BAM_CSI_TYPE
            );
        let mut a = Primary::new(left)?;
        let mut b = Primary::new(right)?;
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
        right: &SAMRecord,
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
            let cmp = name(l)
                .encode_utf16()
                .cmp(name(r).encode_utf16())
                .then_with(|| pair_status(l).cmp(&pair_status(r)));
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
        Self::consumeAll(left, |r, k| {
            pending.insert(k, r);
            Ok(())
        })?;
        self.consumeUnmatchedRights(&mut pending, right)?;
        self.metric.missing_right += pending.len() as i64;
        Ok(())
    }
    fn consumeUnmatchedRights(
        &mut self,
        pending: &mut HashMap<Key, SAMRecord>,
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
        mut consume: impl FnMut(SAMRecord, Key) -> Checked<()>,
    ) -> Checked<()> {
        while let Some(r) = it.current.take() {
            let k = key(&r);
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
    fn compareAlignmentRecords(&self, a: &SAMRecord, b: &SAMRecord) -> AlignmentComparison {
        use AlignmentComparison::*;
        match (a.getReadUnmappedFlag(), b.getReadUnmappedFlag()) {
            (true, true) => UNMAPPED_BOTH,
            (true, false) => UNMAPPED_LEFT,
            (false, true) => UNMAPPED_RIGHT,
            _ if self.alignmentsMatch(a, b) => MAPPINGS_MATCH,
            _ => MAPPINGS_DIFFER,
        }
    }
    fn alignmentsMatch(&self, a: &SAMRecord, b: &SAMRecord) -> bool {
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
    fn compareAndUpdateMappingQualityConcordance(&mut self, a: &SAMRecord, b: &SAMRecord) {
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
    fn tallyAlignmentRecords(&mut self, a: SAMRecord, b: SAMRecord) -> Checked<()> {
        if a.getReadName() != b.getReadName() {
            return Err(bad_input(format!(
                "Read names do not match: {} : {}",
                name(&a),
                name(&b)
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
    fn catalogDuplicateDifferences(&mut self, a: &SAMRecord, b: &SAMRecord) -> Checked<()> {
        if a.getDuplicateReadFlag() != b.getDuplicateReadFlag() {
            if let Some((left, right)) = &mut self.duplicates {
                left.add(a.clone())?;
                right.add(b.clone())?;
            } else {
                self.metric.duplicate_markings_differ =
                    self.metric.duplicate_markings_differ.wrapping_add(1);
            }
        }
        Ok(())
    }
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
                |r: &SAMRecord| Self::compareAlignmentCoordinates(position, r, headers[1]);
            let mut group = Pending::default();
            group.insert(a);
            left.advance()?;
            while let Some(next) = left.current.take() {
                if compare(&next) != 0 {
                    left.current = Some(next);
                    break;
                }
                group.insert(next);
                left.advance()?;
            }
            // Picard skips earlier positions only before the equal-position
            // run. An unmapped tail can compare earlier after a match.
            while let Some(b) = right.current.take() {
                if compare(&b) <= 0 {
                    right.current = Some(b);
                    break;
                }
                saved_right.insert(key(&b), b);
                right.advance()?;
            }
            while let Some(b) = right.current.take() {
                if compare(&b) != 0 {
                    right.current = Some(b);
                    break;
                }
                let k = key(&b);
                if let Some(a) = group.records.remove(&k) {
                    self.tallyAlignmentRecords(a, b)?;
                } else {
                    saved_right.insert(k, b);
                }
                right.advance()?;
            }
            for a in group.remaining() {
                saved_left.insert(a);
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
        a: SAMRecord,
        right: &mut HashMap<Key, SAMRecord>,
    ) -> Result<(), ThrowableRef> {
        if let Some(b) = right.remove(&key(&a)) {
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
        let dest =
            output.ok_or_else(|| ThrowableRef::message("java.lang.NullPointerException", None))?;
        let converted = headers
            .iter()
            .map(|h| {
                h.as_ref()
                    .map(|v| {
                        StringHeader::withValue(&text(v))
                            .map_err(|s| failure("java.lang.IllegalArgumentException", Some(s)))
                    })
                    .transpose()
            })
            .collect::<Checked<Vec<_>>>()?;
        // Java opens (and truncates) the output before printing the first
        // header. An invalid row leaves the unflushed writer buffer behind.
        let mut stream = std::fs::File::create(dest).map_err(|e| {
            let absolute = rupicard_jdk::java::io::file::absolute(dest)
                .unwrap_or_else(|_| dest.display().to_string());
            let reason = e.to_string();
            let reason = reason.split(" (os error ").next().unwrap_or(&reason);
            let cause = failure(
                "java.io.FileNotFoundException",
                Some(format!("{} ({reason})", dest.display())),
            );
            ThrowableRef::with_cause(
                "htsjdk.samtools.SAMException",
                Some(Arc::new(JStr::from(format!(
                    "Could not write metrics to file: {absolute}"
                )))),
                Some(cause),
            )
        })?;
        if let Some(stop) = converted.iter().position(Option::is_none) {
            let mut prefix = Vec::new();
            for h in converted[..stop].iter().flatten() {
                writeln!(
                    &mut prefix,
                    "{}htsjdk.samtools.metrics.StringHeader\n{}{}",
                    MetricsFile::<String>::MAJOR_HEADER_PREFIX,
                    MetricsFile::<String>::MINOR_HEADER_PREFIX,
                    h.getValue().unwrap_or("null")
                )
                .expect("Vec write");
            }
            write_committed_prefix(&mut stream, &prefix)?;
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
                .map_or(FormatValue::Null, |v| FormatValue::String(text(v)))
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
        let mut data = Vec::new();
        if let Err(e) = file.write(&mut data) {
            write_committed_prefix(&mut stream, &data)?;
            return Err(failure(
                if e.kind() == std::io::ErrorKind::InvalidData {
                    "java.lang.IllegalArgumentException"
                } else {
                    "htsjdk.samtools.SAMException"
                },
                Some(e.to_string()),
            ));
        }
        write_bytes(&mut stream, &data)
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

#[cfg(test)]
mod report_tests {
    use super::committed_prefix;
    #[test]
    fn writer_discards_only_the_uncommitted_tail_on_failure() {
        for (n, bytes) in [(0, 0), (8191, 0), (8192, 8192), (16401, 16384)] {
            let value = "A".repeat(n);
            assert_eq!(
                committed_prefix(value.as_bytes()),
                &value.as_bytes()[..bytes]
            );
        }
        let value = "☃".repeat(8191) + "𐐀";
        assert_eq!(
            committed_prefix(value.as_bytes()),
            ("☃".repeat(8191) + "?").as_bytes()
        );
        let value = "𐐀".repeat(4096) + "Z";
        assert_eq!(
            committed_prefix(value.as_bytes()),
            "𐐀".repeat(4096).as_bytes()
        );
    }
}
