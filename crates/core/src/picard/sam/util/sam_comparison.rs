//! Port of `picard/sam/util/SamComparison.java` (owner: T22).

use super::sam_comparison_argument_collection::SAMComparisonArgumentCollection as Options;
use crate::helpers::hts_pipeline2::bam_sort_error;
use crate::helpers::{hts_records as hts, hts_records2::record_error};
use crate::picard::{
    cmdline::command_line_program::Clp, picard_exception::picard_exception,
    sam::sam_comparison_metric::SamComparisonMetric,
};
use ruhtsjdk::htsjdk::samtools::{
    BAMRecordCodec, DuplicateSetIterator, FactorySamReader, SAMFileHeader, SAMFileWriterImpl,
    SAMRecord, SAMRecordComparator, SAMRecordDuplicateComparator, SAMRecordError, SamReadIterator,
    SamReader, SamReaderType, SortOrder, util::SortingCollection,
};
use rupicard_boundary::{
    channel::{Channel, Fault, Transport},
    value::Value,
    wire::JavaString,
};
use rupicard_spi::runtime::{self, Stream};
use std::{
    cell::OnceCell,
    cmp::Ordering,
    collections::{HashMap, HashSet},
    rc::Rc,
    sync::Arc,
};

#[derive(Default)]
struct Differences(String);

impl Differences {
    fn check(&mut self, label: &str, a: Option<&str>, b: Option<&str>) -> bool {
        if a == b {
            return true;
        }
        self.0.push_str(&format!(
            "{label} differs.\nFile 1: {}\nFile 2: {}\n",
            a.unwrap_or("null"),
            b.unwrap_or("null")
        ));
        false
    }

    fn size(&mut self, label: &str, a: usize, b: usize) -> bool {
        a == b || self.check(label, Some(&a.to_string()), Some(&b.to_string()))
    }

    fn sequences(&mut self, a: &SAMFileHeader, b: &SAMFileHeader, loose: bool) -> bool {
        let left = a.getSequenceDictionary().getSequences();
        let right = b.getSequenceDictionary().getSequences();
        if !self.size("Length of sequence dictionaries", left.len(), right.len()) {
            return false;
        }
        let before = self.0.len();
        for (i, (l, r)) in left.iter().zip(right).enumerate() {
            let name = l.getSequenceName();
            if !self.check(
                &format!("Name of sequence record {}", i + 1),
                name,
                r.getSequenceName(),
            ) {
                continue;
            }
            let name = name.unwrap_or("null");
            self.check(
                &format!("Length of sequence {name}"),
                Some(&l.getSequenceLength().to_string()),
                Some(&r.getSequenceLength().to_string()),
            );
            if !loose {
                for (key, label) in [
                    ("SP", "Species"),
                    ("AS", "Assembly"),
                    ("M5", "MD5"),
                    ("UR", "URI"),
                ] {
                    self.check(
                        &format!("{label} of sequence {name}"),
                        l.getAttribute(key),
                        r.getAttribute(key),
                    );
                }
            }
        }
        before == self.0.len()
    }

    fn headers(&mut self, a: &SAMFileHeader, b: &SAMFileHeader, loose: bool) -> bool {
        self.check("File format version", a.getVersion(), b.getVersion());
        self.check("File creator", a.getCreator(), b.getCreator());
        self.check("Sort order", a.getAttribute("SO"), b.getAttribute("SO"));
        let same_dictionary = self.sequences(a, b, loose);
        let (left, right) = (a.getReadGroups(), b.getReadGroups());
        if self.size("Number of read groups", left.len(), right.len()) {
            for (l, r) in left.iter().zip(right) {
                self.check("Read Group ID", l.getReadGroupId(), r.getReadGroupId());
                let id = l.getReadGroupId().unwrap_or("null");
                for (key, label) in [
                    ("SM", "Sample"),
                    ("LB", "Library"),
                    ("DS", "DS"),
                    ("PU", "PU"),
                    ("PI", "PI"),
                    ("CN", "CN"),
                    ("DT", "DT"),
                    ("PL", "PL"),
                ] {
                    self.check(
                        &format!("{label} for read group {id}"),
                        l.getAttribute(key),
                        r.getAttribute(key),
                    );
                }
            }
        }
        let (left, right) = (a.getProgramRecords(), b.getProgramRecords());
        if !loose && self.size("Number of program records", left.len(), right.len()) {
            for (l, r) in left.iter().zip(right) {
                self.check("Program Name", l.getProgramGroupId(), r.getProgramGroupId());
                for key in ["VN", "CL"] {
                    self.check(
                        &format!("{key} Program Record attribute"),
                        l.getAttribute(key),
                        r.getAttribute(key),
                    );
                }
            }
        }
        same_dictionary
    }
}

// PrimaryAlignmentKey orders UNPAIRED < FIRST < SECOND. SAM QNAMEs are ASCII.
// The two maps that Picard iterates have insertion order, including on replacement.
type Key = (String, u8);
fn key(rec: &SAMRecord) -> Key {
    let pair = if !rec.getReadPairedFlag() {
        0
    } else if rec.getFlags() & 0x80 != 0 {
        2
    } else {
        1
    };
    (rec.getReadName().unwrap_or_default().to_owned(), pair)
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
    fn new<T: Transport>(
        ch: &mut Channel<T>,
        reader: &'a mut FactorySamReader<'_>,
    ) -> Result<Self, Fault> {
        let iter = reader.iterator().map_err(|e| hts::read_error(ch, e))?;
        let mut stream = Self {
            iter,
            current: None,
        };
        stream.advance(ch)?;
        Ok(stream)
    }
    fn advance<T: Transport>(&mut self, ch: &mut Channel<T>) -> Result<(), Fault> {
        loop {
            self.current = self
                .iter
                .next()
                .transpose()
                .map_err(|e| hts::read_error(ch, e))?;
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
    fn new<T: Transport>(
        ch: &mut Channel<T>,
        header: Arc<SAMFileHeader>,
        limit: i32,
        dir: &str,
    ) -> Result<Self, Fault> {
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
        .map_err(|e| hts::exception(ch, e.className(), e.getMessage()))?;
        Ok(Self {
            header,
            sorted,
            failed,
        })
    }

    fn add<T: Transport>(&mut self, ch: &mut Channel<T>, rec: SAMRecord) -> Result<(), Fault> {
        self.sorted.add(rec).map_err(|e| bam_sort_error(ch, e))?;
        if let Some(e) = self.failed.get() {
            return Err(record_error(ch, e.clone()));
        }
        Ok(())
    }

    fn sets<T: Transport>(
        &mut self,
        ch: &mut Channel<T>,
    ) -> Result<DuplicateSetIterator<'_>, Fault> {
        let records = self.sorted.iterator().map_err(|e| bam_sort_error(ch, e))?;
        if let Some(e) = self.failed.get() {
            return Err(record_error(ch, e.clone()));
        }
        DuplicateSetIterator::withPresorted(records, self.header.clone(), true)
            .map_err(|e| hts::exception(ch, e.className(), e.getMessage()))
    }
}

fn count_swaps<T: Transport>(
    ch: &mut Channel<T>,
    left: &mut Duplicates,
    right: &mut Duplicates,
) -> Result<i64, Fault> {
    let mut targets = HashMap::new();
    let mut matched = HashSet::new();
    let mut differences = 0i64;
    // Use the default comparator again inside DuplicateSetIterator. Asking for
    // the unsorted records preserves the input duplicate marks.
    let left_sets = left.sets(ch)?;
    let right_sets = right.sets(ch)?;
    for set in left_sets {
        let mut set = set.map_err(|e| hts::exception(ch, e.className(), e.getMessage()))?;
        let reads = set
            .getRecordsWithSort(false)
            .map_err(|e| record_error(ch, e))?;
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
        let mut set = set.map_err(|e| hts::exception(ch, e.className(), e.getMessage()))?;
        let reads = set
            .getRecordsWithSort(false)
            .map_err(|e| record_error(ch, e))?;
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
            return Err(record_error(ch, e.clone()));
        }
        side.sorted.cleanup();
    }
    Ok(differences)
}
fn name(record: &SAMRecord) -> &str {
    record.getReadName().unwrap_or_default()
}

struct Comparison {
    options: Options,
    metric: SamComparisonMetric,
    duplicates: Option<(Duplicates, Duplicates)>,
}

impl Comparison {
    fn tally<T: Transport>(
        &mut self,
        ch: &mut Channel<T>,
        a: SAMRecord,
        b: SAMRecord,
    ) -> Result<(), Fault> {
        let metric = &mut self.metric;
        let (x, y) = (a.getMappingQuality(), b.getMappingQuality());
        let opts = &self.options;
        // Picard 3.5.0 compares s1's strand with itself in alignmentsMatch.
        let counter = match (a.getReadUnmappedFlag(), b.getReadUnmappedFlag()) {
            (true, true) => &mut metric.unmapped_both,
            (true, false) => &mut metric.unmapped_left,
            (false, true) => &mut metric.unmapped_right,
            (false, false)
                if (a.getReferenceName() == b.getReferenceName()
                    && a.getAlignmentStart() == b.getAlignmentStart())
                    || (opts.LENIENT_LOW_MQ_ALIGNMENT
                        && x <= opts.LOW_MQ_THRESHOLD
                        && y <= opts.LOW_MQ_THRESHOLD)
                    || (opts.LENIENT_UNKNOWN_MQ_ALIGNMENT && x == 255 && y == 255) =>
            {
                &mut metric.mappings_match
            }
            _ => &mut metric.mappings_differ,
        };
        if a.getDuplicateReadFlag() != b.getDuplicateReadFlag() {
            if let Some((left, right)) = &mut self.duplicates {
                left.add(ch, a)?;
                right.add(ch, b)?;
            } else {
                metric.duplicate_markings_differ = metric.duplicate_markings_differ.wrapping_add(1);
            }
        }
        *counter = counter.wrapping_add(1);
        if opts.COMPARE_MQ {
            *metric.mq.entry(format!("{x},{y}")).or_default() += 1.;
        }
        Ok(())
    }

    fn query<T: Transport>(
        &mut self,
        ch: &mut Channel<T>,
        left: &mut Primary<'_>,
        right: &mut Primary<'_>,
        left_is_bam: bool,
    ) -> Result<(), Fault> {
        while let Some(a) = left.current.take() {
            let Some(b) = right.current.take() else {
                // countRemaining drains the left, then Picard still calls getCurrent.
                loop {
                    left.advance(ch)?;
                    if left.current.is_none() {
                        break;
                    }
                }
                // Observed with an empty right file. At EOF the BAM iterator
                // returns null where the SAM text iterator throws.
                if left_is_bam {
                    return Err(hts::exception(
                        ch,
                        "java.lang.NullPointerException",
                        Some(r#"Cannot invoke "htsjdk.samtools.SAMRecord.isSecondaryOrSupplementary()" because "rec" is null"#.into()),
                    ));
                }
                return Err(hts::exception(
                    ch,
                    "java.lang.IllegalStateException",
                    Some("Cannot call next() on exhausted iterator".into()),
                ));
            };
            match key(&a).cmp(&key(&b)) {
                Ordering::Less => {
                    right.current = Some(b);
                    self.metric.missing_right += 1;
                    left.advance(ch)?;
                }
                Ordering::Greater => {
                    self.metric.missing_left += 1;
                    left.current = Some(a);
                    right.advance(ch)?;
                }
                Ordering::Equal => {
                    self.tally(ch, a, b)?;
                    left.advance(ch)?;
                    right.advance(ch)?;
                }
            }
        }
        while right.current.is_some() {
            self.metric.missing_left += 1;
            right.advance(ch)?;
        }
        Ok(())
    }

    fn consume_right<T: Transport>(
        &mut self,
        ch: &mut Channel<T>,
        left: &mut HashMap<Key, SAMRecord>,
        right: &mut Primary<'_>,
    ) -> Result<(), Fault> {
        while let Some(b) = right.current.take() {
            if let Some(a) = left.remove(&key(&b)) {
                self.tally(ch, a, b)?;
            } else {
                self.metric.missing_left += 1;
            }
            right.advance(ch)?;
        }
        Ok(())
    }

    fn unsorted<T: Transport>(
        &mut self,
        ch: &mut Channel<T>,
        left: &mut Primary<'_>,
        right: &mut Primary<'_>,
    ) -> Result<(), Fault> {
        let mut pending = HashMap::new();
        while let Some(a) = left.current.take() {
            pending.insert(key(&a), a);
            left.advance(ch)?;
        }
        self.consume_right(ch, &mut pending, right)?;
        self.metric.missing_right += pending.len() as i64;
        Ok(())
    }

    fn coordinate<T: Transport>(
        &mut self,
        ch: &mut Channel<T>,
        left: &mut Primary<'_>,
        right: &mut Primary<'_>,
        headers: [&SAMFileHeader; 2],
    ) -> Result<(), Fault> {
        let mut saved_left = Pending::default();
        let mut saved_right = HashMap::new();
        while let Some(a) = left.current.take() {
            if right.current.is_none() {
                self.find_right(ch, a, &mut saved_right)?;
                left.advance(ch)?;
                continue;
            }
            let position = (
                headers[0].getSequenceIndex(a.getReferenceName()),
                a.getAlignmentStart(),
            );
            let compare = |r: &SAMRecord| {
                // Picard uses the right header for the second operand even
                // when forming a group of left records.
                let diff = position
                    .0
                    .wrapping_sub(headers[1].getSequenceIndex(r.getReferenceName()));
                if diff == 0 {
                    position.1.wrapping_sub(r.getAlignmentStart())
                } else {
                    diff
                }
            };
            let mut group = Pending::default();
            group.insert(a);
            left.advance(ch)?;
            while let Some(next) = left.current.take() {
                if compare(&next) != 0 {
                    left.current = Some(next);
                    break;
                }
                group.insert(next);
                left.advance(ch)?;
            }
            // Picard skips earlier positions only before the equal-position
            // run. An unmapped tail can compare earlier after a match.
            while let Some(b) = right.current.take() {
                if compare(&b) <= 0 {
                    right.current = Some(b);
                    break;
                }
                saved_right.insert(key(&b), b);
                right.advance(ch)?;
            }
            while let Some(b) = right.current.take() {
                if compare(&b) != 0 {
                    right.current = Some(b);
                    break;
                }
                let k = key(&b);
                if let Some(a) = group.records.remove(&k) {
                    self.tally(ch, a, b)?;
                } else {
                    saved_right.insert(k, b);
                }
                right.advance(ch)?;
            }
            for a in group.remaining() {
                saved_left.insert(a);
            }
        }
        self.consume_right(ch, &mut saved_left.records, right)?;
        for a in saved_left.remaining() {
            self.find_right(ch, a, &mut saved_right)?;
        }
        self.metric.missing_left += saved_right.len() as i64;
        Ok(())
    }

    fn find_right<T: Transport>(
        &mut self,
        ch: &mut Channel<T>,
        a: SAMRecord,
        right: &mut HashMap<Key, SAMRecord>,
    ) -> Result<(), Fault> {
        if let Some(b) = right.remove(&key(&a)) {
            self.tally(ch, a, b)?;
        } else {
            self.metric.missing_right += 1;
        }
        Ok(())
    }
}

pub(crate) fn compare<T: Transport>(
    clp: &mut Clp<'_, T>,
    left: &mut FactorySamReader<'_>,
    right: &mut FactorySamReader<'_>,
    options: Options,
) -> Result<SamComparisonMetric, Fault> {
    let a = left
        .getSharedFileHeader()
        .ok_or_else(|| Fault::Internal("missing left header".into()))?;
    let b = right
        .getSharedFileHeader()
        .ok_or_else(|| Fault::Internal("missing right header".into()))?;
    let duplicates = if options.LENIENT_DUP {
        let max = hts::common(clp)?
            .max_records_in_ram
            .unwrap_or_else(SAMFileWriterImpl::getDefaultMaxRecordsInRam);
        let dir = runtime::property(clp.ch, "java.io.tmpdir")?
            .ok_or_else(|| Fault::Internal("missing java.io.tmpdir".into()))?
            .to_string_lossy();
        Some((
            Duplicates::new(clp.ch, a.clone(), max, &dir)?,
            Duplicates::new(clp.ch, b.clone(), max, &dir)?,
        ))
    } else {
        None
    };
    let mut diffs = Differences::default();
    let dictionary = diffs.headers(&a, &b, options.LENIENT_HEADER);
    let order = a.getSortOrder();
    let comparable = if !diffs.check(
        "Sort Order",
        Some(order.name()),
        Some(b.getSortOrder().name()),
    ) {
        diffs
            .0
            .push_str("Cannot compare alignments if sort orders differ.\n");
        false
    } else if order == SortOrder::coordinate && !dictionary {
        diffs.0.push_str(
            "Cannot compare coordinate-sorted SAM files because sequence dictionaries differ.\n",
        );
        false
    } else {
        true
    };
    let ch = &mut *clp.ch;
    let mut run = Comparison {
        options,
        duplicates,
        metric: SamComparisonMetric::default(),
    };
    if !diffs.0.is_empty() {
        runtime::print(ch, Stream::Out, &Value::str(&diffs.0))?;
        ch.flush()?;
    }
    if comparable {
        if order == SortOrder::unknown {
            return Err(picard_exception(
                ch,
                &JavaString::of("Unrecognized sort order (unknown) found."),
            ));
        }
        let left_is_bam = order == SortOrder::queryname
            && matches!(
                left.r#type().map_err(|e| hts::read_error(ch, e))?,
                SamReaderType::BAM_TYPE | SamReaderType::BAM_CSI_TYPE
            );
        let mut l = Primary::new(ch, left)?;
        let mut r = Primary::new(ch, right)?;
        match order {
            SortOrder::coordinate => run.coordinate(ch, &mut l, &mut r, [&a, &b])?,
            SortOrder::queryname => run.query(ch, &mut l, &mut r, left_is_bam)?,
            _ => run.unsorted(ch, &mut l, &mut r)?,
        }
    }
    if let Some((mut l, mut r)) = run.duplicates {
        run.metric.duplicate_markings_differ = count_swaps(ch, &mut l, &mut r)?;
    }
    run.metric.equal = diffs.0.is_empty()
        && run.metric.all_visited_alignments_equal()
        && run.metric.duplicate_markings_differ == 0;
    Ok(run.metric)
}
