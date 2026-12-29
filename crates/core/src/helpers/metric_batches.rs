//! Bounded BAM jobs. Only the owner of the scan touches
//! the walker, progress logger, output tables and final calculations.

use super::{
    collector_threads::{Cause, attempt},
    progress::RecordForms,
};
#[cfg(test)]
use crate::picard::analysis::single_pass_sam_program::SinglePassCollector;
use crate::picard::cmdline::command_line_program::NativeResult;
use ruhtsjdk::htsjdk::samtools::{
    RecordBatch, SAMRecord, SamReadIterator,
    reference::{ReferenceSequence, ReferenceSequenceFileWalker},
    util::{
        ProgressLogger,
        held_messages::HeldMessage,
        parallelism::{self, Ordered},
    },
};
use std::sync::Arc;

pub struct Scan<'a, 'r> {
    pub(crate) records: &'a mut SamReadIterator<'r>,
    pub(crate) walker: &'a mut Option<ReferenceSequenceFileWalker<'static>>,
    pub(crate) progress: &'a mut ProgressLogger,
    pub(crate) stop_after: i64,
    pub(crate) all_records: bool,
}

pub(crate) struct Reads {
    batch: Option<RecordBatch>,
    messages: Vec<HeldMessage>,
    positions: Vec<i32>,
}

impl Reads {
    // Equivalence: EQP-METRIC-BATCHES
    pub(crate) fn each(
        &mut self,
        mut accept: impl FnMut(&SAMRecord) -> NativeResult<()>,
    ) -> NativeResult<()> {
        self.each_mut(|r| accept(r))
    }
    // Equivalence: EQP-METRIC-BATCHES
    pub(crate) fn each_mut(
        &mut self,
        mut accept: impl FnMut(&mut SAMRecord) -> NativeResult<()>,
    ) -> NativeResult<()> {
        let batch = self.batch.take().expect("one visit per job");
        let (result, messages) = batch.visit_mut(|record| -> NativeResult<()> {
            accept(record)?;
            record.checkReadName()?;
            self.positions.push(record.getAlignmentStart());
            Ok(())
        });
        self.messages = messages;
        result
    }
}

struct Counted<T> {
    result: Result<T, Cause>,
    reads: Reads,
}

impl Scan<'_, '_> {
    // Equivalence: EQP-METRIC-BATCHES
    /// A job receives only nonempty reads on the contig of the last
    /// serial call. Stop before the next progress line or reference change.
    pub(crate) fn run_with<C, T: Send + 'static, J>(
        &mut self,
        collector: &mut C,
        plan: impl Fn(&mut C, Option<&Arc<ReferenceSequence>>) -> Option<J>,
        merge: impl Fn(&mut C, T) -> NativeResult<()>,
        serial: impl Fn(&mut C, &SAMRecord, Option<&ReferenceSequence>) -> NativeResult<()>,
    ) -> NativeResult<()>
    where
        J: FnOnce(&mut Reads) -> NativeResult<T> + Send + 'static,
    {
        let mut pending = Ordered::new();
        let mut reference = None;
        let mut index = -1;
        let mut chrom = String::new();
        let mut ahead = 0i64;
        let mut total = 0i64;
        #[cfg(test)]
        let mut stats = Counts::default();
        let limit = (2 * parallelism::threads()).min(16);
        loop {
            let mut left = self.progress.untilReport() - 1 - ahead;
            // An integer quality sum through this many records is exact even at Q100.
            left = left.min((1_i64 << 46) - total);
            #[cfg(test)]
            {
                left = left.min(7);
            }
            if self.stop_after > 0 {
                left = left.min(self.stop_after - total);
            }
            if index >= 0
                && left > 0
                && pending.len() < limit
                && let Some(count) = plan(collector, reference.as_ref())
                && let Some(batch) = self.records.take_batch(index, left as usize)
            {
                let n = batch.count();
                #[cfg(test)]
                {
                    stats.jobs += 1;
                    stats.records += n;
                }
                ahead += n as i64;
                total += n as i64;
                pending.submit(move || {
                    let mut reads = Reads {
                        batch: Some(batch),
                        messages: Vec::new(),
                        positions: Vec::with_capacity(n),
                    };
                    let result = attempt(|| count(&mut reads));
                    Counted { result, reads }
                });
                continue;
            }
            if let Some(Counted { result, reads }) = pending.take() {
                for msg in reads.messages {
                    msg.print();
                }
                merge(collector, result.map_err(Cause::raise)?)?;
                ahead -= reads.positions.len() as i64;
                for pos in reads.positions {
                    self.progress.recordPosition(Some(&chrom), pos);
                }
                continue;
            }
            if self.stop_after > 0 && total >= self.stop_after {
                break;
            }
            let Some(item) = self.records.next() else {
                break;
            };
            let record = item?;
            let place = record.getReferenceIndex();
            reference = if let Some(walker) = self.walker.as_mut() {
                let i = record.getReferenceIndex()?;
                if i == -1 {
                    None
                } else {
                    Some(walker.shared(i)?)
                }
            } else {
                None
            };
            let late = self.progress.before(&record);
            serial(collector, &record, reference.as_deref())?;
            self.progress.after(late)?;
            total += 1;
            if self.stop_after > 0 && total >= self.stop_after {
                break;
            }
            if !self.all_records && record.getReferenceIndex()? == -1 {
                break;
            }
            #[cfg(test)]
            {
                if place.as_ref().ok() != Some(&index) || index < 0 {
                    stats.contig += 1;
                } else if left <= 0 {
                    stats.progress += 1;
                } else if !(1..=4096).contains(&record.getReadLength()) {
                    stats.length += 1;
                } else {
                    stats.other += 1;
                }
            }
            index = place.unwrap_or(-1);
            chrom.clear();
            chrom.push_str(record.getReferenceName());
            if chrom == "*" {
                index = -1;
            }
        }
        #[cfg(test)]
        LAST_COUNTS.set(stats);
        Ok(())
    }
}

#[cfg(test)]
#[derive(Clone, Copy, Default, Debug)]
struct Counts {
    jobs: usize,
    records: usize,
    contig: usize,
    progress: usize,
    length: usize,
    other: usize,
}
#[cfg(test)]
thread_local! { static LAST_COUNTS: std::cell::Cell<Counts> = Default::default(); }

use crate::helpers::exceptions::record_error;
use ruhtsjdk::htsjdk::samtools::SAMReadGroupRecord;

pub(crate) struct Group(Option<(Arc<ruhtsjdk::htsjdk::samtools::SAMFileHeader>, usize)>);
impl Group {
    pub(crate) fn as_ref(&self) -> Option<&SAMReadGroupRecord> {
        self.0.as_ref().map(|(h, i)| &h.getReadGroups()[*i])
    }
}

/// Local indices into a list in order of first use. Every record in the
/// batch has the same immutable header, which owns all the group objects.
pub(crate) struct Groups<T> {
    indices: std::collections::HashMap<Option<usize>, usize>,
    pub(crate) rows: Vec<(Group, T)>,
}
impl<T> Groups<T> {
    pub(crate) fn new() -> Self {
        Self {
            indices: Default::default(),
            rows: Vec::new(),
        }
    }
    // Equivalence: EQP-METRIC-BATCHES
    pub(crate) fn for_read(
        &mut self,
        record: &SAMRecord,
        new: impl FnOnce() -> T,
    ) -> NativeResult<&mut T> {
        // Only the first read of a group takes a share of the header, see `RecordBatch`.
        let key = record.readGroupIndex().map_err(record_error)?;
        let index = match self.indices.get(&key) {
            Some(index) => *index,
            None => {
                let group = record.sharedReadGroup().map_err(record_error)?;
                self.rows.push((Group(group), new()));
                self.indices.insert(key, self.rows.len() - 1);
                self.rows.len() - 1
            }
        };
        Ok(&mut self.rows[index].1)
    }
}

/// Consecutive records may share routing, but nonconsecutive groups
/// can contribute to the same sample and must stay in input order.
pub(crate) struct Routed<T> {
    groups: Groups<usize>,
    items: Vec<(usize, T)>,
}
impl<T> Routed<T> {
    pub(crate) fn new() -> Self {
        Self {
            groups: Groups::new(),
            items: Vec::new(),
        }
    }
    // Equivalence: EQP-METRIC-BATCHES
    /// The all-reads distributor drops the group, but the lookup itself
    /// can raise the first error for this record and cannot be skipped.
    pub(crate) fn all_reads(&mut self, record: &SAMRecord) -> NativeResult<&mut T>
    where
        T: Default,
    {
        record.getReadGroup().map_err(record_error)?;
        if self.items.is_empty() {
            self.groups.rows.push((Group(None), 0));
            self.items.push((0, T::default()));
        }
        Ok(&mut self.items[0].1)
    }
    // Equivalence: EQP-METRIC-BATCHES
    pub(crate) fn consecutive(
        &mut self,
        record: &SAMRecord,
        start: impl FnOnce() -> T,
    ) -> NativeResult<&mut T> {
        let next = self.groups.rows.len();
        let i = *self.groups.for_read(record, || next)?;
        // Never join two rows of a group: below COVERAGE_CAP the order of the reads decides what counts.
        if self.items.last().is_none_or(|(last, _)| *last != i) {
            self.items.push((i, start()));
        }
        Ok(&mut self.items.last_mut().expect("just appended").1)
    }
    pub(crate) fn iter(&self) -> impl Iterator<Item = (Option<&SAMReadGroupRecord>, &T)> {
        self.items
            .iter()
            .map(|(i, item)| (self.groups.rows[*i].0.as_ref(), item))
    }
}

/// Read-only view of closed intervals, shared by jobs. Prefix maxima
/// let the two searches discard only intervals strictly outside the query.
/// IDs break coordinate ties in insertion order.
#[derive(Default)]
pub(crate) struct Spans(std::collections::HashMap<String, Vec<Span>>);

struct Span {
    start: i32,
    end: i32,
    id: usize,
    max_end: i32,
}

impl Spans {
    // Equivalence: EQP-METRIC-BATCHES
    pub(crate) fn new(
        intervals: &[ruhtsjdk::htsjdk::samtools::util::Interval],
        padding: i32,
    ) -> Self {
        let mut index = Self::default();
        for (id, item) in intervals.iter().enumerate() {
            let Some(name) = item.getContig() else {
                continue;
            };
            let start = item.getStart().wrapping_sub(padding);
            let end = item.getEnd().wrapping_add(padding);
            if start <= end {
                let spans = match index.0.get_mut(name) {
                    Some(v) => v,
                    None => index.0.entry(name.to_owned()).or_default(),
                };
                spans.push(Span {
                    start,
                    end,
                    id,
                    max_end: end,
                });
            }
        }
        for spans in index.0.values_mut() {
            spans.sort_unstable_by_key(|s| (s.start, s.end, s.id));
            let mut high = i32::MIN;
            for s in spans {
                high = high.max(s.end);
                s.max_end = high;
            }
        }
        index
    }

    // Equivalence: EQP-METRIC-BATCHES
    pub(crate) fn overlaps(&self, name: &str, start: i32, end: i32) -> impl Iterator<Item = usize> {
        let spans = self.0.get(name).map(Vec::as_slice).unwrap_or_default();
        let hi = spans.partition_point(|s| s.start <= end);
        let lo = spans[..hi].partition_point(|s| s.max_end < start);
        spans[lo..hi]
            .iter()
            .filter(move |s| start <= end && s.end >= start)
            .map(|s| s.id)
    }
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;
    use crate::helpers::{hts_records::AlignmentIo, progress::progress_logger};
    use ruhtsjdk::htsjdk::samtools::{SAMFileHeader, SAMSequenceRecord, SamReader, SortOrder};

    #[test]
    fn read_only_spans_preserve_closed_overlap_queries() {
        use ruhtsjdk::htsjdk::samtools::util::{Interval, OverlapDetector};
        let intervals = [
            Interval::new("c", 1, 100),
            Interval::new("d", 1, 20),
            Interval::new("c", 45, 48),
            Interval::new("c", 45, 48),
            Interval::new("c", 20, 22),
            Interval::new("c", 10, 30),
            Interval::new("c", i32::MAX - 3, i32::MAX),
        ];
        for padding in [-2_i32, 0, 2, 50] {
            let mut serial = OverlapDetector::new(-padding, 0);
            for (i, item) in intervals.iter().enumerate() {
                serial.addLhs(i, item).unwrap();
            }
            let frozen = Spans::new(&intervals, padding);
            for name in ["c", "d", "absent"] {
                for start in [-3, 1, 20, 22, 30, 44, 45, 48, 49, 100, 101, i32::MAX] {
                    for end in [0, 1, 20, 45, 47, 48, 110, i32::MAX] {
                        let mut got = frozen.overlaps(name, start, end).collect::<Vec<_>>();
                        let mut want = serial
                            .getOverlaps(&Interval::new(name, start, end))
                            .into_iter()
                            .collect::<Vec<_>>();
                        got.sort_unstable();
                        want.sort_unstable();
                        assert_eq!(got, want, "{name} {padding} {start} {end}");
                    }
                }
            }
        }
    }

    /// One BGZF buffer, two references and two interleaved libraries.
    pub(crate) fn with_batch(
        name: &str,
        bad: Option<i32>,
        check: impl FnOnce(&mut SamReadIterator<'_>, &[Option<SAMReadGroupRecord>]),
    ) {
        use ruhtsjdk::htsjdk::samtools::SAMTagValue;
        let path = std::env::temp_dir().join(format!("{name}-{}.bam", std::process::id()));
        let file = path.to_str().unwrap();
        let io = AlignmentIo::default();
        let mut header = SAMFileHeader::new();
        for contig in ["a", "b"] {
            header
                .addSequence(SAMSequenceRecord::new(contig, 100).unwrap())
                .unwrap();
        }
        let groups = ["x", "y"].map(|id| {
            let mut group = SAMReadGroupRecord::new(id);
            group.setSample(Some("sample"));
            group.setLibrary(Some(id));
            header.addReadGroup(group.clone()).unwrap();
            Some(group)
        });
        let header = Arc::new(header);
        let mut writer = io.writer(header.clone(), true, file).unwrap();
        for i in 1..=8 {
            let mut r = SAMRecord::new(header.clone());
            r.setReadName(Some("r"));
            r.setReadBases(vec![b'A']);
            r.setBaseQualities(vec![30]);
            r.setReferenceName(if i <= 6 { "a" } else { "b" }).unwrap();
            r.setAlignmentStart(i);
            r.setCigarString("1M");
            let id = if i % 3 == 0 { "y" } else { "x" };
            r.setAttribute("RG", Some(SAMTagValue::String(id.into())))
                .unwrap();
            if Some(i) == bad {
                r.setFlags(64); // first of pair on an unpaired record
            }
            writer.addAlignment(r).unwrap();
        }
        writer.close().unwrap();
        let mut reader = io.reader(file).unwrap();
        check(&mut reader.iterator().unwrap(), &groups);
        std::fs::remove_file(path).unwrap();
    }

    fn visit_positions(batch: RecordBatch, positions: &mut Vec<i32>) -> NativeResult<()> {
        batch
            .visit(|r| -> NativeResult<()> {
                positions.push(r.getAlignmentStart());
                Ok(())
            })
            .0
    }

    #[test]
    fn metric_batch_invalid_successor_hides_the_previous_read() {
        with_batch("invalid-successor", Some(5), |reads, _| {
            let mut seen = Vec::new();
            let batch = reads.take_batch(0, 6).unwrap();
            assert_eq!(batch.count(), 6);
            assert!(visit_positions(batch, &mut seen).is_err());
            assert_eq!(seen, [1, 2, 3]);
        });
    }

    #[test]
    fn metric_batch_stops_before_the_next_reference() {
        with_batch("reference-change", None, |reads, _| {
            let mut seen = Vec::new();
            visit_positions(reads.take_batch(0, 8).unwrap(), &mut seen).unwrap();
            assert_eq!(seen, [1, 2, 3, 4, 5, 6]);
            seen.clear();
            visit_positions(reads.take_batch(1, 8).unwrap(), &mut seen).unwrap();
            assert_eq!(seen, [7, 8]);
        });
    }

    #[test]
    fn metric_batch_second_batch_keeps_the_file_record_number() {
        with_batch("file-ordinal", Some(5), |reads, _| {
            let mut seen = Vec::new();
            visit_positions(reads.take_batch(0, 2).unwrap(), &mut seen).unwrap();
            assert_eq!(seen, [1, 2]);
            let error = visit_positions(reads.take_batch(0, 4).unwrap(), &mut seen).unwrap_err();
            let text = error.to_string();
            assert!(text.contains("Record 5, "), "{text}");
        });
    }

    #[derive(Default)]
    struct Trace {
        seen: Vec<i32>,
        fail: bool,
    }
    impl SinglePassCollector for Trace {
        fn setup(&mut self, _: &SAMFileHeader, _: &str) -> NativeResult<()> {
            Ok(())
        }
        fn acceptRead(&mut self, r: &SAMRecord, _: Option<&ReferenceSequence>) -> NativeResult<()> {
            let pos = r.getAlignmentStart();
            if self.fail && matches!(pos, 6 | 10) {
                return Err(format!("failure at {pos}").into());
            }
            self.seen.push(pos);
            Ok(())
        }
        fn finish(&mut self) -> NativeResult<()> {
            Ok(())
        }
    }

    #[test]
    fn metric_batches_count_once_and_raise_the_first_failure() {
        let path = std::env::temp_dir().join(format!("metric-batches-{}.bam", std::process::id()));
        let file = path.to_str().unwrap();
        let io = AlignmentIo::default();
        let mut h = SAMFileHeader::new();
        h.setSortOrder(SortOrder::coordinate);
        h.addSequence(SAMSequenceRecord::new("c", 1000).unwrap())
            .unwrap();
        let h = Arc::new(h);
        let mut writer = io.writer(h.clone(), true, file).unwrap();
        for i in 1..=60 {
            let mut record = SAMRecord::new(h.clone());
            record.setReadName(Some("r"));
            record.setReadBases(vec![b'A']);
            record.setBaseQualities(vec![30]);
            record.setReferenceName("c").unwrap();
            record.setAlignmentStart(i);
            record.setCigarString("1M");
            writer.addAlignment(record).unwrap();
        }
        writer.close().unwrap();
        let run = |fail, stop| {
            let mut reader = io.reader(file).unwrap();
            let mut progress = progress_logger("Trace", 19, "Processed", "records");
            let mut trace = Trace {
                fail,
                ..Trace::default()
            };
            let result = Scan {
                records: &mut reader.iterator().unwrap(),
                walker: &mut None,
                progress: &mut progress,
                stop_after: stop,
                all_records: true,
            }
            .run_with(
                &mut trace,
                |_, _| {
                    Some(move |reads: &mut Reads| {
                        let mut local = Trace {
                            fail,
                            ..Trace::default()
                        };
                        reads.each(|r| local.acceptRead(r, None))?;
                        Ok(local.seen)
                    })
                },
                |to, part| {
                    to.seen.extend(part);
                    Ok(())
                },
                |to, r, reference| to.acceptRead(r, reference),
            );
            result.map(|()| (trace.seen, progress.getCount()))
        };
        for stop in [0, 1, 7, 8, 9, 18, 19, 20, 59, 60, 61] {
            let n = if stop == 0 { 60 } else { stop.min(60) };
            assert_eq!(run(false, stop).unwrap(), ((1..=n as i32).collect(), n));
        }
        let counts = LAST_COUNTS.get();
        assert!(counts.jobs >= 8 && counts.records == 56, "{counts:?}");
        assert_eq!(run(true, 0).unwrap_err().to_string(), "failure at 6");
        std::fs::remove_file(path).unwrap();
    }
}
