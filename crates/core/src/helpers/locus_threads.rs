//! Counts the bases of CollectSamErrorMetrics on several threads while the calling thread reads.
//!
//! All that the aggregators of a metric keep are counts. So each batch of loci goes to any
//! aggregators of the same metrics, and their counts are added. EQP-SAM-ERROR-BATCHES in
//! docs/EQUIVALENCES.md says why the result is that of a single thread.

use crate::picard::{
    cmdline::command_line_program::NativeResult,
    sam::sam_error_metric::{
        base_error_aggregation::SharedStrata,
        collect_sam_error_metrics::{Aggregation, CollectSamErrorMetrics},
        error_type::ErrorCalculator,
        overlapping_reads_error_calculator::ReadNameSets,
    },
};
use ruhtsjdk::htsjdk::samtools::{
    SAMRecord, SAMTag, ValidationStringency,
    reference::SAMLocusAndReference,
    util::{
        held_messages::{self, HeldMessage, Hold},
        parallelism::{self, Ordered},
    },
};
use rupicard_jdk::java::lang::throwable::{JResult, JavaException};
use std::sync::{Arc, Mutex, MutexGuard, OnceLock};

/// A batch ends with the locus that brings it to this number of bases. That is work for some
/// milliseconds. The tests need several batches.
const BASES: usize = if cfg!(test) { 64 } else { 2048 };

/// Count even observations rejected by the quality filters. The jobs own the entire locus,
/// and the result can keep its read-name table until the caller takes it.
const MAX_OBSERVATIONS: usize = if cfg!(test) { 128 } else { 1 << 20 };

/// Consecutive loci.
#[derive(Default)]
struct Batch {
    /// The number of the first locus.
    first: u64,
    /// Each locus and the end of its slice in `bases`.
    loci: Vec<(SAMLocusAndReference, usize)>,
    /// Positions in `observations`, in the order the caller selected them.
    bases: Vec<usize>,
    observations: usize,
}

/// The first failure of an aggregator, with the number of the locus.
type Failure = (u64, JavaException);

struct Outcome {
    failure: Option<Failure>,
    /// What the calculators have left in the table of their thread.
    names: ReadNameSets,
    /// The number of the locus after the batch.
    end: u64,
    observations: usize,
}

/// The aggregators that no thread uses at the moment. There are never more of them than threads
/// that have counted at the same time.
struct Spare {
    directives: Vec<String>,
    lists: Mutex<Vec<Vec<Aggregation>>>,
    /// Only a large table needs a lock, once after a batch. A separate lock for each directive
    /// lets other threads merge other tables at the same time.
    totals: Vec<Mutex<Aggregation>>,
    limit: usize,
    /// When every directive has the same stratifiers, start sharing their keys after the
    /// first large merge. Small tables stay private throughout.
    common: Option<OnceLock<SharedStrata>>,
}
impl Spare {
    fn lists(&self) -> MutexGuard<'_, Vec<Vec<Aggregation>>> {
        self.lists.lock().unwrap_or_else(|e| e.into_inner())
    }

    fn take(&self) -> JResult<Vec<Aggregation>> {
        let spare = self.lists().pop();
        spare.map_or_else(
            || {
                let directives = self.directives.iter();
                directives
                    .map(|d| CollectSamErrorMetrics::parseDirective(d))
                    .collect()
            },
            Ok,
        )
    }

    fn merge_large(&self, list: &mut [Aggregation]) {
        for (counts, total) in list.iter_mut().zip(&self.totals) {
            if counts.strata_count() > self.limit {
                if let Some(common) = &self.common {
                    common.get_or_init(SharedStrata::new);
                }
                total
                    .lock()
                    .unwrap_or_else(|e| e.into_inner())
                    .addCounts(counts);
                counts.release_excess(2 * (self.limit + BASES));
            }
        }
    }

    fn count(&self, batch: Batch) -> Outcome {
        let mut list = self.take().expect("the directives have been parsed before");
        let outer = ReadNameSets::none().install();
        let mut failure = None;
        let common = self.common.as_ref().and_then(OnceLock::get);
        let mut start = 0;
        for (index, (info, end)) in batch.loci.iter().enumerate() {
            let places = &batch.bases[start..*end];
            start = *end;
            let aligned = info.getRecordAndOffsets();
            let deleted = info.getLocus().getDeletedInRecord();
            let inserted = info.getLocus().getInsertedInRecord();
            // Same concatenation as observations(), with no second scan of rejected bases.
            let result = places.iter().try_for_each(|&place| {
                let at = if place < aligned.len() {
                    &aligned[place]
                } else if place < aligned.len() + deleted.len() {
                    &deleted[place - aligned.len()]
                } else {
                    &inserted[place - aligned.len() - deleted.len()]
                };
                match common {
                    Some(table) => table.add_base(&mut list, at, info),
                    None => CollectSamErrorMetrics::aggregate(&mut list, at, info),
                }
            });
            if let Err(error) = result {
                failure = Some((batch.first + index as u64, error));
                break;
            }
        }
        let names = outer.install();
        self.merge_large(&mut list);
        self.lists().push(list);
        Outcome {
            failure,
            names,
            end: batch.first + batch.loci.len() as u64,
            observations: batch.observations,
        }
    }
}

// Equivalence: EQP-SAM-ERROR-BATCHES
/// The threads, seen from the calling one.
pub struct LocusThreads {
    spare: Arc<Spare>,
    jobs: Ordered<Outcome>,
    batch: Batch,
    /// Observations in submitted jobs whose outcomes have not been taken.
    pending: usize,
    /// The number of loci so far.
    count: u64,
    /// Sequence and position of the last one.
    last: Option<(i32, i32)>,
    /// Whether a calculator uses `ReadNameSets`.
    overlapping: bool,
    /// Whether a calculator has filled `ReadNameSets` since the last locus that did not follow the
    /// one before it in the same sequence. From then on no locus has the position of that table.
    settled: bool,
    /// Whether the reader has looked at the tags of all records.
    checked: bool,
    /// Holds what the calling thread wants to print.
    held: Option<Hold>,
    /// The same, each with the number of loci before it. On a single thread it is printed only if
    /// no aggregator has failed before.
    messages: Vec<(u64, HeldMessage)>,
    failure: Option<Failure>,
}

impl LocusThreads {
    /// `None` if the calling thread has to do it alone.
    pub fn start(
        directives: &[String],
        list: &[Aggregation],
        policy: ValidationStringency,
    ) -> Option<Self> {
        // Under LENIENT the reader prints without `held_messages`.
        if parallelism::threads() == 1 || list.is_empty() || policy == ValidationStringency::LENIENT
        {
            return None;
        }
        // With a single unstratified counter and no mate lookup, passing the observations
        // to another thread costs more than counting them here.
        if let [single] = list
            && !matches!(single.calculator(), ErrorCalculator::Overlapping(_))
            && directives[0]
                .split_once(':')
                .is_none_or(|(_, fields)| fields.trim() == "ALL")
        {
            return None;
        }
        Some(Self::new(directives, list, policy))
    }

    pub(crate) fn new(
        directives: &[String],
        list: &[Aggregation],
        policy: ValidationStringency,
    ) -> Self {
        Self {
            spare: Arc::new(Spare {
                directives: directives.to_vec(),
                lists: Mutex::default(),
                totals: directives
                    .iter()
                    .map(|d| {
                        Mutex::new(
                            CollectSamErrorMetrics::parseDirective(d)
                                .expect("the directives have been parsed before"),
                        )
                    })
                    .collect(),
                common: (directives.len() > 1
                    && directives.windows(2).all(|pair| {
                        let fields = |i: usize| pair[i].split_once(':').map(|(_, fields)| fields);
                        fields(0) == fields(1)
                    }))
                .then(OnceLock::new),
                // Share the budget for private strata over the pool and all directives.
                limit: if cfg!(test) {
                    8
                } else {
                    262_144 / (parallelism::threads() + 1) / list.len().max(1)
                },
            }),
            jobs: Ordered::new(),
            batch: Batch::default(),
            pending: 0,
            count: 0,
            last: None,
            overlapping: list
                .iter()
                .any(|a| matches!(a.calculator(), ErrorCalculator::Overlapping(_))),
            settled: false,
            checked: policy == ValidationStringency::STRICT,
            held: Some(held_messages::hold()),
            messages: Vec::new(),
            failure: None,
        }
    }

    /// Begins with a locus. Returns whether the calling thread has to count its bases before it
    /// goes on, with all counts of the loci before done.
    pub fn turn_to(&mut self, info: &SAMLocusAndReference) -> NativeResult<bool> {
        self.listen();
        let locus = info.getLocus();
        let place = (locus.getSequenceIndex(), locus.getPosition());
        let follows = |last: (i32, i32)| last.0 == place.0 && last.1 < place.1;
        self.settled &= self.last.is_some_and(follows);
        self.last = Some(place);
        let depth = info.getRecordAndOffsets().len()
            + locus.getDeletedInRecord().len()
            + locus.getInsertedInRecord().len();
        let alone = self.overlapping && !self.settled
            || !self.checked
                && CollectSamErrorMetrics::observations(info).any(|at| is_damaged(at.getRecord()));
        // A locus cannot be split: the mate lookup needs all of it. One larger than
        // the budget therefore runs with no other batch outstanding.
        let room = MAX_OBSERVATIONS.saturating_sub(depth);
        if alone || self.pending + self.batch.observations > room {
            self.send();
            while !self.jobs.is_empty() && (alone || self.pending > room) {
                self.take()?;
            }
        }
        if !alone {
            self.batch.observations += depth;
        }
        Ok(alone)
    }

    /// Runs `count` for the locus of `turn_to` on the calling thread.
    pub fn alone(&mut self, count: impl FnOnce() -> JResult<()>) -> JResult<()> {
        let before = ReadNameSets::current();
        count()?;
        self.settled |= ReadNameSets::current() != before;
        self.count += 1;
        Ok(())
    }

    /// A long run on the caller can also have many strata.
    pub fn merge_large(&self, list: &mut [Aggregation]) {
        self.spare.merge_large(list);
    }

    /// The base with this number in the `observations` of the locus counts.
    pub fn add(&mut self, place: usize) {
        self.batch.bases.push(place);
    }

    /// Ends a locus.
    pub fn end(&mut self, info: SAMLocusAndReference) -> NativeResult<()> {
        if self.batch.loci.is_empty() {
            self.batch.first = self.count;
        }
        self.batch.loci.push((info, self.batch.bases.len()));
        self.count += 1;
        if self.batch.bases.len() >= BASES || self.batch.loci.len() >= BASES {
            self.send();
        }
        while self.jobs.is_full() || self.jobs.is_ready() {
            self.take()?;
        }
        Ok(())
    }

    /// Passes the current batch on.
    fn send(&mut self) {
        let batch = std::mem::take(&mut self.batch);
        if !batch.bases.is_empty() {
            self.pending += batch.observations;
            let spare = self.spare.clone();
            self.jobs.submit(move || spare.count(batch));
        }
    }

    /// Waits for the oldest batch. Returns whether there was one, and an error if it has failed;
    /// `complete` raises the failure itself.
    fn take(&mut self) -> NativeResult<bool> {
        let Some(outcome) = self.jobs.take() else {
            return Ok(false);
        };
        self.pending -= outcome.observations;
        if outcome.names.is_filled() {
            outcome.names.install();
        }
        self.failure = outcome.failure;
        if self.failure.is_some() {
            self.jobs = Ordered::new();
            return Err("An aggregator has failed".into());
        }
        self.print(outcome.end);
        Ok(true)
    }

    /// Notes after how many loci the calling thread wanted to print something.
    fn listen(&mut self) {
        let new = self.held.as_ref().map(Hold::take).unwrap_or_default();
        self.messages.extend(new.into_iter().map(|message| {
            let place = if message.is_early() { 0 } else { self.count };
            (place, message)
        }));
    }

    /// Prints what was to be printed before the locus with this number was counted.
    fn print(&mut self, end: u64) {
        let messages = std::mem::take(&mut self.messages);
        for (place, message) in messages {
            if place <= end {
                message.print();
            } else {
                self.messages.push((place, message));
            }
        }
    }

    /// Ends the counting and adds all counts to `list`. `result` is that of the calling thread, which
    /// has closed the input.
    pub fn complete<T>(
        mut self,
        list: &mut [Aggregation],
        result: NativeResult<T>,
    ) -> NativeResult<T> {
        if self.failure.is_none() {
            self.send();
            while let Ok(true) = self.take() {}
        }
        self.listen();
        self.held = None;
        let failure = self.failure.take();
        self.print(failure.as_ref().map_or(u64::MAX, |f| f.0));
        self.messages.clear();
        if let Some((_, error)) = failure {
            return Err(error.into());
        }
        if let Some(table) = self.spare.common.as_ref().and_then(OnceLock::get) {
            table.add_to(list);
        }
        for (sum, total) in list.iter_mut().zip(&self.spare.totals) {
            sum.addCounts(&mut total.lock().unwrap_or_else(|e| e.into_inner()));
        }
        for counts in self.spare.lists().drain(..) {
            for (sum, mut other) in list.iter_mut().zip(counts) {
                sum.addCounts(&mut other);
            }
        }
        result
    }
}

impl Drop for LocusThreads {
    /// After a panic of the calling thread the messages may tell its reason.
    fn drop(&mut self) {
        if std::thread::panicking() {
            self.listen();
            self.held = None;
            self.print(u64::MAX);
        }
    }
}

/// Whether a getter of a tag fails once and then succeeds. The record stays as it is.
fn is_damaged(record: &SAMRecord) -> bool {
    #[derive(PartialEq, Eq, Hash)]
    struct Damaged;
    if let Some(known) = record.getTransientAttribute(Damaged) {
        return known.downcast_ref() == Some(&true);
    }
    // Any getter of a tag meets the damage of all of them.
    let damaged = record.clone().getAttribute(SAMTag::CG).is_err();
    record.setTransientAttribute(Damaged, Some(Arc::new(damaged)));
    damaged
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::picard::sam::sam_error_metric::error_type::CalculatedMetric;
    use ruhtsjdk::htsjdk::samtools::{
        SAMSequenceRecord,
        util::{LocusInfo, RecordAndOffset},
    };

    fn locus(position: i32, depth: usize) -> SAMLocusAndReference {
        let mut locus = LocusInfo::new(SAMSequenceRecord::new("chr1", 100).unwrap(), position);
        for i in 0..depth {
            let mut record = SAMRecord::new(None);
            record.setReadBases(vec![b'T']);
            record.setMappingQuality((i % 16) as i32);
            locus.add(RecordAndOffset::new(record, 0));
        }
        SAMLocusAndReference::new(locus, b'A')
    }

    #[test]
    fn sam_error_metric_threads_budget_counts_rejected_observations_and_allows_one_oversized_locus()
    {
        let directives = ["ERROR:MAPPING_QUALITY".to_owned()];
        let mut list = [CollectSamErrorMetrics::parseDirective(&directives[0]).unwrap()];
        let mut threads = LocusThreads::new(&directives, &list, ValidationStringency::STRICT);
        // Just one observation selected per locus. The first two fit exactly.
        for (position, depth, expected) in [
            (1, MAX_OBSERVATIONS - 1, MAX_OBSERVATIONS - 1),
            (2, 1, MAX_OBSERVATIONS),
            (3, 2, 2),
            (4, MAX_OBSERVATIONS + 1, MAX_OBSERVATIONS + 1),
            (5, 1, 1),
        ] {
            let info = locus(position, depth);
            assert!(!threads.turn_to(&info).unwrap());
            assert_eq!(threads.pending + threads.batch.observations, expected);
            threads.add(0);
            threads.end(info).unwrap();
        }
        threads.complete(&mut list, Ok(())).unwrap();
        let CalculatedMetric::Simple(row) = &list[0].getMetrics()[0] else {
            panic!();
        };
        assert_eq!(row.TOTAL_BASES, 5);
    }

    #[test]
    fn sam_error_metric_threads_share_large_keys_and_keep_the_earlier_counts() {
        let directives =
            ["ERROR:MAPPING_QUALITY", "INDEL_ERROR:MAPPING_QUALITY"].map(str::to_owned);
        let mut list = directives
            .each_ref()
            .map(|d| CollectSamErrorMetrics::parseDirective(d).unwrap());
        let mut threads = LocusThreads::new(&directives, &list, ValidationStringency::STRICT);
        for pos in 1..=5 {
            let info = locus(pos, BASES);
            assert!(!threads.turn_to(&info).unwrap());
            for place in 0..BASES {
                threads.add(place);
            }
            threads.end(info).unwrap();
            if pos == 1 {
                while threads.take().unwrap() {}
                assert!(threads.spare.common.as_ref().unwrap().get().is_some());
            }
        }
        threads.complete(&mut list, Ok(())).unwrap();
        let simple = list[0].getMetrics();
        let indel = list[1].getMetrics();
        assert_eq!((simple.len(), indel.len()), (16, 16));
        for (i, (a, b)) in simple.into_iter().zip(indel).enumerate() {
            let (CalculatedMetric::Simple(a), CalculatedMetric::Indel(b)) = (a, b) else {
                panic!();
            };
            assert_eq!(a.COVARIATE, Some(i.to_string()));
            assert_eq!(a.COVARIATE, b.COVARIATE);
            assert_eq!((a.TOTAL_BASES, a.ERROR_BASES), (20, 20));
            assert_eq!((b.TOTAL_BASES, b.ERROR_BASES), (20, 0));
        }
    }
    #[test]
    fn sam_error_metric_threads_keep_the_first_damaged_tag_failure_on_the_caller() {
        use ruhtsjdk::htsjdk::samtools::{
            SamInputResource, SamReader, SamReaderFactory, util::BlockCompressedOutputStream,
        };
        use std::io::Write;

        // An unmapped record with an unknown BAM tag type. SILENT leaves the tags
        // undecoded until a getter asks for one. Only the first getter fails.
        let mut bytes = Vec::new();
        let mut bam = BlockCompressedOutputStream::new(&mut bytes, None).unwrap();
        bam.write_all(b"BAM\x01\0\0\0\0\0\0\0\0").unwrap();
        for n in [38, -1, -1, 2 | 4680 << 16, 4 << 16, 0, -1, -1, 0] {
            bam.write_all(&i32::to_le_bytes(n)).unwrap();
        }
        bam.write_all(b"r\0XZ?\0").unwrap();
        bam.close().unwrap();
        drop(bam);
        let mut factory = SamReaderFactory::makeDefault();
        factory.setValidationStringency(ValidationStringency::SILENT);
        let mut reader = factory
            .openResource(SamInputResource::ofInputStream(bytes.as_slice()))
            .unwrap();
        let record = reader.iterator().unwrap().next().unwrap().unwrap();
        let mut locus = LocusInfo::new(SAMSequenceRecord::new("chr1", 100).unwrap(), 1);
        locus.add(RecordAndOffset::new(record, 0));
        let info = SAMLocusAndReference::new(locus, b'A');
        let directives = ["ERROR:READ_GROUP".to_owned()];
        let list = [CollectSamErrorMetrics::parseDirective(&directives[0]).unwrap()];
        let mut threads = LocusThreads::new(&directives, &list, ValidationStringency::SILENT);
        assert!(threads.turn_to(&info).unwrap());
        let record = info.getRecordAndOffsets()[0].getRecord();
        assert!(record.getAttribute(SAMTag::RG).is_err());
        assert!(record.getAttribute(SAMTag::RG).is_ok());
    }

    #[test]
    fn sam_error_metric_threads_count_the_selected_prefix_before_a_quality_error() {
        use crate::helpers::uncaught::describe;
        use std::fs;

        // The first base has no read group (worker failure). The second has no
        // qualities (caller failure). Neither should hide the other in a control.
        let dir = std::env::temp_dir().join(format!("rupicard-prefix-{}", std::process::id()));
        fs::create_dir(&dir).unwrap();
        let header = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:1\n";
        fs::write(dir.join("ref.fa"), ">chr1\nA\n").unwrap();
        fs::write(dir.join("ref.dict"), header).unwrap();
        fs::write(dir.join("ref.fa.fai"), "chr1\t1\t6\t1\t2\n").unwrap();
        let run = |first: &str| {
            let mut job = CollectSamErrorMetrics::default();
            job.INPUT = dir.join("in.sam").to_str().unwrap().to_owned();
            job.OUTPUT = dir.join("out").to_str().unwrap().to_owned();
            job.REFERENCE_SEQUENCE = Some(dir.join("ref.fa").to_str().unwrap().to_owned());
            job.ERROR_METRICS = vec!["ERROR:READ_GROUP".into()];
            let second = "b\t0\tchr1\t1\t60\t1M\t*\t0\t0\tA\t*\n";
            fs::write(&job.INPUT, format!("{header}{first}{second}")).unwrap();
            describe(&*job.doWork().unwrap_err())
        };
        let control = run("");
        let both = run("a\t0\tchr1\t1\t60\t1M\t*\t0\t0\tA\tI\n");
        fs::remove_dir_all(dir).unwrap();
        assert!(
            control.contains("ArrayIndexOutOfBoundsException"),
            "{control}"
        );
        assert!(both.contains("getReadGroupId"), "{both}");
    }
}
