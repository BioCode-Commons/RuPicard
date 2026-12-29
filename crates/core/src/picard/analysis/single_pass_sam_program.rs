//! Port of `picard/analysis/SinglePassSamProgram.java` (owner: U-COLLECT).
//!
//! Native collectors share one pass over an alignment stream.

use crate::helpers::exceptions;
use crate::helpers::exceptions::{illegal_argument, null};
use crate::helpers::paths::absolute_path;
use ruhtsjdk::htsjdk::samtools::{SAMRecord, SAMRecordError, SamReader, SortOrder};

const CLASS: &str = "SinglePassSamProgram";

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
use ruhtsjdk::htsjdk::samtools::metrics::{MetricHistogramKey, MetricsFile};
use rupicard_jdk::java::lang::{j_str::JStr, throwable::JavaException};
use std::path::Path;

/// The third argument of the R scripts, `INPUT.getName()`. CollectMultipleMetrics can set the
/// field to null. It is read only here, after the metrics have been written.
pub(super) fn input_name(input: Option<&str>) -> Result<JStr, JavaException> {
    let input = input.ok_or_else(|| {
        null(r#"Cannot invoke "java.io.File.getName()" because "this.INPUT" is null"#)
    })?;
    let name = Path::new(input).file_name().unwrap_or_default();
    Ok(JStr::from(name.to_string_lossy().as_ref()))
}
/// `IOUtil.assertFileIsWritable(File)`. A child of CollectMultipleMetrics can have null here.
pub(super) fn assert_writable(path: Option<&str>) -> NativeResult<()> {
    let path = path.ok_or_else(|| illegal_argument("Cannot check readability of null file."))?;
    Ok(IOUtil::assertFileIsWritable(path)?)
}
/// `MetricsFile.write(File)`, and the path for the charts made from this file.
pub(super) fn write_metrics_file<'a, K: MetricHistogramKey>(
    metrics: &MetricsFile<K>,
    path: Option<&'a str>,
) -> NativeResult<&'a str> {
    let null = || exceptions::without_message("java.lang.NullPointerException");
    let path = path.ok_or_else(null)?;
    metrics
        .writeFile(path)
        .map_err(|e| exceptions::metrics_file(path, e))?;
    Ok(path)
}
/// Shared options for the three cycle collectors, including the original chart contract.
pub struct CycleOutput<'a> {
    pub input: Option<&'a str>,
    pub output: Option<&'a str>,
    pub chart: Option<&'a str>,
    pub aligned_only: bool,
    pub pf_only: bool,
    pub headers: MetricsFile<i32>,
}
impl CycleOutput<'_> {
    pub(super) fn counts_only(aligned_only: bool, pf_only: bool) -> Self {
        Self {
            input: None,
            output: None,
            chart: None,
            aligned_only,
            pf_only,
            headers: MetricsFile::new(),
        }
    }

    pub(super) fn validate(&self) -> NativeResult<Option<Vec<String>>> {
        if self.chart.is_none() {
            return Ok(None);
        }
        let executor = RExecutor::default();
        if executor.runningInGatkLiteDocker()? {
            return Ok(Some(vec!["The histogram file cannot be written because it requires R, which is not available in the GATK Lite Docker image.".into()]));
        }
        if let Err(e) = executor.executeFromClasspath(
            Some(&JStr::from("picard/analysis/checkRInstallation.R")),
            Some(&[]),
        ) {
            if exceptions::is_subclass(e.class(), "htsjdk.samtools.SAMException") {
                return Ok(Some(vec![
                    "R is not installed on this machine. It is required for creating the chart."
                        .into(),
                ]));
            }
            return Err(e.into());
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
        output: &str,
        subtitle: &str,
        script: &str,
        failure_name: &str,
    ) -> NativeResult<()> {
        let Some(chart) = self.chart else {
            return Ok(());
        };
        let output = IOUtil::absolutePath(output)?;
        let chart = IOUtil::absolutePath(chart)?;
        let name = input_name(self.input)?;
        let args = [
            Some(JStr::from(output.to_string_lossy().as_ref())),
            Some(JStr::from(chart.to_string_lossy().replace('%', "%%"))),
            Some(name),
            Some(JStr::from(subtitle)),
        ];
        let status = RExecutor::default().executeFromClasspath(
            Some(&JStr::from(format!("picard/analysis/{script}"))),
            Some(&args),
        )?;
        if status != 0 {
            return Err(exceptions::error(
                "picard.PicardException",
                format!("R script {failure_name} failed with return code {status}"),
            )
            .into());
        }
        Ok(())
    }
}

use crate::helpers::{
    collector_threads::{CollectorSource, CollectorThreads, Reports},
    hts_records::AlignmentIo,
    lifecycle,
    metric_batches::Scan,
    progress::{RecordForms, progress_logger},
};
use crate::picard::cmdline::{
    argumentcollections::required_output_argument_collection::RequiredOutputArgumentCollection,
    command_line_program::NativeResult,
};
use crate::picard::util::sequence_dictionary_utils::SequenceDictionaryUtils;
use ruhtsjdk::htsjdk::samtools::{
    SAMFileHeader,
    reference::{ReferenceSequence, ReferenceSequenceFileWalker},
    util::{IOUtil, parallelism},
};
use std::sync::Arc;

/// A batch visits collectors in program order on the same record. The
/// setup objects can contain Rc, so the plan constructs its local state
/// on the worker and returns just the Send counts to the owner.
pub struct Plan(Box<dyn FnOnce() -> NativeResult<Box<dyn Counter>> + Send>);
pub struct Counts(pub(super) Totals);

use super::histogram_generator::HistogramGenerator;
use crate::helpers::metric_batches::{Groups, Reads};
pub(super) enum Totals {
    Alignment(Groups<Vec<super::alignment_summary_metrics_collector::Contribution>>),
    Insert(Groups<Vec<super::directed::insert_size_metrics_collector::InsertSizeCollectorArgs>>),
    Mean(HistogramGenerator, HistogramGenerator),
    Quality(Box<[[i64; 128]; 2]>),
    Bases(super::collect_base_distribution_by_cycle::HistogramGenerator),
    Yield([i64; 11]),
    Flow(
        super::collect_quality_yield_metrics_flow::QualityYieldMetricsFlow,
        Vec<(Vec<u8>, bool)>,
    ),
    Snv(Box<super::collect_quality_yield_metrics_snvq::QualityYieldMetricsCollector>),
    Rna(
        crate::helpers::metric_batches::Routed<
            super::directed::rna_seq_metrics_collector::RnaCounts,
        >,
    ),
    Artifacts(super::artifacts::collect_sequencing_artifact_metrics::Libraries),
    Gc(Groups<super::gc_bias_metrics_collector::GcCounts>),
}

trait Counter {
    fn accept(&mut self, record: &SAMRecord) -> NativeResult<()>;
    fn finish(self: Box<Self>) -> Counts;
}
struct Local<T, A, F> {
    state: T,
    accept: A,
    finish: F,
}
impl<T, A, F> Counter for Local<T, A, F>
where
    A: FnMut(&mut T, &SAMRecord) -> NativeResult<()>,
    F: FnOnce(T) -> Totals,
{
    fn accept(&mut self, record: &SAMRecord) -> NativeResult<()> {
        (self.accept)(&mut self.state, record)
    }
    fn finish(self: Box<Self>) -> Counts {
        Counts((self.finish)(self.state))
    }
}
impl Plan {
    pub(super) fn new<T: 'static>(
        init: impl FnOnce() -> NativeResult<T> + Send + 'static,
        accept: impl FnMut(&mut T, &SAMRecord) -> NativeResult<()> + Send + 'static,
        finish: impl FnOnce(T) -> Totals + Send + 'static,
    ) -> Self {
        Self(Box::new(move || {
            Ok(Box::new(Local {
                state: init()?,
                accept,
                finish,
            }))
        }))
    }
}
pub trait BatchProgram {
    fn plan(&mut self, reference: Option<&Arc<ReferenceSequence>>) -> Option<Plan>;
    fn merge(&mut self, counts: Counts) -> NativeResult<()>;
}

/// Each collector receives the same alignment and reference before any early stop.
#[allow(non_snake_case)]
pub trait SinglePassCollector {
    fn batch_program(&mut self) -> Option<&mut dyn BatchProgram> {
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
    /// Whether `acceptRead` can print. Without this its lines would come in any order if the
    /// collectors run on threads.
    fn printsInAcceptRead(&self) -> bool {
        false
    }
    /// Whether `acceptRead` neither changes the record, also not through a buffer, nor clones it.
    /// If all collectors say so, the reader can leave more of a valid record encoded.
    fn onlyReads(&self) -> bool {
        false
    }
    fn finish(&mut self) -> NativeResult<()>;
}

/// The collectors of one pass, on this thread or on others.
#[allow(non_snake_case)]
pub trait Collectors {
    fn batches(&mut self, _scan: &mut Scan<'_, '_>) -> Option<NativeResult<()>> {
        None
    }
    /// See `SinglePassCollector::onlyReads`.
    fn only_read(&self) -> bool {
        false
    }
    /// Sets them up one after the other. Whether one of them needs the reads without a position.
    fn setup(&mut self, header: &Arc<SAMFileHeader>, input: &str) -> NativeResult<bool>;
    /// Passes a record to each of them. A failure may be noticed later, at the latest in
    /// `complete`.
    fn accept(
        &mut self,
        record: SAMRecord,
        reference: Option<&ReferenceSequence>,
    ) -> NativeResult<()>;
    /// Waits until they have accepted all records. The error is the one that a single thread
    /// would have met first.
    fn complete(&mut self) -> NativeResult<()>;
    fn finish(&mut self) -> NativeResult<()>;
}
// Equivalence: EQP-COLLECTOR-THREADS
/// They run on the calling thread, like Picard's.
pub struct SameThread<'a, 'b>(pub &'a mut [&'b mut dyn SinglePassCollector]);
impl Collectors for SameThread<'_, '_> {
    // Equivalence: EQP-METRIC-BATCHES
    fn batches(&mut self, scan: &mut Scan<'_, '_>) -> Option<NativeResult<()>> {
        if self.0.is_empty() || !self.0.iter_mut().all(|p| p.batch_program().is_some()) {
            return None;
        }
        Some(scan.run_with(
            self,
            |this, reference| {
                let plans = this
                    .0
                    .iter_mut()
                    .map(|p| p.batch_program()?.plan(reference))
                    .collect::<Option<Vec<_>>>()?;
                Some(move |reads: &mut Reads| {
                    let mut counters = plans
                        .into_iter()
                        .map(|plan| (plan.0)())
                        .collect::<NativeResult<Vec<_>>>()?;
                    reads.each(|record| {
                        for counter in &mut counters {
                            counter.accept(record)?;
                        }
                        Ok(())
                    })?;
                    Ok(counters.into_iter().map(|c| c.finish()).collect::<Vec<_>>())
                })
            },
            |this, counts| {
                for (program, part) in this.0.iter_mut().zip(counts) {
                    program
                        .batch_program()
                        .expect("participating collector")
                        .merge(part)?;
                }
                Ok(())
            },
            |this, record, reference| {
                for program in this.0.iter_mut() {
                    program.acceptRead(record, reference)?;
                }
                Ok(())
            },
        ))
    }
    fn only_read(&self) -> bool {
        self.0.iter().all(|collector| collector.onlyReads())
    }
    fn setup(&mut self, header: &Arc<SAMFileHeader>, input: &str) -> NativeResult<bool> {
        let mut all_records = false;
        for collector in self.0.iter_mut() {
            collector.setup(header, input)?;
            all_records |= collector.usesNoRefReads();
        }
        Ok(all_records)
    }
    fn accept(
        &mut self,
        record: SAMRecord,
        reference: Option<&ReferenceSequence>,
    ) -> NativeResult<()> {
        for collector in self.0.iter_mut() {
            collector.acceptRead(&record, reference)?;
        }
        Ok(())
    }
    fn complete(&mut self) -> NativeResult<()> {
        Ok(())
    }
    fn finish(&mut self) -> NativeResult<()> {
        self.0
            .iter_mut()
            .try_for_each(|collector| collector.finish())
    }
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
        self.makeItSo(&mut SameThread(&mut [collector]))
    }
    // Equivalence: EQP-COLLECTOR-THREADS
    /// `makeItSo` for collectors that can be made on threads of their own. With one thread, or if
    /// the reader may print warnings between those of the collectors, they run on this one.
    pub fn makeItSoFrom(&self, sources: &[impl CollectorSource]) -> NativeResult<()> {
        // The threads that the collectors leave, if any, inflate the input. With 3 or 4 it is faster
        // if the reader does that itself.
        let workers = parallelism::threads() - 1;
        let result = if workers > 0 && !sources.is_empty() && self.io.policy != "LENIENT" {
            self.with_threads(sources, workers)
        } else {
            None
        };
        result.unwrap_or_else(|| {
            let collectors = sources.iter().map(CollectorSource::collector);
            let mut collectors = collectors.collect::<NativeResult<Vec<_>>>()?;
            let mut collectors: Vec<_> = collectors.iter_mut().map(|c| c.as_mut() as _).collect();
            self.makeItSo(&mut SameThread(&mut collectors))
        })
    }
    /// `None` if a thread cannot be started. Nothing has happened then.
    fn with_threads(
        &self,
        sources: &[impl CollectorSource],
        workers: usize,
    ) -> Option<NativeResult<()>> {
        let reports = Reports::default();
        let silent = self.io.policy == "SILENT";
        std::thread::scope(|scope| {
            let threads =
                CollectorThreads::start(scope, sources, workers, self.input, &reports, silent);
            threads.map(|mut collectors| {
                collectors.make()?;
                self.makeItSo(&mut collectors)
            })
        })
    }
    // Equivalence: EQP-COLLECTOR-THREADS, EQP-READ-ONLY
    pub fn makeItSo(&self, collectors: &mut impl Collectors) -> NativeResult<()> {
        IOUtil::assertFileIsReadable(self.input)?;
        let mut reader = self.io.reader(self.input)?;
        let header = reader.getSharedFileHeader().ok_or("Missing SAM header")?;
        let mut walker = if let Some(path) = self.io.reference.as_deref() {
            IOUtil::assertFileIsReadable(path)?;
            let ref_reader = ReferenceSequenceFileWalker::fromPath(path)?;
            let dict = header.getSequenceDictionary();
            if !dict.isEmpty() {
                SequenceDictionaryUtils::assertSequenceDictionariesEqual(
                    Some(dict),
                    &absolute_path(self.input.as_ref()).to_string_lossy(),
                    ref_reader.getSequenceDictionary()?,
                    &absolute_path(path).to_string_lossy(),
                )?;
            }
            Some(ref_reader)
        } else {
            None
        };
        let order = header.getSortOrder();
        if order != SortOrder::coordinate {
            if self.assume_sorted {
                lifecycle::log(CLASS).warn([format!(
                    "File reports sort order '{order:?}', assuming it's coordinate sorted anyway."
                )]);
            } else {
                let input = absolute_path(self.input.as_ref());
                return Err(exceptions::error("picard.PicardException", format!("File {} should be coordinate sorted but the header says the sort order is {order:?}. If you believe the file to be coordinate sorted you may pass ASSUME_SORTED=true",input.display())).into());
            }
        }
        let all_records = collectors.setup(&header, self.input)?;
        let mut progress = progress_logger(CLASS, 1_000_000, "Processed", "records");
        let mut read = || -> NativeResult<()> {
            let mut records = if collectors.only_read() {
                reader.final_bam_tag_iterator()?
            } else {
                reader.iterator()?
            };
            if parallelism::threads() > 1
                && self.io.policy != "LENIENT"
                && records.is_bam()
                && let Some(result) = collectors.batches(&mut Scan {
                    records: &mut records,
                    walker: &mut walker,
                    progress: &mut progress,
                    stop_after: self.stop_after,
                    all_records,
                })
            {
                return result;
            }
            for item in records {
                let record = item?;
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
                let place = record.getReferenceIndex();
                let late = progress.before(&record);
                collectors.accept(record, reference)?;
                progress.after(late)?;
                if self.stop_after > 0 && progress.getCount() >= self.stop_after {
                    break;
                }
                if !all_records && place? == SAMRecord::NO_ALIGNMENT_REFERENCE_INDEX {
                    break;
                }
            }
            Ok(())
        };
        let result = read();
        drop(reader);
        // A collector that failed did so before the reader reached a later error.
        collectors.complete()?;
        result?;
        collectors.finish()
    }
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;
    use crate::helpers::{exceptions, uncaught::describe};
    use ruhtsjdk::htsjdk::samtools::{
        SAMSequenceRecord,
        util::{BlockCompressedOutputStream, Log, LogStream},
    };
    use std::{
        io::Write,
        panic::{AssertUnwindSafe, catch_unwind},
        sync::{Mutex, MutexGuard},
    };

    #[derive(Clone, Copy, Debug, PartialEq)]
    enum Step {
        Make,
        Setup,
        Record(usize),
        Finish,
    }
    /// A collector that writes down its calls and fails at one of them, or never.
    struct Plan<'a> {
        id: usize,
        fails: Option<(Step, bool)>,
        all_records: bool,
        log: &'a Mutex<Vec<(usize, String)>>,
    }
    struct Recorder<'a> {
        plan: &'a Plan<'a>,
        seen: usize,
    }
    impl Plan<'_> {
        fn step(&self, step: Step, text: String) -> NativeResult<()> {
            self.log.lock().unwrap().push((self.id, text));
            match self.fails {
                Some((at, false)) if at == step => {
                    let inner = exceptions::null("inner");
                    let outer = exceptions::picard_error(format!("{} {step:?}", self.id));
                    Err(exceptions::caused(outer, inner).into())
                }
                Some((at, true)) if at == step => {
                    std::panic::resume_unwind(Box::new(format!("{} {step:?}", self.id)))
                }
                _ => Ok(()),
            }
        }
    }
    impl CollectorSource for Plan<'_> {
        fn collector(&self) -> NativeResult<Box<dyn SinglePassCollector + '_>> {
            self.step(Step::Make, "make".into())?;
            Ok(Box::new(Recorder {
                plan: self,
                seen: 0,
            }))
        }
        fn cost(&self) -> u32 {
            (self.id * 7 % 4) as u32
        }
    }
    impl SinglePassCollector for Recorder<'_> {
        fn usesNoRefReads(&self) -> bool {
            self.plan.all_records
        }
        fn setup(&mut self, _header: &SAMFileHeader, input: &str) -> NativeResult<()> {
            self.plan.step(Step::Setup, format!("setup {input}"))
        }
        fn acceptRead(
            &mut self,
            record: &SAMRecord,
            reference: Option<&ReferenceSequence>,
        ) -> NativeResult<()> {
            self.seen += 1;
            let tags = record.getStringAttribute("ZZ");
            let tags = match tags {
                Ok(tag) => tag.map(str::to_owned),
                Err(e) => return Err(Box::new(e)),
            };
            let reference = reference.map(|r| (r.getName().to_owned(), r.length()));
            let text = format!(
                "{:?} {tags:?} {reference:?}",
                record.tryGetReadName().unwrap()
            );
            self.plan.step(Step::Record(self.seen - 1), text)
        }
        fn finish(&mut self) -> NativeResult<()> {
            self.plan.step(Step::Finish, "finish".into())
        }
    }

    /// The outcome, the calls of each collector, and the calls outside the scan in their order.
    /// After a failure within the scan, other threads may have gone on for some records.
    type Outcome = (Result<(), String>, Vec<Vec<String>>, Vec<(usize, String)>);
    fn outcome(
        plans: &[Plan<'_>],
        run: impl FnOnce() -> NativeResult<()>,
        log: &Mutex<Vec<(usize, String)>>,
    ) -> Outcome {
        log.lock().unwrap().clear();
        let result = match catch_unwind(AssertUnwindSafe(run)) {
            Ok(result) => result.map_err(|e| describe(&*e)),
            Err(panic) => Err(format!("panic {}", panic.downcast_ref::<String>().unwrap())),
        };
        let calls = std::mem::take(&mut *log.lock().unwrap());
        let of = |id| calls.iter().filter(move |c| c.0 == id).map(|c| c.1.clone());
        let single = |c: &(usize, String)| !c.1.starts_with("Some");
        (
            result,
            plans.iter().map(|plan| of(plan.id).collect()).collect(),
            calls.iter().filter(|c| single(c)).cloned().collect(),
        )
    }

    /// Fails at the record with this name, if any, and asks for the CIGAR of the others. The first
    /// collector is the last one to ask.
    #[derive(Clone, Copy)]
    struct Asker(usize, Option<&'static str>);
    impl CollectorSource for Asker {
        fn collector(&self) -> NativeResult<Box<dyn SinglePassCollector + '_>> {
            Ok(Box::new(*self))
        }
        fn cost(&self) -> u32 {
            1
        }
    }
    impl SinglePassCollector for Asker {
        fn setup(&mut self, _header: &SAMFileHeader, _input: &str) -> NativeResult<()> {
            Ok(())
        }
        fn acceptRead(
            &mut self,
            record: &SAMRecord,
            _reference: Option<&ReferenceSequence>,
        ) -> NativeResult<()> {
            if self.0 == 0 && record.getReadLength() == 0 {
                std::thread::sleep(std::time::Duration::from_millis(5));
            }
            if self.1.is_some() && record.tryGetReadName().unwrap() == self.1 {
                return Err(exceptions::picard_error(format!("{} fails", self.0)).into());
            }
            let cigar = record.getCigar().map(|_| ());
            cigar.map_err(|e| exceptions::picard_error(format!("{} {e}", self.0)).into())
        }
        fn finish(&mut self) -> NativeResult<()> {
            Ok(())
        }
    }

    /// A STRICT reader does not look at the CIGAR of a mapped record without bases. HTSJDK validates
    /// it in the first call of `getCigar` and does not report the error again.
    #[test]
    fn the_first_collector_gets_an_error_that_is_reported_once() {
        let path = std::env::temp_dir().join(format!("rupicard-once-{}.bam", std::process::id()));
        let input = path.to_str().unwrap();
        let mut header = SAMFileHeader::new();
        header
            .addSequence(SAMSequenceRecord::new("a", 1000).unwrap())
            .unwrap();
        header.setSortOrder(SortOrder::coordinate);
        let header = Arc::new(header);
        let io = AlignmentIo::default();
        let mut writer = io.writer(header.clone(), true, input).unwrap();
        for i in 0..600 {
            let mut record = SAMRecord::new(header.clone());
            record.setReadName(Some(format!("r{i}").as_str()));
            record.setReferenceName("a").unwrap();
            record.setAlignmentStart(1);
            let damaged = i == 300;
            record.setCigarString(if damaged { "2M1H2M" } else { "4M" });
            let length = if damaged { 0 } else { 4 };
            record.setReadBases(vec![b'A'; length]);
            record.setBaseQualities(vec![30; length]);
            writer.addAlignment(record).unwrap();
        }
        writer.close().unwrap();
        for policy in ["STRICT", "SILENT"] {
            let program = SinglePassSamProgram {
                input,
                io: AlignmentIo {
                    policy: policy.into(),
                    ..AlignmentIo::default()
                },
                assume_sorted: false,
                stop_after: 0,
            };
            let text = |result: NativeResult<()>| result.map_err(|e| describe(&*e));
            // The damaged record, its neighbours, and one of the next batch.
            let places = [None, Some("r299"), Some("r300"), Some("r301"), Some("r599")];
            for case in 0..places.len().pow(3) {
                let place = |id: u32| places[case / places.len().pow(id) % places.len()];
                let sources = [0, 1, 2].map(|id| Asker(id as usize, place(id)));
                let [mut a, mut b, mut c] = sources;
                let expected = program.makeItSo(&mut SameThread(&mut [&mut a, &mut b, &mut c]));
                let expected = text(expected);
                if case == 0 {
                    assert_eq!(expected.is_err(), policy == "STRICT", "{expected:?}");
                }
                for workers in [2, 3] {
                    let actual = text(program.with_threads(&sources, workers).unwrap());
                    assert_eq!(actual, expected, "{case} {workers}");
                }
            }
        }
        std::fs::remove_file(&path).unwrap();
    }

    /// Fails at the record with this number, and sleeps so that the reader is far ahead of it.
    #[derive(Clone, Copy)]
    struct Late(usize, usize);
    impl CollectorSource for Late {
        fn collector(&self) -> NativeResult<Box<dyn SinglePassCollector + '_>> {
            Ok(Box::new(*self))
        }
        fn cost(&self) -> u32 {
            1
        }
    }
    impl SinglePassCollector for Late {
        fn setup(&mut self, _header: &SAMFileHeader, _input: &str) -> NativeResult<()> {
            Ok(())
        }
        fn acceptRead(
            &mut self,
            _record: &SAMRecord,
            _reference: Option<&ReferenceSequence>,
        ) -> NativeResult<()> {
            if self.1 == 0 {
                std::thread::sleep(std::time::Duration::from_millis(1));
                self.1 = usize::MAX;
            }
            self.0 = self.0.wrapping_sub(1);
            if self.0 == usize::MAX {
                return Err("late".into());
            }
            Ok(())
        }
        fn finish(&mut self) -> NativeResult<()> {
            Ok(())
        }
    }

    /// What all threads of the tests log while it lives. Other tests may log too.
    pub(crate) struct Lines {
        bytes: Arc<Mutex<Vec<u8>>>,
        before: LogStream,
        _one: MutexGuard<'static, ()>,
    }
    impl Lines {
        pub(crate) fn new() -> Self {
            #[derive(Default)]
            struct Output(Arc<Mutex<Vec<u8>>>);
            impl std::io::Write for Output {
                fn write(&mut self, bytes: &[u8]) -> std::io::Result<usize> {
                    self.0.lock().unwrap().write(bytes)
                }
                fn flush(&mut self) -> std::io::Result<()> {
                    Ok(())
                }
            }
            static ONE: Mutex<()> = Mutex::new(());
            let output = Output::default();
            let lines = Self {
                _one: ONE.lock().unwrap_or_else(|e| e.into_inner()),
                bytes: output.0.clone(),
                before: Log::getGlobalPrintStream(),
            };
            Log::setGlobalPrintStream(LogStream::new(output));
            lines
        }
        pub(crate) fn with(&self, text: &str) -> Vec<String> {
            let all = String::from_utf8(self.bytes.lock().unwrap().clone()).unwrap();
            let lines = all.lines().filter(|line| line.contains(text));
            lines.map(str::to_owned).collect()
        }
    }
    impl Drop for Lines {
        fn drop(&mut self) {
            Log::setGlobalPrintStream(self.before.clone());
        }
    }

    /// The calling thread logs before each record, as a reader may do.
    #[test]
    fn messages_appear_while_the_reader_reads() {
        const RECORDS: usize = 20_000;
        let lines = Lines::new();
        let log = Log::getInstance("Reader");
        let run = |name: &str, fails: usize, panics: usize| {
            let count = || lines.with(name).len();
            let reports = Reports::default();
            let sources = [Late(fails, 1), Late(usize::MAX - 1, 1)];
            let mut most = 0;
            let result = catch_unwind(AssertUnwindSafe(|| {
                std::thread::scope(|scope| {
                    let threads =
                        CollectorThreads::start(scope, &sources, 2, "input", &reports, false);
                    let mut threads = threads.unwrap();
                    threads.make()?;
                    let header = Arc::new(SAMFileHeader::new());
                    threads.setup(&header, "input")?;
                    let mut read = || {
                        for i in 0..RECORDS {
                            log.warn([format!("{name}{i}")]);
                            assert!(i != panics, "the reader is broken");
                            let mut record = SAMRecord::new(header.clone());
                            record.setReadBases(b"A".to_vec());
                            threads.accept(record, None)?;
                            if i % 256 == 0 {
                                most = most.max(i + 1 - count());
                            }
                        }
                        Ok(())
                    };
                    let result: NativeResult<()> = read();
                    threads.complete()?;
                    result
                })
            }));
            let result = result.map(|result| result.map_err(|e| describe(&*e)));
            let expected: Vec<_> = (0..count()).map(|i| format!("{name}{i}")).collect();
            let actual = lines.with(name);
            let texts = actual.iter().map(|line| line.rsplit('\t').next());
            assert!(texts.eq(expected.iter().map(|text| Some(text.as_str()))));
            (result.ok(), actual.len(), most)
        };
        let (result, count, most) = run("whole", usize::MAX - 1, RECORDS);
        assert_eq!((result, count), (Some(Ok(())), RECORDS));
        // 8 batches wait, and each thread has one more.
        assert!(most <= 12 * 256, "{most}");
        for at in [0, 1, 255, 256, 9_999] {
            let (result, count, _) = run(&format!("fail{at}-"), at, RECORDS);
            assert_eq!((result, count), (Some(Err("late".into())), at + 1));
        }
        let (result, count, _) = run("panic", usize::MAX - 1, 9_999);
        assert_eq!((result, count), (None, 10_000));
    }

    /// Logs at every record whose number its first field divides, and fails at that of the second.
    #[derive(Clone, Copy)]
    struct Talker(usize, usize, usize);
    impl CollectorSource for Talker {
        fn collector(&self) -> NativeResult<Box<dyn SinglePassCollector + '_>> {
            Ok(Box::new(*self))
        }
        fn cost(&self) -> u32 {
            1
        }
    }
    impl SinglePassCollector for Talker {
        fn setup(&mut self, _header: &SAMFileHeader, _input: &str) -> NativeResult<()> {
            Ok(())
        }
        fn printsInAcceptRead(&self) -> bool {
            true
        }
        fn acceptRead(
            &mut self,
            _record: &SAMRecord,
            _reference: Option<&ReferenceSequence>,
        ) -> NativeResult<()> {
            let seen = self.2;
            self.2 += 1;
            if seen.is_multiple_of(self.0) {
                Log::getInstance("Talker").warn([format!("talk {seen} by {}", self.0)]);
            }
            if seen == self.1 {
                return Err(format!("{} fails", self.0).into());
            }
            Ok(())
        }
        fn finish(&mut self) -> NativeResult<()> {
            Log::getInstance("Talker").warn([format!("talk at the end by {}", self.0)]);
            Ok(())
        }
    }

    /// The lines of the reader and of the collectors come in the order of the calls, and none comes
    /// from a call behind a failure.
    #[test]
    fn collectors_print_what_they_print_on_one_thread() {
        const RECORDS: usize = 1500;
        const NEVER: usize = usize::MAX;
        let lines = Lines::new();
        let header = Arc::new(SAMFileHeader::new());
        for (a, b) in [
            (NEVER, NEVER),
            (0, 0),
            (700, 699),
            (700, 700),
            (1499, 256),
            (255, NEVER),
        ] {
            let sources = [Talker(1, a, 0), Talker(7, NEVER, 0), Talker(2, b, 0)];
            type Reader<'a> = &'a mut dyn FnMut(usize) -> NativeResult<()>;
            let run = |collectors: &mut dyn FnMut(Reader) -> NativeResult<()>| {
                let before = lines.with("talk").len();
                let mut reader = |i: usize| {
                    if i.is_multiple_of(5) {
                        Log::getInstance("Reader").warn([format!("talk before {i}")]);
                    }
                    Ok(())
                };
                let result = collectors(&mut reader).map_err(|e| describe(&*e));
                let mut lines = lines.with("talk").split_off(before);
                for line in &mut lines {
                    *line = line.rsplit('\t').next().unwrap().to_owned();
                }
                (result, lines)
            };
            let scan = |collectors: &mut dyn FnMut(SAMRecord) -> NativeResult<()>,
                        reader: Reader| {
                (0..RECORDS).try_for_each(|i| {
                    reader(i)?;
                    let mut record = SAMRecord::new(header.clone());
                    record.setReadBases(b"A".to_vec());
                    collectors(record)
                })
            };
            let expected = run(&mut |reader| {
                let [mut a, mut b, mut c] = sources;
                let mut all: [&mut dyn SinglePassCollector; 3] = [&mut a, &mut b, &mut c];
                let mut all = SameThread(&mut all);
                scan(&mut |record| all.accept(record, None), reader)?;
                all.finish()
            });
            assert!(expected.1.len() > 1 && expected.1.len() < 4 * RECORDS);
            for workers in [1, 2, 3] {
                let actual = run(&mut |reader| {
                    let reports = Reports::default();
                    std::thread::scope(|scope| {
                        let all =
                            CollectorThreads::start(scope, &sources, workers, "", &reports, false);
                        let mut all = all.unwrap();
                        all.make()?;
                        all.setup(&header, "")?;
                        let result = scan(&mut |record| all.accept(record, None), reader);
                        all.complete()?;
                        result?;
                        all.finish()
                    })
                });
                assert_eq!(actual, expected, "{a} {b} {workers}");
            }
        }
    }

    /// The reader warns when it meets the end of an input without the empty block behind it. On one
    /// thread it does not get there if a collector fails before.
    #[test]
    fn the_reader_prints_what_it_prints_on_one_thread() {
        let directory = std::env::temp_dir().join(format!("rupicard-end-{}", std::process::id()));
        std::fs::create_dir_all(&directory).unwrap();
        let mut header = SAMFileHeader::new();
        header
            .addSequence(SAMSequenceRecord::new("a", 1000).unwrap())
            .unwrap();
        header.setSortOrder(SortOrder::coordinate);
        let header = Arc::new(header);
        let whole = directory.join("whole.bam");
        let io = AlignmentIo::default();
        let mut text = Vec::new();
        text.extend(b"@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:a\tLN:1000\n");
        let mut writer = io
            .writer(header.clone(), true, whole.to_str().unwrap())
            .unwrap();
        // The text is several times as long as the buffer of its reader.
        for i in 0..600 {
            let mut record = SAMRecord::new(header.clone());
            record.setReadName(Some(format!("r{i}").as_str()));
            record.setReferenceName("a").unwrap();
            record.setAlignmentStart(1);
            record.setCigarString("500M");
            record.setReadBases(vec![b'A'; 500]);
            record.setBaseQualities(vec![30; 500]);
            text.extend(record.getSAMString().unwrap().bytes());
            text.push(b'\n');
            writer.addAlignment(record).unwrap();
        }
        writer.close().unwrap();
        let bam = std::fs::read(&whole).unwrap();
        let compress = |text: &[u8]| {
            let mut blocks = Vec::new();
            let mut output = BlockCompressedOutputStream::new(&mut blocks, None).unwrap();
            output.write_all(text).unwrap();
            output.close().unwrap();
            drop(output);
            blocks
        };
        // Without the last line end, the reader meets the end of the file in the last record.
        let inputs = [
            ("bam", bam),
            ("sam.gz", compress(&text)),
            ("cut.sam.gz", compress(&text[..text.len() - 1])),
        ];

        let lines = Lines::new();
        let mut printed = [0; 2];
        for (format, bytes) in &inputs {
            // The empty block has 28 bytes.
            let cut = &bytes[..bytes.len() - 28];
            for at in (0..620).step_by(31).chain([597, 598, 599]) {
                let run = |workers: usize| {
                    // The library speaks only once about each file.
                    let input = directory.join(format!("{at}-{workers}.{format}"));
                    std::fs::write(&input, cut).unwrap();
                    let input = input.to_str().unwrap();
                    let program = SinglePassSamProgram {
                        input,
                        io: AlignmentIo::default(),
                        assume_sorted: false,
                        stop_after: 0,
                    };
                    let sources = [Late(at, 0), Late(at + 2, 1)];
                    let [mut a, mut b] = sources;
                    let result = if workers == 0 {
                        program.makeItSo(&mut SameThread(&mut [&mut a, &mut b]))
                    } else {
                        program.with_threads(&sources, workers).unwrap()
                    };
                    let warnings = lines.with(input).len();
                    (result.map_err(|e| describe(&*e)), warnings)
                };
                let expected = run(0);
                let late = if at < 600 { Err("late".into()) } else { Ok(()) };
                assert_eq!(expected.0, late, "{format} {at}");
                printed[usize::from(expected.1 > 0)] += 1;
                for workers in [1, 2] {
                    assert_eq!(run(workers), expected, "{format} {at} {workers}");
                }
            }
        }
        std::fs::remove_dir_all(&directory).unwrap();
        assert!(printed[0] > 30 && printed[1] > 2, "{printed:?}");
    }

    #[test]
    fn threads_give_the_outcome_of_one_thread() {
        let directory = std::env::temp_dir().join(format!("rupicard-pass-{}", std::process::id()));
        std::fs::create_dir_all(&directory).unwrap();
        let path = |name: &str| directory.join(name).to_str().unwrap().to_owned();
        std::fs::write(path("r.fa"), ">a\nACGTACGTAC\n>b\nACGTACGTACGTACGTACGT\n").unwrap();
        std::fs::write(path("r.fa.fai"), "a\t10\t3\t10\t11\nb\t20\t17\t20\t21\n").unwrap();
        let header = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:a\tLN:10\n@SQ\tSN:b\tLN:20\n";
        std::fs::write(path("r.dict"), header).unwrap();
        let mut seed = 17_u32;
        let mut random = |n: usize| {
            seed = seed.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
            (seed >> 8) as usize % n
        };
        let log = Mutex::new(Vec::new());
        let (mut failures, mut panics) = (0, 0);
        for round in 0..400 {
            let count = [0, 1, 255, 256, 257, 700][random(6)];
            let (first, mapped) = (random(count + 1), random(count + 1));
            // Some inputs end with a line that cannot be read.
            let broken = random(4) == 0;
            let mut text = header.to_owned();
            for i in 0..count {
                let place = match i {
                    i if i < first.min(mapped) => "0\ta\t1\t9\t4M",
                    i if i < mapped => "0\tb\t2\t9\t4M",
                    _ => "4\t*\t0\t0\t*",
                };
                text += &format!("r{i}\t{place}\t*\t0\t0\tACGT\tIIII\tZZ:Z:{i}\n");
            }
            if broken {
                text += "x\t0\ta\t1\t9\t4M\t*\t0\t0\tACGT\tIII\n";
            }
            let input = path("in.sam");
            std::fs::write(&input, text).unwrap();
            let all_records = random(3) != 0;
            let plans: Vec<_> = (0..1 + random(6))
                .map(|id| Plan {
                    id,
                    fails: (random(4) == 0).then(|| {
                        let step = match random(12) {
                            0 => Step::Make,
                            1 => Step::Setup,
                            2 => Step::Finish,
                            _ => Step::Record(random(count + 1)),
                        };
                        (step, random(4) == 0)
                    }),
                    all_records,
                    log: &log,
                })
                .collect();
            let program = SinglePassSamProgram {
                input: &input,
                io: AlignmentIo {
                    reference: (round % 3 != 0).then(|| path("r.fa").into()),
                    policy: ["STRICT", "SILENT"][round % 2].into(),
                    ..AlignmentIo::default()
                },
                assume_sorted: true,
                stop_after: [0, 0, 300][random(3)],
            };
            let serial = || {
                let collectors: Result<Vec<_>, _> = plans.iter().map(Plan::collector).collect();
                let mut collectors = collectors?;
                let mut all: Vec<_> = collectors.iter_mut().map(|c| c.as_mut() as _).collect();
                program.makeItSo(&mut SameThread(&mut all))
            };
            let expected = outcome(&plans, serial, &log);
            for workers in [1, 2, 3, 8] {
                let threads = || program.with_threads(&plans, workers).unwrap();
                let actual = outcome(&plans, threads, &log);
                assert_eq!(actual.0, expected.0, "{round} {workers}");
                assert_eq!(actual.2, expected.2, "{round} {workers}");
                for (calls, wanted) in actual.1.iter().zip(&expected.1) {
                    // A collector behind the failing one may have seen more records.
                    assert!(calls.starts_with(wanted), "{round} {workers}");
                    assert!(expected.0.is_err() || calls == wanted, "{round} {workers}");
                }
            }
            failures += usize::from(expected.0.is_err());
            panics += usize::from(expected.0.is_err_and(|e| e.starts_with("panic")));
        }
        std::fs::remove_dir_all(&directory).unwrap();
        assert!(failures > 80 && panics > 10, "{failures} {panics}");
    }

    /// A batch looks at the lengths of the name, the CIGAR and the bases, but not at that of the
    /// qualities. Only the collector that asks for them notices that they end early.
    #[test]
    fn qualities_that_end_early_fail_in_a_batch_like_on_one_thread() {
        use super::super::{
            artifacts::collect_sequencing_artifact_metrics::{
                ArtifactOptions, CollectSequencingArtifactMetrics,
            },
            collect_quality_yield_metrics::CollectQualityYieldMetrics,
            mean_quality_by_cycle::MeanQualityByCycle,
            quality_score_distribution::QualityScoreDistribution,
        };
        use ruhtsjdk::htsjdk::samtools::BAMRecordCodec;
        let directory = std::env::temp_dir().join(format!("rupicard-cut-{}", std::process::id()));
        std::fs::create_dir_all(&directory).unwrap();
        let path = |name: &str| directory.join(name).to_str().unwrap().to_owned();
        std::fs::write(path("r.fa"), format!(">a\n{}\n", "ACGT".repeat(25))).unwrap();
        std::fs::write(path("r.fa.fai"), "a\t100\t3\t100\t101\n").unwrap();
        std::fs::write(path("r.dict"), "@HD\tVN:1.6\n@SQ\tSN:a\tLN:100\n").unwrap();
        let mut header = SAMFileHeader::new();
        let sequence = SAMSequenceRecord::new("a", 100).unwrap();
        header.addSequence(sequence).unwrap();
        let header = Arc::new(header);
        let text = b"@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:a\tLN:100\n@RG\tID:g\n";
        let write = |name: &str, cut: Option<i32>| {
            let mut bytes = b"BAM\x01".to_vec();
            bytes.extend((text.len() as i32).to_le_bytes());
            bytes.extend(text);
            for n in [1_i32, 2] {
                bytes.extend(n.to_le_bytes());
            }
            bytes.extend(b"a\0");
            bytes.extend(100_i32.to_le_bytes());
            for i in 0..10 {
                let mut record = SAMRecord::new(header.clone());
                record.setReadName(Some("r"));
                record.setFlags(99);
                record.setReferenceIndex(0).unwrap();
                record.setMateReferenceIndex(0).unwrap();
                record.setAlignmentStart(1 + 4 * i);
                record.setMateAlignmentStart(90);
                record.setInferredInsertSize(200);
                record.setMappingQuality(60);
                record.setCigarString("8M");
                record.setReadBases(b"ACGTACGT".to_vec());
                record.setBaseQualities(vec![30; 8]);
                let mut frame = Vec::new();
                let mut codec = BAMRecordCodec::new(header.clone());
                codec.encodeTo(&mut record, &mut frame).unwrap();
                if cut == Some(i) {
                    frame.pop();
                    let length = frame.len() as i32 - 4;
                    frame[..4].copy_from_slice(&length.to_le_bytes());
                }
                bytes.extend(frame);
            }
            let mut blocks = Vec::new();
            let mut output = BlockCompressedOutputStream::new(&mut blocks, None).unwrap();
            output.write_all(&bytes).unwrap();
            output.close().unwrap();
            drop(output);
            std::fs::write(path(name), blocks).unwrap();
        };
        write("whole.bam", None);
        write("cut.bam", Some(5));
        let io = AlignmentIo {
            policy: "SILENT".into(),
            ..AlignmentIo::default()
        };
        let mut reader = io.reader(path("cut.bam")).unwrap();
        let batch = reader.iterator().unwrap().take_batch(0, 10).unwrap();
        assert_eq!(batch.count(), 10);
        let (input, output) = (path("whole.bam"), path("out"));
        let storage = std::sync::OnceLock::new();
        let options = || CycleOutput {
            input: Some(&input),
            output: Some(&output),
            chart: Some(&output),
            aligned_only: false,
            pf_only: false,
            headers: MetricsFile::new(),
        };
        let program = |id: usize| -> Box<dyn SinglePassCollector + '_> {
            match id {
                0 => Box::new(CollectQualityYieldMetrics {
                    output: Some(&output),
                    headers: MetricsFile::new(),
                    original: false,
                    secondary: false,
                    supplementary: false,
                    flow: false,
                    collector: None,
                }),
                1 => Box::new(MeanQualityByCycle::new(options())),
                2 => Box::new(QualityScoreDistribution::new(options(), false)),
                _ => {
                    let options = ArtifactOptions {
                        output: &output,
                        intervals: None,
                        db_snp: None,
                        min_quality: 20,
                        min_mapping: 30,
                        min_insert: 60,
                        max_insert: 600,
                        unpaired: false,
                        duplicates: false,
                        include_non_pf: false,
                        tandem: false,
                        use_oq: false,
                        size: 1,
                        contexts: Vec::new(),
                        extension: "",
                    };
                    let headers = MetricsFile::new();
                    Box::new(CollectSequencingArtifactMetrics::new(
                        options, headers, &storage,
                    ))
                }
            }
        };
        let run = |id: usize, name: &str, batches: bool| {
            let mut program = program(id);
            let mut all: [&mut dyn SinglePassCollector; 1] = [program.as_mut()];
            let mut all = SameThread(&mut all);
            let mut reader = io.reader(path(name)).unwrap();
            let header = reader.getSharedFileHeader().unwrap();
            all.setup(&header, &path(name)).unwrap();
            let mut walker = Some(ReferenceSequenceFileWalker::fromPath(path("r.fa")).unwrap());
            let mut records = reader.iterator().unwrap();
            let result = if batches {
                let mut scan = Scan {
                    records: &mut records,
                    walker: &mut walker,
                    progress: &mut progress_logger("Cut", 100, "Processed", "records"),
                    stop_after: 0,
                    all_records: true,
                };
                all.batches(&mut scan).expect("a program with batches")
            } else {
                records.try_for_each(|record| {
                    let reference = walker.as_mut().unwrap().get(0)?;
                    all.accept(record?, Some(reference))
                })
            };
            result.map_err(|e| describe(&*e))
        };
        for id in 0..4 {
            assert_eq!(run(id, "whole.bam", false), Ok(()), "{id}");
            assert_eq!(run(id, "whole.bam", true), Ok(()), "{id}");
            let expected = run(id, "cut.bam", false).unwrap_err();
            // The artifact metrics fail already at the read group, whose tag is behind the qualities.
            let class = ["ArrayIndexOutOfBounds", "IndexOutOfBounds"][id / 3];
            assert!(
                expected.starts_with(&format!("java.lang.{class}Exception")),
                "{id} {expected}"
            );
            assert_eq!(run(id, "cut.bam", true), Err(expected), "{id}");
        }
        std::fs::remove_dir_all(&directory).unwrap();
    }

    #[test]
    fn each_collector_receives_the_same_record_and_reference() {
        struct Observer<'a>(&'a ReferenceSequence, Vec<*const SAMRecord>);
        impl SinglePassCollector for Observer<'_> {
            fn setup(&mut self, _: &SAMFileHeader, _: &str) -> NativeResult<()> {
                Ok(())
            }
            fn acceptRead(
                &mut self,
                record: &SAMRecord,
                reference: Option<&ReferenceSequence>,
            ) -> NativeResult<()> {
                assert!(std::ptr::eq(self.0, reference.unwrap()));
                assert_eq!(record.tryGetBaseQualities()?, Some(&[12][..]));
                self.1.push(record);
                Ok(())
            }
            fn finish(&mut self) -> NativeResult<()> {
                Ok(())
            }
        }
        let mut record = SAMRecord::new(None);
        record.setBaseQualities(vec![12]);
        let reference = ReferenceSequence::new("ref", 0, b"ACGT".to_vec());
        let mut first = Observer(&reference, Vec::new());
        let mut second = Observer(&reference, Vec::new());
        SameThread(&mut [&mut first, &mut second])
            .accept(record, Some(&reference))
            .unwrap();
        assert_eq!(first.1.len(), 1);
        assert_eq!(first.1, second.1);
    }
}
