//! Port of `picard/vcf/processor/VariantAccumulatorExecutor.java` (owner: T27).
// Copyright (c) 2015 The Broad Institute. See licenses/picard-LICENSE.txt.

#![allow(non_snake_case)]

use super::variant_iterator_producer::{JavaThread, Readers, Threadsafe, VariantIteratorProducer};
use super::variant_processor::{Accumulator, AccumulatorGenerator};
use crate::helpers::{exceptions, lifecycle, uncaught};
use crate::picard::{
    cmdline::command_line_program::NativeResult,
    util::{atomic_iterator::AtomicIterator, iterators::atomic_iterator_of},
};
use ruhtsjdk::htsjdk::samtools::util::{Log, parallelism::Ordered};
use rupicard_jdk::java::lang::throwable::JavaException;
use std::{
    any::Any,
    convert::Infallible,
    panic::{AssertUnwindSafe, catch_unwind},
    rc::Rc,
    sync::{Arc, Mutex, MutexGuard, PoisonError},
};

pub trait VariantAccumulatorExecutor<A: Accumulator<R>, R> {
    fn start(&mut self) -> NativeResult<()>;
    fn awaitCompletion(&mut self) -> NativeResult<()>;
    fn accumulators(&self) -> &[Arc<Mutex<A>>];
}

/// The logger of the class in Java
fn log() -> Log {
    lifecycle::log("MultiThreadedChunkBased")
}

fn lock<T>(value: &Mutex<T>) -> MutexGuard<'_, T> {
    value.lock().unwrap_or_else(PoisonError::into_inner)
}

struct Dispatch {
    producer: Arc<Threadsafe>,
    segments: Box<dyn AtomicIterator<usize, Infallible> + Sync + Send>,
    open_query: Mutex<()>,
    children_errors: Mutex<Vec<String>>,
}

// Equivalence: EQP-VCF-CHUNKS
pub struct MultiThreadedChunkBased<A: Accumulator<R>, R> {
    dispatch: Arc<Dispatch>,
    accumulators: Vec<Arc<Mutex<A>>>,
    jobs: Ordered<()>,
    started: bool,
    shutdown: bool,
    accumulator_count: usize,
    accumulator_generator: Rc<dyn AccumulatorGenerator<A, R>>,
}

impl<A: Accumulator<R>, R> MultiThreadedChunkBased<A, R> {
    pub fn new(
        num_threads: i32,
        producer: Arc<Threadsafe>,
        accumulator_generator: impl AccumulatorGenerator<A, R> + 'static,
    ) -> NativeResult<Self> {
        Self::with_generator(num_threads, producer, Rc::new(accumulator_generator))
    }

    pub(super) fn with_generator(
        num_threads: i32,
        producer: Arc<Threadsafe>,
        accumulator_generator: Rc<dyn AccumulatorGenerator<A, R>>,
    ) -> NativeResult<Self> {
        if num_threads < 1 {
            return Err(exceptions::without_message("java.lang.IllegalArgumentException").into());
        }
        let segments = atomic_iterator_of(producer.iterators().map(|index| Ok(Some(index))));
        Ok(Self {
            dispatch: Arc::new(Dispatch {
                producer,
                segments: Box::new(segments),
                open_query: Mutex::new(()),
                children_errors: Mutex::new(Vec::new()),
            }),
            accumulators: Vec::new(),
            jobs: Ordered::new(),
            started: false,
            shutdown: false,
            // Even an idle accumulator contributes rows to the merge. Keep
            // Picard's count and order, and let Ordered bound the threads.
            // See EQP-VCF-CHUNKS.
            accumulator_count: num_threads as usize,
            accumulator_generator,
        })
    }
}

impl<A: Accumulator<R>, R> VariantAccumulatorExecutor<A, R> for MultiThreadedChunkBased<A, R> {
    // Equivalence: EQP-VCF-CHUNKS
    fn start(&mut self) -> NativeResult<()> {
        self.started = true;
        for _ in 0..self.accumulator_count {
            let accumulator = self.accumulator_generator.build()?;
            self.accumulators.push(Arc::new(Mutex::new(accumulator)));
            // On a second start(), Java builds and records one more accumulator
            // before submitting to the executor that has already shut down.
            if self.shutdown {
                return Err(exceptions::without_message(
                    "java.util.concurrent.RejectedExecutionException",
                )
                .into());
            }
        }
        // Finish setup before submitting any jobs. A generator error must
        // not leave workers running after the command returns.
        for (number, accumulator) in self.accumulators.iter().enumerate() {
            let worker = Worker::new(Arc::clone(accumulator), JavaThread(number));
            let dispatch = Arc::clone(&self.dispatch);
            // While a worker holds open_query, it may neither submit a job
            // to this pool nor wait for one. Both can run another worker on
            // its thread (a submit does if the queue is full), which would
            // lock the same mutex again.
            self.jobs.submit(move || worker.run::<R>(&dispatch));
        }
        self.shutdown = true;
        Ok(())
    }

    fn accumulators(&self) -> &[Arc<Mutex<A>>] {
        &self.accumulators
    }

    // Equivalence: EQP-VCF-CHUNKS
    fn awaitCompletion(&mut self) -> NativeResult<()> {
        if !self.started {
            return Err(exceptions::error(
                "java.lang.IllegalStateException",
                "This method can be called only after the executor has been started.",
            )
            .into());
        }
        // Join every job, even when the first one failed. Repeated waits
        // observe the same list of errors in the order the workers reported.
        while !self.jobs.is_empty() {
            if let Err(error) = catch_unwind(AssertUnwindSafe(|| self.jobs.take())) {
                lock(&self.dispatch.children_errors).push(panic_message(error.as_ref()));
            }
        }
        let errors = lock(&self.dispatch.children_errors);
        if !errors.is_empty() {
            return Err(MultiException::new(errors.clone()).to_java().into());
        }
        Ok(())
    }
}

const MULTI_EXCEPTION: &str =
    "picard.vcf.processor.VariantAccumulatorExecutor$MultiThreadedChunkBased$MultiException";

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct MultiException {
    pub children_exceptions: Vec<String>,
}

impl MultiException {
    pub fn new(children_exceptions: Vec<String>) -> Self {
        Self {
            children_exceptions,
        }
    }

    pub fn getMessage(&self) -> String {
        format!(
            "Children threads encountered exceptions:\n{}",
            self.children_exceptions.join("\n\t")
        )
    }

    fn to_java(&self) -> JavaException {
        exceptions::error(MULTI_EXCEPTION, self.getMessage())
    }
}

fn panic_message(error: &(dyn Any + Send)) -> String {
    if let Some(s) = error.downcast_ref::<String>() {
        s.clone()
    } else if let Some(s) = error.downcast_ref::<&str>() {
        s.to_string()
    } else {
        "worker panicked".to_owned()
    }
}

/// `Throwable.getMessage()`.
fn child_message(error: &(dyn std::error::Error + 'static)) -> String {
    let message = exceptions::throwable(error).and_then(|thrown| thrown.getMessage());
    message.map_or_else(|| error.to_string(), |text| text.to_string_lossy())
}

struct Worker<A> {
    processor: Arc<Mutex<A>>,
    thread: JavaThread,
}

impl<A> Worker<A> {
    fn new(processor: Arc<Mutex<A>>, thread: JavaThread) -> Self {
        Self { processor, thread }
    }

    // Equivalence: EQP-VCF-CHUNKS
    fn run<R>(self, dispatch: &Dispatch)
    where
        A: Accumulator<R>,
    {
        // Readers and all borrowed iterators stay on the thread that opened
        // them. Render failures here while their non-Send causes are available.
        let mut readers = Readers::of(self.thread);
        let processing = catch_unwind(AssertUnwindSafe(|| -> NativeResult<()> {
            loop {
                let mut reader = {
                    // Java obtains the next lazy query under the atomic
                    // iterator's monitor. Record decoding can run in parallel.
                    let _guard = lock(&dispatch.open_query);
                    let Some(index) = dispatch.segments.next()? else {
                        break;
                    };
                    dispatch.producer.iteratorForSegment(&mut readers, index)?
                };
                // A worker has its own accumulator. The reducer reads it
                // only after awaitCompletion has drained all the jobs.
                let mut processor = lock(&self.processor);
                while reader.hasNext()? {
                    processor.accumulate(reader.next()?)?;
                }
                drop(processor);
                reader.close()?;
                // Picard checks peer errors only after finishing this segment.
                if !lock(&dispatch.children_errors).is_empty() {
                    let thread = self.thread;
                    log().errorLazy(|| {
                        format!("{thread} aborting: observed error in another child thread.")
                    });
                    break;
                }
            }
            Ok(())
        }));
        // The message for the coordinator, and the exception for the log
        let failure = match processing {
            Ok(Ok(())) => None,
            Ok(Err(error)) => {
                let error = error.as_ref();
                Some((child_message(error), uncaught::describe(error)))
            }
            Err(error) => {
                let text = panic_message(error.as_ref());
                Some((text.clone(), text))
            }
        };
        if let Some((message, exception)) = failure {
            lock(&dispatch.children_errors).push(message);
            log().errorWithThrowable(
                &exception,
                ["Unexpected exception encountered in child thread."],
            );
            let _ = readers.close();
        } else if let Err(error) = readers.close() {
            lock(&dispatch.children_errors).push(child_message(error.as_ref()));
        }
        log().debugLazy(|| format!("Thread {} is finishing.", self.thread));
    }
}

#[cfg(test)]
mod tests {
    use super::super::variant_processor::Builder;
    use super::*;
    use crate::helpers::progress::{SharedProgress, progress_logger};
    use crate::picard::{
        arrays::arrays_calling_metric_accumulator::{
            ArraysCallingMetricAccumulator, ArraysCallingResult,
        },
        pedigree::sex::Sex,
        util::db_snp_bit_set_util::DbSnpBitSetUtil,
        vcf::{
            calling_metric_accumulator::{CallingMetricAccumulator, CallingResult},
            gvcf_metric_accumulator::GvcfMetricAccumulator,
            mendelian_violations::{
                mendelian_violation_detector::{DetectorResult, MendelianViolationDetector},
                mendelian_violation_metrics::MendelianViolationMetrics,
            },
            vcf_format_converter::VcfFormatConverter,
        },
    };
    use ruhtsjdk::htsjdk::{
        samtools::util::IntervalList,
        variant::{
            variantcontext::VariantContext,
            vcf::{VCFFileReader, VCFHeader, VCFReader},
        },
    };
    use std::{fmt::Write, path::PathBuf};

    const CONTIGS: [i32; 4] = [200_000_003, 100_000_000, 100_000_001, 9];
    /// With one key more than the threshold of a `HashMap` the order of the rows is another one if
    /// the keys come a second time.
    const SAMPLES: usize = 13;
    const THREADS: [usize; 3] = [1, 2, 5];

    /// SplitMix64
    struct Random(u64);
    impl Random {
        fn below(&mut self, n: usize) -> usize {
            self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
            let mut z = self.0;
            z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
            z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
            ((z ^ (z >> 31)) % n as u64) as usize
        }
        fn pick<T: Copy>(&mut self, values: &[T]) -> T {
            values[self.below(values.len())]
        }

        fn call(&mut self, quiet: bool, bad: bool) -> String {
            if bad {
                return "0/1:7:99:30:9,0,9".to_owned();
            }
            let genotype = match (quiet, self.below(8)) {
                (true, 0..7) | (false, 0..2) => "0/0",
                (true, 7) => "./.",
                (_, 2..5) => "0/1",
                (_, 5) => "./.",
                _ => "1/1",
            };
            let (a, b) = (self.below(60), 1 + self.below(60));
            let [quality, likelihood] = [0; 2].map(|_| self.pick(&[0, 20, 99, 99, 99, 99, 99, 99]));
            let depth = self.pick(&[3, 30, 30, 30, 30, 30, 30, 30]);
            format!("{genotype}:{a},{b}:{quality}:{depth}:{likelihood},0,99")
        }

        /// The records of a file with many of them at the borders of the segments
        fn records(&mut self, samples: usize, failing: bool, calm: bool) -> String {
            let mut places = Vec::new();
            for (contig, &length) in CONTIGS.iter().enumerate() {
                for _ in 0..self.pick(&[0, 9, 14]) {
                    let border = self.pick(&[1, 100_000_000, 200_000_000, length]);
                    let at = border - 4 + self.below(7) as i32;
                    places.push((contig, at.clamp(1, length - 4)));
                }
            }
            places.sort_unstable();
            let bad = if failing {
                self.below(places.len().max(1))
            } else {
                usize::MAX
            };
            let mut text = String::new();
            for (i, (contig, at)) in places.into_iter().enumerate() {
                let alleles = match i == bad {
                    true => "A\tG",
                    false => self.pick(&["A\tG", "C\tT", "A\tC", "A\tG", "AGGG\tA", "T\tTC"]),
                };
                let filter = self.pick(&["PASS", ".", "PASS", "q1", "DUPE", "ZEROED_OUT_ASSAY"]);
                let filter = if i == bad { "PASS" } else { filter };
                write!(
                    text,
                    "c{contig}\t{at}\tr{i}\t{alleles}\t.\t{filter}\t.\tGT:AD:GQ:DP:PL"
                )
                .unwrap();
                let quiet = self.below(3) > 0;
                for sample in 0..samples {
                    // Most rows have few variants, so that parents are often without one.
                    let quiet = quiet && self.below(4) > 0;
                    let call = self.call(quiet, i == bad && sample == 0);
                    write!(text, "\t{}", if calm { "0/0" } else { &call }).unwrap();
                }
                text.push('\n');
            }
            text
        }
    }

    fn header(samples: &[String]) -> String {
        let mut text = "##fileformat=VCFv4.2\n".to_owned();
        for filter in ["q1", "DUPE", "ZEROED_OUT_ASSAY"] {
            writeln!(text, "##FILTER=<ID={filter},Description=\"d\">").unwrap();
        }
        for (key, number, kind) in [
            ("GT", "1", "String"),
            ("AD", "R", "Integer"),
            ("GQ", "1", "Integer"),
            ("DP", "1", "Integer"),
            ("PL", "G", "Integer"),
        ] {
            let line = format!("ID={key},Number={number},Type={kind}");
            writeln!(text, "##FORMAT=<{line},Description=\"d\">").unwrap();
        }
        for (key, value) in [
            ("sampleAlias", "alias"),
            ("arrayType", "type"),
            ("autocallGender", "M"),
            ("autocallVersion", "3"),
            ("autocallDate", "04/16/2014 20:59"),
            ("imagingDate", "4/17/2014 8:13:09 PM"),
            ("extendedIlluminaManifestVersion", "1.3"),
            ("clusterFile", "cluster"),
            ("p95Green", "11"),
            ("p95Red", "12"),
            ("scannerName", "N1"),
        ] {
            writeln!(text, "##{key}={value}").unwrap();
        }
        for (i, length) in CONTIGS.iter().enumerate() {
            writeln!(text, "##contig=<ID=c{i},length={length}>").unwrap();
        }
        let mut columns = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO".to_owned();
        if !samples.is_empty() {
            write!(columns, "\tFORMAT\t{}", samples.join("\t")).unwrap();
        }
        text + &columns + "\n"
    }

    /// Contig, start and end
    type Region = (String, i32, i32);

    struct Case {
        path: PathBuf,
        /// The places that the run is limited to
        regions: Option<(IntervalList, Vec<Region>)>,
        header: VCFHeader,
    }
    impl Case {
        /// The records that Picard looks at, without an index and without segments
        fn records(&self) -> Vec<VariantContext> {
            let mut reader = VCFFileReader::withRequirement(&self.path, false).unwrap();
            let records = reader.iterator().unwrap().map(Result::unwrap);
            records
                .filter(|record| {
                    self.regions.as_ref().is_none_or(|(_, regions)| {
                        regions.iter().any(|(contig, start, stop)| {
                            record.getContig() == contig
                                && record.getStart() <= *stop
                                && record.getEnd() >= *start
                        })
                    })
                })
                .collect()
        }
        fn producer(&self) -> Threadsafe {
            let paths = vec![self.path.clone()];
            match &self.regions {
                None => Threadsafe::byHundredMegabaseChunks(paths),
                Some((list, _)) => {
                    Threadsafe::byHundredMegabaseChunksWithOnTheFlyFilteringByInterval(paths, list)
                }
            }
            .unwrap()
        }
    }

    /// The result for each number of threads. It is that of one accumulator which gets all records in
    /// the order of the file, beside others that get none.
    fn check<A: Accumulator<R>, R: 'static>(
        case: &Case,
        random: &mut Random,
        generate: impl Fn() -> NativeResult<A> + Clone + 'static,
        merge: impl Fn(Vec<R>) -> NativeResult<R> + Clone + 'static,
        show: impl Fn(R) -> String,
    ) -> [Result<String, String>; THREADS.len()] {
        let failed = |error: Box<dyn std::error::Error>| {
            MultiException::new(vec![child_message(error.as_ref())]).getMessage()
        };
        let build = |n| Vec::from_iter((0..n).map(|_| generate().unwrap()));
        let combine = |accumulators: Vec<A>| {
            let results = accumulators.into_iter().map(|mut a| a.result().unwrap());
            show(merge(results.collect()).unwrap())
        };
        let records = case.records();
        THREADS.map(|n| {
            let mut accumulators = build(n);
            let one = random.below(n);
            let result = records
                .iter()
                .try_for_each(|record| accumulators[one].accumulate(record.clone()));
            let expected = result.map(|()| combine(accumulators)).map_err(failed);

            // Any worker can get any segment.
            for _ in 0..2 {
                let producer = case.producer();
                let mut accumulators = build(n);
                let mut readers = Readers::default();
                let result = producer.iterators().try_for_each(|segment| {
                    let worker = &mut accumulators[random.below(n)];
                    let mut records = producer.iteratorForSegment(&mut readers, segment)?;
                    while records.hasNext()? {
                        worker.accumulate(records.next()?)?;
                    }
                    records.close()
                });
                let found = result.map(|()| combine(accumulators)).map_err(failed);
                assert_eq!(found, expected, "{n} accumulators");
            }

            let mut builder = Builder::<A, R>::generatingAccumulatorsBy(generate.clone());
            builder.combiningResultsBy(merge.clone()).unwrap();
            builder.withInput([&case.path]).unwrap();
            builder.multithreadingBy(n as i32).unwrap();
            if let Some((list, _)) = &case.regions {
                builder.limitingProcessedRegionsTo(list).unwrap();
            }
            let found = builder.build().unwrap().process();
            let found = found.map(&show).map_err(|error| {
                assert_eq!(exceptions::class_of(&*error), Some(MULTI_EXCEPTION));
                child_message(&*error)
            });
            assert_eq!(found, expected, "{n} threads");
            expected
        })
    }

    #[test]
    fn any_worker_can_take_any_segment() {
        let folder = std::env::temp_dir().join(format!("chunks-{}", std::process::id()));
        std::fs::create_dir(&folder).unwrap();
        let mut random = Random(1);
        let known = folder.join("known.vcf");
        let sites = "c0\t3\t.\tA\tG\t.\t.\t.\nc1\t2\t.\tA\tG\t.\t.\t.\nc3\t2\t.\tA\tAG\t.\t.\t.\n";
        std::fs::write(&known, header(&[]) + sites).unwrap();
        let known = DbSnpBitSetUtil::createSnpAndIndelBitSets(Some(&known), None).unwrap();
        let known = Arc::new(known);
        let (mut failures, mut orders, mut violations, mut without) = (0, 0, 0, 0);
        for round in 0..3 {
            let samples: Vec<_> = (0..SAMPLES)
                .map(|i| format!("{}{i}", random.pick(&["x", "NA", "HG00", "b_"])))
                .collect();
            let failing = round % 3 == 2;
            let mut case = |name: &str, samples: &[String], calm: bool| {
                let plain = folder.join(format!("{round}.{name}.plain.vcf"));
                let path = folder.join(format!("{round}.{name}.vcf"));
                let records = random.records(samples.len(), failing, calm);
                std::fs::write(&plain, header(samples) + &records).unwrap();
                let [from, to] = [&plain, &path].map(|path| path.to_str().unwrap());
                VcfFormatConverter::new().doWork(from, to, false).unwrap();
                let regions = (round % 2 == 1).then(|| {
                    let regions = [
                        ("c0", 3, 99_999_999),
                        ("c0", 100_000_002, 200_000_000),
                        ("c2", 100_000_000, 100_000_001),
                        ("c3", 1, 1),
                    ];
                    let mut text = "@HD\tVN:1.6\n".to_owned();
                    for (i, length) in CONTIGS.iter().enumerate() {
                        writeln!(text, "@SQ\tSN:c{i}\tLN:{length}").unwrap();
                    }
                    for (contig, start, stop) in regions {
                        writeln!(text, "{contig}\t{start}\t{stop}\t+\ta").unwrap();
                    }
                    let list = folder.join("a.interval_list");
                    std::fs::write(&list, text).unwrap();
                    let list = IntervalList::fromPath(list).unwrap();
                    (list, regions.map(|(c, a, b)| (c.to_owned(), a, b)).to_vec())
                });
                let mut reader = VCFFileReader::withRequirement(&path, false).unwrap();
                let header = reader.getFileHeader().clone();
                reader.close().unwrap();
                Case {
                    path,
                    regions,
                    header,
                }
            };
            let all = case("all", &samples, false);
            let one = case("one", &samples[..1], round == 1);
            let different = |results: &[Result<String, String>]| {
                results
                    .iter()
                    .filter(|&result| *result != results[0])
                    .count()
            };

            let (header, sites) = (all.header.clone(), Arc::clone(&known));
            let generate = move || {
                let mut accumulator = CallingMetricAccumulator::new(Arc::clone(&sites));
                accumulator.setup(&header)?;
                Ok(accumulator)
            };
            let show = |result: CallingResult| format!("{result:?}");
            let found = check(&all, &mut random, generate, CallingResult::merge, show);
            failures += usize::from(found[0].is_err());
            orders += different(&found);

            let (header, sites) = (one.header.clone(), Arc::clone(&known));
            let generate = move || {
                let mut accumulator = GvcfMetricAccumulator::new(Arc::clone(&sites));
                accumulator.setup(&header)?;
                Ok(accumulator)
            };
            let found = check(&one, &mut random, generate, CallingResult::merge, show);
            without += usize::from(found[0].as_ref().is_ok_and(|text| text.ends_with("[] }")));

            let (header, sites) = (all.header.clone(), Arc::clone(&known));
            let generate = move || {
                let mut accumulator = ArraysCallingMetricAccumulator::new(Arc::clone(&sites));
                accumulator.setup(&header)?;
                Ok(accumulator)
            };
            let merge = |parts| ArraysCallingResult::merge(parts, 0.9);
            let show = |result: ArraysCallingResult| format!("{result:?}");
            let found = check(&all, &mut random, generate, merge, show);
            orders += different(&found);

            let trios: Vec<_> = (0..SAMPLES)
                .map(|i| MendelianViolationMetrics {
                    FAMILY_ID: Some(format!("family{}", i % 5)),
                    MOTHER: Some(samples[i].clone()),
                    FATHER: Some(samples[(i + 1) % SAMPLES].clone()),
                    OFFSPRING: Some(samples[(i + 5) % SAMPLES].clone()),
                    OFFSPRING_SEX: Some([Sex::Male, Sex::Female][i % 2]),
                    ..MendelianViolationMetrics::default()
                })
                .collect();
            let generate = move || {
                let logger = progress_logger("chunks", 10_000, "Processed", "records");
                let logger = Arc::new(SharedProgress::new(logger));
                let [skip, male, female] = [&[][..], &["c1"], &["c2"]]
                    .map(|names: &[&str]| names.iter().map(ToString::to_string).collect());
                let trios = trios.clone();
                Ok(MendelianViolationDetector::new(
                    skip,
                    male,
                    female,
                    0.1,
                    10,
                    10,
                    trios,
                    Vec::new(),
                    logger,
                ))
            };
            let show = |mut result: DetectorResult| {
                let mut text = format!("{:?}", result.metrics());
                for family in 0..5 {
                    // The command keeps the first record of a place.
                    let mut records = result.violations().get(&format!("family{family}")).clone();
                    records.sort_by_key(|r| (r.getContig().to_owned(), r.getStart()));
                    for record in records {
                        write!(text, "\n{}", record.toStringDecodeGenotypes().unwrap()).unwrap();
                    }
                }
                text
            };
            let found = check(&all, &mut random, generate, DetectorResult::merge, show);
            orders += different(&found);
            violations += found[0].as_ref().map_or(0, |text| text.lines().count() - 1);
        }
        std::fs::remove_dir_all(&folder).unwrap();
        // The numbers of threads give different orders, one file has a record that fails, and one
        // has no variant.
        assert!(failures > 0 && orders > 5 && violations > 5 && without > 0);
    }
}
