//! SortedBasecallsConverter from Picard 3.5.0.
#![allow(non_snake_case)]
use super::{
    barcode_extractor::{BarcodeExtractor, MetricMap, MetricRef},
    basecalls_converter::{
        BasecallsConverter, SharedPool, SharedWriter, TileProcessor as TileProcessing, WriterMap,
    },
    parser::{
        read_structure::ReadStructure,
        readers::{
            bcl_quality_evaluation_strategy::BclQualityEvaluationStrategy as Strategy,
            cbcl_reader::CbclFailure,
        },
    },
};
use crate::picard::util::{
    thread_pool_executor_util::ThreadPoolExecutorUtil,
    thread_pool_executor_with_exceptions::{ThreadPoolExecutorWithExceptions as Executor, Thrown},
};
use ruhtsjdk::htsjdk::{
    io::WriterError,
    samtools::util::{SortingCollection, SortingCollectionCodec, SortingError},
};
use rupicard_jdk::java::lang::throwable::{JResult, JavaException};
use rupicard_jdk::java::util::comparator_tree::ComparatorTree;
use std::{
    cell::RefCell,
    collections::BTreeMap,
    io::{self, Read, Write},
    ops::{Deref, DerefMut},
    path::{Path, PathBuf},
    rc::Rc,
    sync::Arc,
    time::Duration,
};
fn error(class: &'static str, message: impl Into<String>) -> JavaException {
    JavaException {
        class,
        message: Some(message.into().into()),
    }
}
fn npe(msg: &str) -> JavaException {
    error("java.lang.NullPointerException", msg)
}
fn write_error(e: WriterError) -> JavaException {
    JavaException {
        class: e.className(),
        message: e.getMessage().map(Into::into),
    }
}
fn sort_error(e: SortingError) -> JavaException {
    JavaException {
        class: e.className(),
        message: e.getMessage().map(Into::into),
    }
}
fn provider_error(e: CbclFailure) -> JavaException {
    match e {
        CbclFailure::Java(q) => q,
        CbclFailure::Unsupported(q) => {
            error("java.lang.UnsupportedOperationException", q.to_string())
        }
    }
}
pub type OutputComparator<O> = Rc<dyn Fn(&O, &O) -> i32>;
// SortingCollectionCodec includes Clone, so a direct trait object cannot
// represent a Java Codec reference. Each clone must create a fresh codec,
// not alias a stream held by a different run of the external merge.
trait DynCodec<O> {
    fn duplicate(&self) -> Box<dyn DynCodec<O>>;
    fn output(&mut self, s: &mut dyn Write) -> io::Result<()>;
    fn input(&mut self, s: &mut dyn Read) -> io::Result<()>;
    fn put(&mut self, o: &O, s: &mut dyn Write) -> io::Result<()>;
    fn take(&mut self, s: &mut dyn Read) -> io::Result<Option<O>>;
}
impl<O, C: SortingCollectionCodec<O> + 'static> DynCodec<O> for C {
    fn duplicate(&self) -> Box<dyn DynCodec<O>> {
        Box::new(self.clone())
    }
    fn output(&mut self, s: &mut dyn Write) -> io::Result<()> {
        self.setOutputStream(s)
    }
    fn input(&mut self, s: &mut dyn Read) -> io::Result<()> {
        self.setInputStream(s)
    }
    fn put(&mut self, o: &O, s: &mut dyn Write) -> io::Result<()> {
        self.encode(o, s)
    }
    fn take(&mut self, s: &mut dyn Read) -> io::Result<Option<O>> {
        self.decode(s)
    }
}
pub struct CodecPrototype<O>(Box<dyn DynCodec<O>>);
impl<O> CodecPrototype<O> {
    pub fn new<C: SortingCollectionCodec<O> + 'static>(c: C) -> Self {
        Self(Box::new(c))
    }
}
impl<O> Clone for CodecPrototype<O> {
    fn clone(&self) -> Self {
        Self(self.0.as_ref().duplicate())
    }
}
impl<O> SortingCollectionCodec<O> for CodecPrototype<O> {
    fn setOutputStream(&mut self, s: &mut dyn Write) -> io::Result<()> {
        self.0.as_mut().output(s)
    }
    fn setInputStream(&mut self, s: &mut dyn Read) -> io::Result<()> {
        self.0.as_mut().input(s)
    }
    fn encode(&mut self, v: &O, s: &mut dyn Write) -> io::Result<()> {
        self.0.as_mut().put(v, s)
    }
    fn decode(&mut self, s: &mut dyn Read) -> io::Result<Option<O>> {
        self.0.as_mut().take(s)
    }
}
type Compare<O> = Box<dyn Fn(&O, &O) -> i32>;
type Records<O> = SortingCollection<O, CodecPrototype<O>, Compare<O>>;

type SortKey<O> = fn(&O, &mut Vec<u8>) -> bool;

pub struct SortedBasecallsConverter<O> {
    pub(super) sort_key: Option<SortKey<O>>,
    pub base: BasecallsConverter<O>,
    outputRecordComparator: Option<OutputComparator<O>>,
    codecPrototype: Option<CodecPrototype<O>>,
    outputRecordClass: Option<&'static str>,
    maxReadsInRamPerTile: i32,
    tmpDirs: Option<Rc<RefCell<Vec<PathBuf>>>>,
    completedWork: BTreeMap<i32, Vec<SortedRecordToWriterPump<O>>>,
    tileReadExecutor: Executor,
    numThreads: i32,
}
impl<O> Deref for SortedBasecallsConverter<O> {
    type Target = BasecallsConverter<O>;
    fn deref(&self) -> &Self::Target {
        &self.base
    }
}
impl<O> DerefMut for SortedBasecallsConverter<O> {
    fn deref_mut(&mut self) -> &mut Self::Target {
        &mut self.base
    }
}
impl<O: Clone + 'static> SortedBasecallsConverter<O> {
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        basecallsDir: Option<&Path>,
        barcodesDir: Option<&Path>,
        lanes: Option<&[i32]>,
        readStructure: Option<&ReadStructure>,
        barcodeRecordWriterMap: Option<WriterMap<O>>,
        demultiplex: bool,
        maxReadsInRamPerTile: i32,
        tmpDirs: Option<Vec<PathBuf>>,
        numThreads: i32,
        firstTile: Option<i32>,
        tileLimit: Option<i32>,
        outputRecordComparator: Option<OutputComparator<O>>,
        codecPrototype: Option<CodecPrototype<O>>,
        outputRecordClass: Option<&'static str>,
        strategy: Option<Arc<Strategy>>,
        ignoreUnexpectedBarcodes: bool,
        applyEamssFiltering: bool,
        includeNonPfReads: bool,
        writerPool: Option<SharedPool>,
        barcodeExtractor: Option<Rc<BarcodeExtractor>>,
    ) -> JResult<Self> {
        let base = BasecallsConverter::new(
            basecallsDir,
            barcodesDir,
            lanes,
            readStructure,
            barcodeRecordWriterMap,
            demultiplex,
            firstTile,
            tileLimit,
            strategy,
            ignoreUnexpectedBarcodes,
            applyEamssFiltering,
            includeNonPfReads,
            writerPool,
            barcodeExtractor,
        )?;
        Ok(Self {
            base,
            sort_key: None,
            outputRecordComparator,
            codecPrototype,
            outputRecordClass,
            maxReadsInRamPerTile,
            tmpDirs: tmpDirs.map(|dirs| Rc::new(RefCell::new(dirs))),
            completedWork: BTreeMap::new(),
            tileReadExecutor: Executor::new(numThreads)?,
            numThreads,
        })
    }
    pub(super) fn with_shared_tmp_dirs(mut self, dirs: Rc<RefCell<Vec<PathBuf>>>) -> Self {
        self.tmpDirs = Some(dirs);
        self
    }

    pub fn awaitTileProcessingCompletion(&mut self) -> JResult<()> {
        self.tileReadExecutor.shutdown();
        self.awaitExecutor("Tile Read Executor", Some(&self.tileReadExecutor))?;
        for n in self.base.tiles.clone() {
            let pool = Executor::new(self.numThreads)?;
            let tasks=self.completedWork.get_mut(&n).ok_or_else(||npe(r#"Cannot invoke "java.util.List.forEach(java.util.function.Consumer)" because the return value of "java.util.Map.get(Object)" is null"#))?;
            for t in tasks {
                if let Err(e) = t.run(self.outputRecordComparator.as_ref()) {
                    completed_with_error(&pool, e);
                }
            }
            self.awaitExecutor(&format!("Tile {n} Writer Executor"), Some(&pool))?;
        }
        self.base.closeWriters().map_err(write_error)
    }
    fn awaitExecutor(&self, name: &str, executor: Option<&Executor>) -> JResult<()> {
        if let Some(pool) = executor {
            pool.shutdown();
            ThreadPoolExecutorUtil::awaitThreadPoolTermination(
                Some(name),
                Some(pool),
                Some(Duration::from_secs(300)),
            )?;
            if pool.hasError() {
                self.base
                    .interruptAndShutdownExecutors(Some(&[Some(pool)]))?;
            }
            pool.cleanUp();
        }
        Ok(())
    }
}
impl<O: Clone + 'static> TileProcessing for SortedBasecallsConverter<O> {
    fn processTilesAndWritePerSampleOutputs(
        &mut self,
        barcodes: Option<&[Option<String>]>,
    ) -> JResult<()> {
        // The shared writers, providers and converter are Rc/RefCell handles. Keep
        // their callbacks on the owner thread and retain Java's separate read
        // and write barriers, including delayed exception propagation.
        // Java shares the common pool across all tiles and destinations.
        // Snapshot its size once per conversion. Recheck affinity on the next
        // invocation, independently of the requested number of tile workers.
        let cpus = std::thread::available_parallelism().map_or(1, usize::from);
        let parallelism = cpus.saturating_sub(1).max(1);
        for n in self.base.tiles.clone() {
            let p = TileProcessor::new(self, n, barcodes, parallelism)?;
            if self.tileReadExecutor.isShutdown() {
                return Err(error(
                    "java.util.concurrent.RejectedExecutionException",
                    "Task rejected from terminated tile read executor",
                ));
            }
            if let Err(e) = p.run(self) {
                completed_with_error(&self.tileReadExecutor, e);
            }
        }
        self.awaitTileProcessingCompletion()
    }
}

struct SortedRecordToWriterPump<O> {
    writer: Option<SharedWriter<O>>,
    recordCollection: Records<O>,
}
impl<O: Clone> SortedRecordToWriterPump<O> {
    fn new(writer: Option<SharedWriter<O>>, recordCollection: Records<O>) -> Self {
        Self {
            writer,
            recordCollection,
        }
    }
    fn write(writer: &Option<SharedWriter<O>>, record: O) -> JResult<()> {
        let w = writer.as_ref().ok_or_else(|| {
            npe(r#"Cannot invoke "htsjdk.io.Writer.write(Object)" because "this.writer" is null"#)
        })?;
        w.borrow_mut().write(record).map_err(write_error)
    }

    // HTSJDK merges peekable run iterators in a TreeSet. In particular,
    // advancing the selected run and reinserting its head happens before the
    // writer is called. Callbacks can observe this even if the first write fails.
    fn write_spilled(&mut self, cmp: Option<&OutputComparator<O>>) -> JResult<bool> {
        let runs = self
            .recordCollection
            .spill_run_iterators()
            .map_err(sort_error)?;
        if runs.len() == 0 {
            return Ok(false);
        }
        let cmp = cmp.ok_or_else(|| npe("outputRecordComparator"))?;
        let compare = |a: &(usize, O), b: &(usize, O)| {
            let order = cmp(&a.1, &b.1);
            if order == 0 {
                a.0.cmp(&b.0) as i32
            } else {
                order
            }
        };
        let mut queue = ComparatorTree::new();
        let mut streams = Vec::with_capacity(runs.len());
        for (id, run) in runs.enumerate() {
            let mut stream = run.map_err(sort_error)?;
            if let Some(record) = stream.next() {
                queue.insert((id, record.map_err(sort_error)?), compare);
            }
            streams.push(stream);
        }
        while let Some((id, record)) = queue.poll_first() {
            if let Some(next) = streams[id].next() {
                queue.insert((id, next.map_err(sort_error)?), compare);
            }
            Self::write(&self.writer, record)?;
        }
        Ok(true)
    }

    fn run(&mut self, cmp: Option<&OutputComparator<O>>) -> JResult<()> {
        if !self.write_spilled(cmp)? {
            for record in self.recordCollection.iterator().map_err(sort_error)? {
                Self::write(&self.writer, record.map_err(sort_error)?)?;
            }
        }
        self.recordCollection.cleanup();
        Ok(())
    }
}

// The executor calls afterExecute once for Future.get(), then again for
// the exception raised by that callback. The second exception is visible
// through the outer converter's interruptAndShutdownExecutors.
fn completed_with_error(pool: &Executor, e: JavaException) {
    if let Err(wrapper) = pool.afterExecute(None, Some(Thrown::from_java(e))) {
        let _ = pool.afterExecute(None, Some(wrapper));
    }
}
struct TileProcessor<O> {
    tileNum: i32,
    positions: std::collections::HashMap<Option<String>, usize>,
    barcodeToRecordCollection: Vec<(Option<String>, Records<O>)>,
    metrics: Option<MetricMap>,
    noMatch: Option<MetricRef>,
    ignoreUnexpectedBarcodes: bool,
}
impl<O: Clone + 'static> TileProcessor<O> {
    fn new(
        owner: &SortedBasecallsConverter<O>,
        tileNum: i32,
        barcodes: Option<&[Option<String>]>,
        parallelism: usize,
    ) -> JResult<Self> {
        let keys = barcodes.ok_or_else(|| {
            npe(r#"Cannot invoke "java.util.Set.size()" because "barcodes" is null"#)
        })?;
        let (metrics, noMatch) = if let Some(ex) = &owner.barcodeExtractor {
            let mut m = MetricMap::new();
            for (k, v) in ex.getMetrics().borrow().entrySet() {
                let value=v.ok_or_else(||npe(r#"Cannot invoke "picard.illumina.BarcodeMetric.copy()" because the return value of "java.util.Map.get(Object)" is null"#))?;
                m.put(k, Some(Rc::new(RefCell::new(value.borrow().copy()))));
            }
            (
                Some(m),
                Some(Rc::new(RefCell::new(ex.getNoMatchMetric().borrow().copy()))),
            )
        } else {
            (None, None)
        };
        let mut collections = Vec::with_capacity(keys.len());
        for key in keys {
            let records = Self::createSortingCollection(owner, parallelism)?;
            collections.push((key.clone(), records));
        }
        let positions = keys
            .iter()
            .cloned()
            .enumerate()
            .map(|(i, key)| (key, i))
            .collect();
        Ok(Self {
            tileNum,
            positions,
            barcodeToRecordCollection: collections,
            metrics,
            noMatch,
            ignoreUnexpectedBarcodes: owner.ignoreUnexpectedBarcodes,
        })
    }
    fn run(mut self, owner: &mut SortedBasecallsConverter<O>) -> JResult<()> {
        let tile = Some(self.tileNum);
        for factory in &owner.base.laneFactories {
            if !factory.getAvailableTiles().contains(&tile) {
                continue;
            }
            let mut provider = factory
                .makeDataProviderForTile(&tile)
                .map_err(provider_error)?;
            while provider.hasNext().map_err(provider_error)? {
                let mut c=provider.next().map_err(provider_error)?.ok_or_else(||npe(r#"Cannot invoke "picard.illumina.parser.ClusterData.isPf()" because "cluster" is null"#))?;
                if owner.base.includeNonPfReads||c.is_pf().ok_or_else(||npe(r#"Cannot invoke "java.lang.Boolean.booleanValue()" because the return value of "picard.illumina.parser.ClusterData.isPf()" is null"#))?{
 let barcode=owner.base.maybeDemultiplex(Some(&mut c),self.metrics.as_ref(),self.noMatch.as_ref(),Some(factory.getOutputReadStructure()))?;
 let out=owner.base.converter.as_ref().ok_or_else(||npe(r#"Cannot invoke "picard.illumina.BasecallsConverter$ClusterDataConverter.convertClusterToOutputRecord(picard.illumina.parser.ClusterData)" because "this.this$0.converter" is null"#))?.borrow_mut().convertClusterToOutputRecord(&mut c)?;
 self.addRecord(barcode,out)?;
 }
            }
            provider.close()?;
        }
        let keys: Vec<_> = self
            .barcodeToRecordCollection
            .iter()
            .map(|(k, _)| {
                k.as_deref()
                    .map(rupicard_jdk::java::lang::j_str::JStr::from)
            })
            .collect();
        let refs: Vec<_> = keys.iter().map(Option::as_ref).collect();
        let order = crate::picard::util::graph_utils::map_order_with_capacity(&refs, keys.len());
        let mut entries: Vec<_> = self
            .barcodeToRecordCollection
            .into_iter()
            .map(Some)
            .collect();
        let mut list = Vec::with_capacity(entries.len());
        for i in order {
            let (barcode, mut records) = entries[i].take().expect("each map slot visited once");
            records.doneAdding().map_err(sort_error)?;
            let map = owner
                .base
                .barcodeRecordWriterMap
                .as_ref()
                .ok_or_else(|| npe("barcodeRecordWriterMap"))?;
            let writer = map
                .borrow()
                .iter()
                .find(|(k, _)| k == &barcode)
                .and_then(|(_, v)| v.clone());
            list.push(SortedRecordToWriterPump::new(writer, records));
        }
        owner.completedWork.insert(self.tileNum, list);
        owner
            .base
            .updateMetrics(self.metrics.as_ref(), self.noMatch.as_ref())
    }
    fn addRecord(&mut self, barcode: Option<String>, record: O) -> JResult<()> {
        if let Some(&idx) = self.positions.get(&barcode) {
            self.barcodeToRecordCollection[idx]
                .1
                .add(record)
                .map_err(sort_error)?;
        } else if !self.ignoreUnexpectedBarcodes {
            return Err(error(
                "picard.PicardException",
                format!(
                    "Read records with barcode {}, but this barcode was not expected.  (Is it referenced in the parameters file?)",
                    barcode.as_deref().unwrap_or("null")
                ),
            ));
        }
        Ok(())
    }
    fn createSortingCollection(
        owner: &SortedBasecallsConverter<O>,
        parallelism: usize,
    ) -> JResult<Records<O>> {
        let count=owner.base.barcodeRecordWriterMap.as_ref().ok_or_else(||npe(r#"Cannot invoke "java.util.Map.size()" because "this.this$0.barcodeRecordWriterMap" is null"#))?.borrow().len()as i32;
        if count == 0 {
            return Err(error("java.lang.ArithmeticException", "/ by zero"));
        }
        let cap = (owner.maxReadsInRamPerTile / count).max(1);
        let codec=owner.codecPrototype.clone().ok_or_else(||npe(r#"Cannot invoke "htsjdk.samtools.util.SortingCollection$Codec.clone()" because "this.this$0.codecPrototype" is null"#))?;
        let dirs = owner.tmpDirs.as_deref().ok_or_else(|| {
            npe(r#"Cannot invoke "java.util.Collection.stream()" because "files" is null"#)
        })?;
        let dirs = dirs.try_borrow().map_err(|_| JavaException {
            class: "java.util.ConcurrentModificationException",
            message: None,
        })?;
        if owner.outputRecordClass.is_none() {
            return Err(JavaException {
                class: "java.lang.NullPointerException",
                message: None,
            });
        }
        let cmp = owner
            .outputRecordComparator
            .clone()
            .ok_or_else(|| npe("outputRecordComparator"))?;
        SortingCollection::newInstanceFromPaths(
            codec,
            Box::new(move |a: &O, b: &O| cmp(a, b)) as Compare<O>,
            cap,
            dirs.iter(),
        )
        .map(|run| {
            let run = run.withJava17RunSortForParallelism(parallelism);
            match owner.sort_key {
                Some(key) => run.withJava17SortKey(key),
                None => run,
            }
        })
        .map_err(sort_error)
    }
}
