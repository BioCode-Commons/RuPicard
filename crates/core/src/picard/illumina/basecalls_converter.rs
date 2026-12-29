//! Port of picard/illumina/BasecallsConverter.java.
#![allow(non_snake_case)]

use super::{
    barcode_extractor::{BarcodeExtractor, WorkerLookup, WorkerMetrics, locked},
    parser::{
        cluster_data::ClusterData,
        illumina_data_provider_factory::IlluminaDataProviderFactory as Factory,
        illumina_data_type::IlluminaDataType as Data, parameterized_file_util::Pattern,
        read_structure::ReadStructure,
        readers::bcl_quality_evaluation_strategy::BclQualityEvaluationStrategy as Strategy,
    },
};
use crate::helpers::exceptions::{error, null};
use crate::helpers::h_tile::{TILE_NUMBER_COMPARATOR, get_tiled_files};
use crate::picard::cmdline::command_line_program::OutputFiles;
use crate::picard::util::thread_pool_executor_with_exceptions::ThreadPoolExecutorWithExceptions as Executor;
use ruhtsjdk::htsjdk::io::{Writer, WriterError};
use rupicard_jdk::java::lang::{
    j_str::JStr,
    throwable::{JResult, JavaException, ThrowableRef},
};
use std::{
    cell::Cell,
    collections::{BTreeSet, HashMap},
    fs::File,
    io::{self, BufWriter, Write},
    ops::Deref,
    panic::{AssertUnwindSafe, catch_unwind},
    path::{Path, PathBuf},
    sync::{
        Arc, Condvar, LazyLock, Mutex, MutexGuard, OnceLock, PoisonError,
        atomic::{AtomicBool, AtomicU8, Ordering},
        mpsc,
    },
    thread::JoinHandle,
};

const REQUEST_ORDER: [Data; 5] = [
    Data::BaseCalls,
    Data::QualityScores,
    Data::Position,
    Data::PF,
    Data::Barcodes,
];
const _: () = assert!(Data::VALUES.len() == REQUEST_ORDER.len() && Data::VALUES.len() <= 8);

fn bit(data: Data) -> u8 {
    1 << data.ordinal()
}

/// The content of a set at one moment. A borrowed one does not change under its caller. There are
/// at most 32, and each use of a saved handle takes the one that is valid then.
struct TypeView {
    sorted: BTreeSet<Data>,
    requested: Vec<Option<Data>>,
}
static VIEWS: [OnceLock<TypeView>; 1 << Data::VALUES.len()] =
    [const { OnceLock::new() }; 1 << Data::VALUES.len()];

/// A set of Java: a clone is the same set, and a change through one of them shows in the others.
/// CheckIlluminaDirectory puts the default of [`BasecallsConverter`] in the place of an empty one, so
/// that a later change of its field changes the default for the whole process.
#[derive(Debug, Clone, Default)]
pub struct DirectoryDataTypes(Arc<AtomicU8>);

impl DirectoryDataTypes {
    fn view(&self) -> &'static TypeView {
        let mask = self.0.load(Ordering::SeqCst);
        VIEWS[usize::from(mask)].get_or_init(|| {
            let sorted: BTreeSet<_> = REQUEST_ORDER
                .into_iter()
                .filter(|&d| mask & bit(d) != 0)
                .collect();
            let requested = REQUEST_ORDER
                .into_iter()
                .filter(|d| sorted.contains(d))
                .map(Some)
                .collect();
            TypeView { sorted, requested }
        })
    }
    pub fn insert(&self, value: Data) -> bool {
        let mask = bit(value);
        self.0.fetch_or(mask, Ordering::SeqCst) & mask == 0
    }
    pub fn remove(&self, value: &Data) -> bool {
        let mask = bit(*value);
        self.0.fetch_and(!mask, Ordering::SeqCst) & mask != 0
    }
    pub fn clear(&self) {
        self.0.store(0, Ordering::SeqCst);
    }
}
impl Deref for DirectoryDataTypes {
    type Target = BTreeSet<Data>;
    fn deref(&self) -> &Self::Target {
        &self.view().sorted
    }
}
impl FromIterator<Data> for DirectoryDataTypes {
    fn from_iter<I: IntoIterator<Item = Data>>(values: I) -> Self {
        let mask = values.into_iter().fold(0, |mask, d| mask | bit(d));
        Self(Arc::new(AtomicU8::new(mask)))
    }
}
impl From<BTreeSet<Data>> for DirectoryDataTypes {
    fn from(values: BTreeSet<Data>) -> Self {
        values.into_iter().collect()
    }
}
impl Extend<Data> for DirectoryDataTypes {
    fn extend<I: IntoIterator<Item = Data>>(&mut self, values: I) {
        for d in values {
            self.insert(d);
        }
    }
}

/// A static set of [`BasecallsConverter`]. The slice has its content at this moment.
#[derive(Debug, Clone, Copy)]
pub struct DefaultDataTypes(&'static LazyLock<DirectoryDataTypes>);

static WITH_BARCODE: LazyLock<DirectoryDataTypes> =
    LazyLock::new(|| REQUEST_ORDER.into_iter().collect());
static WITHOUT_BARCODE: LazyLock<DirectoryDataTypes> = LazyLock::new(|| {
    REQUEST_ORDER
        .into_iter()
        .filter(|d| *d != Data::Barcodes)
        .collect()
});
pub static DATA_TYPES_WITH_BARCODE: DefaultDataTypes = DefaultDataTypes(&WITH_BARCODE);
pub static DATA_TYPES_WITHOUT_BARCODE: DefaultDataTypes = DefaultDataTypes(&WITHOUT_BARCODE);

impl DefaultDataTypes {
    pub fn insert(self, value: Data) -> bool {
        self.0.insert(value)
    }
    pub fn remove(self, value: &Data) -> bool {
        self.0.remove(value)
    }
    pub fn clear(self) {
        self.0.clear();
    }
}
impl From<DefaultDataTypes> for DirectoryDataTypes {
    fn from(value: DefaultDataTypes) -> Self {
        DirectoryDataTypes::clone(value.0)
    }
}
impl Deref for DefaultDataTypes {
    type Target = [Option<Data>];
    fn deref(&self) -> &Self::Target {
        &self.0.view().requested
    }
}
impl IntoIterator for DefaultDataTypes {
    type Item = Option<Data>;
    type IntoIter = std::iter::Copied<std::slice::Iter<'static, Self::Item>>;
    fn into_iter(self) -> Self::IntoIter {
        self.0.view().requested.iter().copied()
    }
}

pub use crate::helpers::exceptions::Outcome;

pub trait TileProcessor {
    /// Picard also passes the barcodes. They are the keys of the writer map.
    fn processTilesAndWritePerSampleOutputs(&mut self) -> Outcome;
}
pub trait ClusterDataConverter<O>: Send + Sync {
    /// All workers use the same converter. One that depends on the clusters
    /// before this one has to wait for its turn. If later clusters depend on this
    /// one, then `settle` tells first whether Picard would have come this far.
    fn convertClusterToOutputRecord(
        &self,
        cluster: ClusterData,
        turn: &Turn,
        settle: &mut dyn FnMut() -> Outcome,
    ) -> Outcome<O>;
    /// The task since which no conversion changes an earlier record any more.
    fn settled_by(&self) -> Option<usize> {
        Some(0)
    }
}
pub trait ConvertedClusterDataWriter<O>: Writer<O> {
    fn write(&mut self, rec: O) -> Result<(), WriterError> {
        Writer::write(self, rec)
    }
    fn close(&mut self) -> Result<(), WriterError> {
        Writer::close(self)
    }
    fn files(&self) -> &[PathBuf];
    /// Write what other threads still compress, and return a failure that Picard
    /// would have noticed by now.
    fn settle(&mut self) -> Result<(), WriterError> {
        Ok(())
    }
    /// Whether the converter can still change a record that went to this writer, and
    /// the change would reach the file.
    fn can_change(&mut self) -> bool {
        false
    }
    /// Whether later records are written without these changes.
    fn freeze(&mut self, _frozen: bool) {}
    /// The lengths that the files have if the command fails now. It loses what
    /// is still in a buffer.
    fn lengths(&self) -> Vec<u64> {
        let length = |file: &PathBuf| file.metadata().map_or(0, |data| data.len());
        self.files().iter().map(length).collect()
    }
}
// Equivalence: EQP-FAILED-CONVERSIONS
/// Cut the files that are longer than they would be after a failure in Picard.
pub fn cut_files(files: &[PathBuf], lengths: &[u64]) {
    for (path, &length) in files.iter().zip(lengths) {
        if path
            .metadata()
            .is_ok_and(|data| data.is_file() && data.len() > length)
            && let Ok(file) = File::options().write(true).open(path)
        {
            let _ = file.set_len(length);
        }
    }
}

// Equivalence: EQP-CONVERSION-TURNS
/// The order in which a single worker would convert the clusters. Tasks have
/// ascending numbers. Every task must exist before a later one waits.
#[derive(Default)]
pub struct ConversionOrder {
    finished: Mutex<Finished>,
    changed: Condvar,
}
#[derive(Default)]
struct Finished {
    /// All tasks below this number are finished.
    next: usize,
    later: BTreeSet<usize>,
}
impl ConversionOrder {
    fn lock(&self) -> MutexGuard<'_, Finished> {
        self.finished.lock().unwrap_or_else(PoisonError::into_inner)
    }
    // Equivalence: EQP-CONVERSION-TURNS
    /// Wait until all tasks before this one are finished, or until the order no longer
    /// matters. `announce` makes the waiting tasks test `settled` again.
    pub fn wait(&self, task: usize, settled: impl Fn() -> bool) {
        let mut finished = self.lock();
        while finished.next < task && !settled() {
            let changed = self.changed.wait(finished);
            finished = changed.unwrap_or_else(PoisonError::into_inner);
        }
    }
}

// Equivalence: EQP-CONVERSION-TURNS
/// The place of one task in the order. The task ends when this is dropped.
pub struct Turn {
    pub order: Arc<ConversionOrder>,
    pub task: usize,
    is_next: Cell<bool>,
}
impl Turn {
    pub fn new(order: &Arc<ConversionOrder>, task: usize) -> Self {
        Self {
            order: order.clone(),
            task,
            is_next: Cell::new(false),
        }
    }
    // Equivalence: EQP-CONVERSION-TURNS
    /// Whether all earlier tasks are finished.
    pub fn is_next(&self) -> bool {
        if !self.is_next.get() {
            self.is_next.set(self.order.lock().next == self.task);
        }
        self.is_next.get()
    }
    // Equivalence: EQP-CONVERSION-TURNS
    pub fn wait(&self, settled: impl Fn() -> bool) {
        self.order.wait(self.task, settled);
    }
    pub fn announce(&self) {
        let _finished = self.order.lock();
        self.order.changed.notify_all();
    }
}
impl Drop for Turn {
    // Equivalence: EQP-CONVERSION-TURNS
    fn drop(&mut self) {
        let mut finished = self.order.lock();
        finished.later.insert(self.task);
        while finished.later.first() == Some(&finished.next) {
            finished.later.pop_first();
            finished.next += 1;
        }
        self.order.changed.notify_all();
    }
}

pub type Output<O> = dyn ConvertedClusterDataWriter<O>;
type Open<O> = Box<dyn FnOnce() -> Result<Box<Output<O>>, WriterError> + Send>;
/// A writer that is not open yet, and the files that it will open.
pub struct OpenWriter<O> {
    files: Vec<PathBuf>,
    open: Open<O>,
}
impl<O> OpenWriter<O> {
    pub fn new(
        files: Vec<PathBuf>,
        open: impl FnOnce() -> Result<Box<Output<O>>, WriterError> + Send + 'static,
    ) -> Self {
        let open = Box::new(open);
        Self { files, open }
    }
}
type Action<O> = Box<dyn FnOnce(&mut Output<O>) + Send>;
enum Request<O> {
    Open(Open<O>, mpsc::SyncSender<Result<usize, WriterError>>),
    Run(usize, Action<O>),
    Stop,
}

// Equivalence: EQP-TILE-WRITERS, EQP-CLUSTER-MEMORY
/// The threads of the output files. Writers cannot change threads, so each one
/// is opened, used and closed on the same thread. Several writers share a
/// thread if there are more of them than threads.
///
/// Each thread has a queue without a limit. A request can hold all the clusters of a
/// tile for one writer. What limits the memory is that the unsorted converter waits
/// for the requests of a tile before it makes those of the next one. The sorted one
/// has all clusters in memory or in files by then, and should not have to wait: what
/// it allocates while the writers free millions of small pieces takes long.
///
/// Dropping this ends the threads after the work that is already queued. It
/// drops the writers without closing them, unless that was requested before.
///
/// Two writers can have the same file, if two barcodes have one name. They overwrite each other.
/// From then on each request ends before the next one starts, as with a single thread.
/// Otherwise the threads would decide which bytes remain.
pub struct WriterThreads<O> {
    limit: usize,
    threads: Vec<(mpsc::Sender<Request<O>>, JoinHandle<()>)>,
    opened: usize,
    files: OutputFiles,
    one_by_one: Arc<AtomicBool>,
}
impl<O> Drop for WriterThreads<O> {
    // Equivalence: EQP-TILE-WRITERS
    fn drop(&mut self) {
        for (requests, thread) in self.threads.drain(..) {
            let _ = requests.send(Request::Stop);
            let _ = thread.join();
        }
    }
}
impl<O: Send + 'static> WriterThreads<O> {
    pub fn new(limit: i32) -> Self {
        Self {
            limit: limit.max(1) as usize,
            threads: Vec::new(),
            opened: 0,
            files: OutputFiles::default(),
            one_by_one: Arc::default(),
        }
    }
    // Equivalence: EQP-TILE-WRITERS
    pub fn open(&mut self, writer: OpenWriter<O>) -> Result<WriterHandle<O>, WriterError> {
        let OpenWriter { files, open } = writer;
        files.iter().for_each(|file| self.files.add(file));
        if self.files.is_shared() {
            self.one_by_one.store(true, Ordering::Relaxed);
        }
        let i = self.opened % self.limit;
        if i == self.threads.len() {
            let (tx, rx) = mpsc::channel();
            let name = format!("Writer-{i}");
            let thread = std::thread::Builder::new().name(name);
            let thread = thread.spawn(move || Self::serve(&rx))?;
            self.threads.push((tx, thread));
        }
        let requests = self.threads[i].0.clone();
        let (reply, opened) = mpsc::sync_channel(1);
        requests
            .send(Request::Open(open, reply))
            .map_err(|_| Self::stopped())?;
        let id = opened.recv().map_err(|_| Self::stopped())??;
        self.opened += 1;
        Ok(WriterHandle {
            requests,
            id,
            one_by_one: self.one_by_one.clone(),
        })
    }
    fn stopped() -> WriterError {
        WriterError::new("java.lang.IllegalStateException", "The writer has stopped")
    }
    // Equivalence: EQP-TILE-WRITERS
    fn serve(requests: &mpsc::Receiver<Request<O>>) {
        let mut writers = Vec::new();
        for request in requests {
            match request {
                Request::Open(open, reply) => {
                    let id = writers.len();
                    let _ = reply.send(open().map(|writer| {
                        writers.push(writer);
                        id
                    }));
                }
                Request::Stop => return,
                Request::Run(id, action) => action(&mut *writers[id]),
            }
        }
    }
}

/// A writer that lives on one of the `WriterThreads`.
pub struct WriterHandle<O> {
    requests: mpsc::Sender<Request<O>>,
    id: usize,
    one_by_one: Arc<AtomicBool>,
}
impl<O> WriterHandle<O> {
    /// Queue some work behind the earlier work for this writer.
    pub fn submit(
        &self,
        action: impl FnOnce(&mut dyn Writer<O>) -> Outcome + Send + 'static,
    ) -> PendingWrite {
        self.submit_with(|output| action(output))
    }
    // Equivalence: EQP-TILE-WRITERS
    /// The same as `submit` for work that is not only writing.
    pub fn submit_with<T: Send + 'static>(
        &self,
        action: impl FnOnce(&mut Output<O>) -> Outcome<T> + Send + 'static,
    ) -> PendingWrite<T> {
        let (reply, result) = mpsc::sync_channel(1);
        let action = move |output: &mut Output<O>| {
            let result = catch_unwind(AssertUnwindSafe(|| action(output)));
            let _ = reply.send(result.unwrap_or_else(|_| {
                Err(error("java.lang.RuntimeException", "The writer panicked").into())
            }));
        };
        let _ = self.requests.send(Request::Run(self.id, Box::new(action)));
        let pending = PendingWrite(result);
        if self.one_by_one.load(Ordering::Relaxed) {
            return pending.ended();
        }
        pending
    }
}
pub struct PendingWrite<T = ()>(mpsc::Receiver<Outcome<T>>);
impl<T> PendingWrite<T> {
    // Equivalence: EQP-TILE-WRITERS
    /// Wait for the end, but leave the result to `wait`.
    fn ended(self) -> Self {
        let (reply, result) = mpsc::sync_channel(1);
        let _ = reply.send(self.wait());
        Self(result)
    }
    pub fn wait(self) -> Outcome<T> {
        self.0.recv().unwrap_or_else(|_| {
            Err(error("java.lang.IllegalStateException", "The writer has stopped").into())
        })
    }
}

/// The writers by barcode. The reads without one have the key None.
pub struct WriterMap<O> {
    writers: Vec<WriterHandle<O>>,
    named: HashMap<String, usize>,
    unnamed: Option<usize>,
}
impl<O> Default for WriterMap<O> {
    fn default() -> Self {
        Self {
            writers: Vec::new(),
            named: HashMap::new(),
            unnamed: None,
        }
    }
}
impl<O> WriterMap<O> {
    pub fn push(&mut self, key: Option<String>, writer: WriterHandle<O>) {
        let i = self.writers.len();
        match key {
            Some(key) => drop(self.named.insert(key, i)),
            None => self.unnamed = Some(i),
        }
        self.writers.push(writer);
    }
    pub fn position(&self, key: Option<&str>) -> Option<usize> {
        key.map_or(self.unnamed, |key| self.named.get(key).copied())
    }
    pub fn writer(&self, i: usize) -> &WriterHandle<O> {
        &self.writers[i]
    }
    pub fn len(&self) -> usize {
        self.writers.len()
    }
    /// Whether two of the writers have one file, so that each request ends before the next one.
    pub fn is_one_by_one(&self) -> bool {
        let mut writers = self.writers.iter();
        writers.any(|writer| writer.one_by_one.load(Ordering::Relaxed))
    }
    pub fn is_empty(&self) -> bool {
        self.writers.is_empty()
    }
    /// The barcodes in the order of the writers.
    pub fn keys(&self) -> Vec<Option<&str>> {
        let mut keys = vec![None; self.writers.len()];
        for (key, &i) in &self.named {
            keys[i] = Some(key.as_str());
        }
        keys
    }
}

/// What one worker needs to match barcodes while it converts.
pub struct InlineMatching {
    lookup: WorkerLookup,
    metrics: WorkerMetrics,
}
impl InlineMatching {
    pub fn new(extractor: &BarcodeExtractor) -> Self {
        Self {
            lookup: extractor.worker_lookup(),
            metrics: extractor.worker_metrics(),
        }
    }
}

pub type SharedConverter<O> = Arc<dyn ClusterDataConverter<O>>;

pub struct BasecallsConverter<O> {
    pub laneFactories: Vec<Factory>,
    pub demultiplex: bool,
    pub ignoreUnexpectedBarcodes: bool,
    pub barcodeRecordWriterMap: WriterMap<O>,
    pub includeNonPfReads: bool,
    /// Present if Picard has an `AsyncWriterPool`, which closes all writers.
    pub writerPool: Option<WriterThreads<O>>,
    /// The threads of the writers if Picard has no such pool.
    pub writerThreads: Option<WriterThreads<O>>,
    pub converter: Option<SharedConverter<O>>,
    pub tiles: Vec<i32>,
    pub barcodeExtractor: Option<Arc<BarcodeExtractor>>,
}

impl<O> BasecallsConverter<O> {
    // Equivalence: EQP-TILE-WRITERS
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        basecallsDir: Option<&Path>,
        barcodesDir: Option<&Path>,
        lanes: Option<&[i32]>,
        readStructure: Option<&ReadStructure>,
        barcodeRecordWriterMap: WriterMap<O>,
        demultiplex: bool,
        firstTile: Option<i32>,
        tileLimit: Option<i32>,
        strategy: Option<Arc<Strategy>>,
        ignoreUnexpectedBarcodes: bool,
        applyEamssFiltering: bool,
        includeNonPfReads: bool,
        writerPool: Option<WriterThreads<O>>,
        writerThreads: Option<WriterThreads<O>>,
        barcodeExtractor: Option<Arc<BarcodeExtractor>>,
    ) -> Outcome<Self> {
        let lanes =
            lanes.ok_or_else(|| null(r#"Cannot read the array length because "lanes" is null"#))?;
        let mut laneFactories = Vec::with_capacity(lanes.len());
        for &lane in lanes {
            let requested =
                Self::getDataTypesFromReadStructure(readStructure, demultiplex, barcodesDir)?;
            let mut factory = Factory::with_barcodes(
                basecallsDir,
                barcodesDir,
                lane,
                readStructure,
                strategy.clone(),
                Some(requested),
            )?;
            factory.setApplyEamssFiltering(applyEamssFiltering);
            laneFactories.push(factory);
        }
        let mut tiles = Vec::new();
        for f in &laneFactories {
            for t in f.getAvailableTiles() {
                tiles.push(t.ok_or_else(|| {
                    null("Cannot invoke \"java.lang.Integer.toString()\" because the tile is null")
                })?);
            }
        }
        tiles.sort_unstable_by(TILE_NUMBER_COMPARATOR);
        tiles.dedup();
        let mut result = Self {
            laneFactories,
            demultiplex,
            ignoreUnexpectedBarcodes,
            barcodeRecordWriterMap,
            includeNonPfReads,
            writerPool,
            writerThreads,
            converter: None,
            tiles,
            barcodeExtractor,
        };
        result.setTileLimits(firstTile, tileLimit)?;
        Ok(result)
    }
    // Equivalence: EQP-FAILED-CONVERSIONS
    /// Picard's pool closes all writers, also after a failure. Without a pool,
    /// Picard closes one after the other and stops at the first failure.
    pub fn closeWriters(&self) -> Outcome {
        let writers = &self.barcodeRecordWriterMap.writers;
        let close = |writer: &mut dyn Writer<O>| writer.close().map_err(thrown);
        if self.writerPool.is_none() {
            return writers.iter().try_for_each(|w| w.submit(close).wait());
        }
        let pending: Vec<_> = writers.iter().map(|w| w.submit(close)).collect();
        let results: Vec<_> = pending.into_iter().map(PendingWrite::wait).collect();
        results.into_iter().collect()
    }
    pub fn getTiledFiles(
        directory: Option<&Path>,
        pattern: Option<&Pattern>,
    ) -> JResult<Option<Vec<PathBuf>>> {
        get_tiled_files(directory, pattern)
    }
    pub fn getDataTypesFromReadStructure(
        structure: Option<&ReadStructure>,
        demultiplex: bool,
        barcodesDir: Option<&Path>,
    ) -> JResult<&'static DefaultDataTypes> {
        let r=structure.ok_or_else(||null(r#"Cannot invoke "picard.illumina.parser.ReadStructure.hasSampleBarcode()" because "readStructure" is null"#))?;
        Ok(
            if r.has_sample_barcode() && demultiplex && barcodesDir.is_some() {
                &DATA_TYPES_WITH_BARCODE
            } else {
                &DATA_TYPES_WITHOUT_BARCODE
            },
        )
    }
    pub fn getLaneFactories(&self) -> &[Factory] {
        &self.laneFactories
    }
    pub fn setConverter(&mut self, converter: Option<SharedConverter<O>>) {
        self.converter = converter;
    }
    pub fn setTileLimits(&mut self, firstTile: Option<i32>, tileLimit: Option<i32>) -> JResult<()> {
        if let Some(first) = firstTile {
            if let Some(pos) = self.tiles.iter().position(|&t| t == first) {
                self.tiles.drain(..pos);
            }
            let start = self.tiles.first().ok_or_else(|| {
                error(
                    "java.lang.IndexOutOfBoundsException",
                    "Index 0 out of bounds for length 0",
                )
            })?;
            if *start != first {
                return Err(error(
                    "picard.PicardException",
                    format!("firstTile={first}, but that tile was not found."),
                ));
            }
        }
        if let Some(limit) = tileLimit {
            let n = usize::try_from(limit).map_err(|_| {
                error(
                    "java.lang.IllegalArgumentException",
                    format!("fromIndex(0) > toIndex({limit})"),
                )
            })?;
            self.tiles.truncate(n);
        }
        Ok(())
    }
    /// Whether Picard converts this cluster.
    pub fn accepts(&self, cluster: &ClusterData) -> JResult<bool> {
        Ok(self.includeNonPfReads||cluster.is_pf().ok_or_else(||null(r#"Cannot invoke "java.lang.Boolean.booleanValue()" because the return value of "picard.illumina.parser.ClusterData.isPf()" is null"#))?)
    }
    // Equivalence: EQP-READ-VALUES
    pub fn maybeDemultiplex<'c>(
        &self,
        cluster: &'c mut ClusterData,
        inline: Option<&mut InlineMatching>,
        outputReadStructure: &ReadStructure,
    ) -> JResult<Option<&'c str>> {
        if !self.demultiplex {
            return Ok(None);
        }
        if let (Some(extractor), Some(worker)) = (&self.barcodeExtractor, inline) {
            let indices = outputReadStructure.sample_barcodes.get_indices();
            let mut reads = Vec::with_capacity(indices.len());
            let mut qualities = Vec::with_capacity(indices.len());
            for &i in &*indices {
                let read = cluster.get_read(i)?;
                reads.push(read.get_bases().unwrap_or_default());
                qualities.push(read.get_qualities().unwrap_or_default());
            }
            let hit =
                extractor.findBestBarcode(&mut worker.lookup, &reads, Some(&qualities), true)?;
            let pf=cluster.is_pf().ok_or_else(||null(r#"Cannot invoke "java.lang.Boolean.booleanValue()" because the return value of "picard.illumina.parser.ClusterData.isPf()" is null"#))?;
            BarcodeExtractor::updateMetrics(&hit, pf, &mut worker.metrics)?;
            cluster.set_matched_barcode(hit.isMatched().then(|| hit.getBarcode().to_owned()));
        }
        Ok(cluster.get_matched_barcode())
    }

    /// Picard's exception for a pool with a failed job. No job is left in it, see [`Executor`].
    pub fn interruptAndShutdownExecutors(&self, executor: &Executor) -> JavaException {
        let mut message = JStr::from(
            "Exceptions in tile processing. There were 0 tasks still running or queued and they have been cancelled. Errors: ",
        );
        if let Some(error) = executor.exception() {
            message.push_jstr(&error.toString());
        }
        error("picard.PicardException", message)
    }
    // Equivalence: EQP-WORKER-COUNTS
    /// Add the counts of one worker to the metrics of the extractor.
    pub fn updateMetrics(&self, inline: Option<&InlineMatching>) {
        let (Some(extractor), Some(worker)) = (&self.barcodeExtractor, inline) else {
            return;
        };
        let totals = extractor.getMetrics().values();
        for (total, count) in totals.iter().zip(&worker.metrics.barcodes) {
            locked(total).merge(count);
        }
        locked(extractor.getNoMatchMetric()).merge(&worker.metrics.no_match);
    }
}

/// A buffered output that loses its buffer when it is dropped, like the ones of
/// Java. The outputs of a failed command remain without the end.
pub struct BufferedOutput<W: Write>(Option<BufWriter<W>>);
impl<W: Write> BufferedOutput<W> {
    pub fn new(output: BufWriter<W>) -> Self {
        Self(Some(output))
    }
    fn output(&mut self) -> &mut BufWriter<W> {
        self.0.as_mut().expect("present until it is dropped")
    }
    pub fn get_mut(&mut self) -> &mut W {
        self.output().get_mut()
    }
    /// How many bytes fit in before the buffer is written.
    pub fn room(&mut self) -> usize {
        let output = self.output();
        output.capacity() - output.buffer().len()
    }
}
impl<W: Write> Write for BufferedOutput<W> {
    fn write(&mut self, bytes: &[u8]) -> io::Result<usize> {
        self.output().write(bytes)
    }
    fn flush(&mut self) -> io::Result<()> {
        self.output().flush()
    }
}
impl<W: Write> Drop for BufferedOutput<W> {
    fn drop(&mut self) {
        if let Some(output) = self.0.take() {
            drop(output.into_parts());
        }
    }
}

/// The number of writer threads for so many processors. Without sorting, the
/// writers run while another thread reads the next tile.
pub fn writer_threads(processors: i32, sort: bool) -> i32 {
    if sort { processors } else { processors - 1 }
}

/// The same exception with its causes.
pub fn thrown(e: WriterError) -> ThrowableRef {
    let message = e.getMessage().map(|text| Arc::new(text.into()));
    let cause = e.getCause().cloned().map(thrown);
    ThrowableRef::with_cause(e.className(), message, cause)
}
/// The way back.
pub fn writer_error(e: &ThrowableRef) -> WriterError {
    let message = e.getMessage().map(|text| text.to_string());
    match (message, e.getCause()) {
        (Some(text), Some(cause)) => WriterError::withCause(e.class(), text, writer_error(&cause)),
        (Some(text), None) => WriterError::new(e.class(), text),
        (None, _) => WriterError::withoutMessage(e.class()),
    }
}

#[cfg(test)]
pub(super) mod tests {
    use super::*;
    use std::sync::atomic::{AtomicBool, Ordering};

    type Values = Arc<Mutex<Vec<i32>>>;

    /// A converter without tiles. Its writers log the values and the closing.
    pub(crate) fn converter(
        writers: usize,
        threads: i32,
        pool: bool,
    ) -> (BasecallsConverter<i32>, Vec<Values>) {
        let logs: Vec<_> = (0..writers).map(|_| Values::default()).collect();
        let mut threads = WriterThreads::new(threads);
        let mut map = WriterMap::default();
        for (i, log) in logs.iter().enumerate() {
            let log = Arc::clone(log);
            let writer = threads.open(OpenWriter::new(Vec::new(), move || Ok(Box::new(Log(log)))));
            map.push(Some(i.to_string()), writer.unwrap());
        }
        let (pool, threads) = if pool {
            (Some(threads), None)
        } else {
            (None, Some(threads))
        };
        let base = BasecallsConverter {
            laneFactories: Vec::new(),
            demultiplex: true,
            ignoreUnexpectedBarcodes: false,
            barcodeRecordWriterMap: map,
            includeNonPfReads: true,
            writerPool: pool,
            writerThreads: threads,
            converter: None,
            tiles: Vec::new(),
            barcodeExtractor: None,
        };
        (base, logs)
    }

    #[test]
    fn only_a_pool_closes_the_writers_after_a_failure() {
        for threads in [1, 2, 9] {
            for pool in [false, true] {
                let (base, logs) = converter(4, threads, pool);
                logs[1].lock().unwrap().push(Log::BROKEN);
                assert!(base.closeWriters().is_err());
                let closed: Vec<_> = logs
                    .iter()
                    .map(|log| log.lock().unwrap().contains(&99))
                    .collect();
                assert_eq!(closed, [true, false, pool, pool]);
            }
        }
    }

    #[test]
    fn a_turn_comes_after_all_earlier_tasks() {
        let order = Arc::new(ConversionOrder::default());
        let turns: Vec<_> = (0..4).map(|i| Turn::new(&order, i)).collect();
        let log = Mutex::new(Vec::new());
        std::thread::scope(|scope| {
            for turn in turns.into_iter().rev() {
                scope.spawn(|| {
                    let turn = turn;
                    turn.wait(|| false);
                    assert!(turn.is_next());
                    log.lock().unwrap().push(turn.task);
                });
            }
        });
        assert_eq!(*log.lock().unwrap(), [0, 1, 2, 3]);
    }

    #[test]
    fn a_settled_order_ends_the_wait() {
        let order = Arc::new(ConversionOrder::default());
        let (first, second) = (Turn::new(&order, 0), Turn::new(&order, 1));
        let settled = Arc::new(AtomicBool::new(false));
        let seen = settled.clone();
        let waiting = std::thread::spawn(move || {
            second.wait(|| seen.load(Ordering::Acquire));
            second.is_next()
        });
        settled.store(true, Ordering::Release);
        first.announce();
        assert!(!waiting.join().unwrap());
        assert!(first.is_next());
    }

    pub(crate) struct Log(pub Values);
    impl ConvertedClusterDataWriter<i32> for Log {
        fn files(&self) -> &[PathBuf] {
            &[]
        }
    }
    impl Log {
        /// A writer whose last value is this one cannot be closed.
        pub(crate) const BROKEN: i32 = 77;
    }
    impl Writer<i32> for Log {
        fn write(&mut self, value: i32) -> Result<(), WriterError> {
            let mut log = self.0.lock().unwrap();
            if value < 0 || log.last() == Some(&Self::BROKEN) {
                return Err(WriterError::new(
                    "java.io.IOException",
                    format!("no {value}"),
                ));
            }
            log.push(value);
            Ok(())
        }
        fn close(&mut self) -> Result<(), WriterError> {
            Writer::write(self, 99)
        }
    }

    #[test]
    fn writers_share_threads_and_report_errors() {
        let logs: Vec<_> = (0..3).map(|_| Arc::new(Mutex::new(Vec::new()))).collect();
        let mut threads = WriterThreads::new(2);
        let writers: Vec<_> = logs
            .iter()
            .map(|log| {
                let log = log.clone();
                threads.open(OpenWriter::new(Vec::new(), move || Ok(Box::new(Log(log)))))
            })
            .collect::<Result<_, _>>()
            .unwrap();
        assert_eq!(threads.threads.len(), 2);
        let missing = threads.open(OpenWriter::new(Vec::new(), || {
            Err(WriterError::new("x", "missing"))
        }));
        assert!(missing.is_err());
        let write = |value| move |w: &mut dyn Writer<i32>| w.write(value).map_err(thrown);
        for value in 0..5 {
            for writer in &writers {
                writer.submit(write(value)).wait().unwrap();
            }
        }
        assert_eq!(
            writers[1].submit(write(-1)).wait().unwrap_err().class(),
            "java.io.IOException"
        );
        let panic = writers[1].submit(|_| panic!("expected"));
        assert_eq!(
            panic.wait().unwrap_err().class(),
            "java.lang.RuntimeException"
        );
        writers[1]
            .submit(|w| w.close().map_err(thrown))
            .wait()
            .unwrap();
        assert_eq!(*logs[0].lock().unwrap(), [0, 1, 2, 3, 4]);
        assert_eq!(*logs[1].lock().unwrap(), [0, 1, 2, 3, 4, 99]);
        // The handles do not keep the threads alive.
        drop(threads);
        assert!(writers[0].submit(write(5)).wait().is_err());
    }

    #[test]
    fn default_handles_are_live_but_captured_slices_remain_safe() {
        static TYPES: LazyLock<DirectoryDataTypes> =
            LazyLock::new(|| [Data::BaseCalls, Data::PF].into_iter().collect());
        let default = DefaultDataTypes(&TYPES);
        let saved = default;
        let field = DirectoryDataTypes::from(default);
        let frozen: &[Option<Data>] = &saved;
        assert!(field.insert(Data::Barcodes));
        assert!(!field.insert(Data::Barcodes));
        assert!(saved.contains(&Some(Data::Barcodes)));
        assert!(saved.remove(&Data::PF));
        assert!(!field.contains(&Data::PF));
        default.clear();
        assert!(field.is_empty());
        assert_eq!(frozen, &[Some(Data::BaseCalls), Some(Data::PF)]);
        std::thread::spawn(move || field.insert(Data::Position))
            .join()
            .unwrap();
        assert_eq!(
            saved.iter().copied().collect::<Vec<_>>(),
            vec![Some(Data::Position)]
        );
    }

    #[test]
    fn explicit_data_types_keep_their_own_set_identity() {
        let types: DirectoryDataTypes = BTreeSet::from([Data::Position]).into();
        let other = DirectoryDataTypes::default();
        let saved = types.clone();
        saved.insert(Data::Barcodes);
        assert!(types.contains(&Data::Barcodes));
        assert!(other.is_empty());
    }

    /// Observed with Picard: the field is then the static set itself.
    #[test]
    fn an_empty_set_of_a_directory_check_becomes_the_default() {
        use super::super::check_illumina_directory::CheckIlluminaDirectory;
        let check = |types: DirectoryDataTypes| {
            let mut command = CheckIlluminaDirectory {
                BASECALLS_DIR: ".".into(),
                DATA_TYPES: types,
                READ_STRUCTURE: "4T".into(),
                LANES: Vec::new(),
                TILE_NUMBERS: Vec::new(),
                FAKE_FILES: Some(false),
                LINK_LOCS: Some(false),
            };
            assert_eq!(command.doWork().unwrap(), 0);
            command.DATA_TYPES
        };
        let default = check(DirectoryDataTypes::default());
        assert!(Arc::ptr_eq(&default.0, &WITHOUT_BARCODE.0));
        let own = DirectoryDataTypes::from_iter([Data::PF]);
        assert!(Arc::ptr_eq(&check(own.clone()).0, &own.0));
    }
}
