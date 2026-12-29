//! SortedBasecallsConverter from Picard 3.5.0.
#![allow(non_snake_case)]
use super::{
    basecalls_converter::{
        BasecallsConverter, ConversionOrder, InlineMatching, Outcome, PendingWrite,
        TileProcessor as TileProcessing, Turn, cut_files, thrown,
    },
    extract_illumina_barcodes::for_each_tile,
};
use crate::{
    helpers::{
        exceptions::{error, null, sorting_error},
        lifecycle, open_files,
        progress::{SharedProgress, progress_logger},
    },
    picard::util::{
        thread_pool_executor_util::ThreadPoolExecutorUtil,
        thread_pool_executor_with_exceptions::ThreadPoolExecutorWithExceptions as Executor,
    },
};
use ruhtsjdk::htsjdk::{
    io::Writer,
    samtools::util::{Log, SortingCollection, SortingCollectionCodec},
};
use rupicard_jdk::java::{
    lang::throwable::{JResult, JavaException, ThrowableRef},
    util::hash_map::JavaHashMap,
};
use std::{
    collections::VecDeque,
    io::{self, Read, Write},
    ops::{Deref, DerefMut},
    path::PathBuf,
    sync::{
        Arc, Mutex, PoisonError,
        atomic::{AtomicUsize, Ordering},
    },
};
const CLASS: &str = "SortedBasecallsConverter";
fn log() -> Log {
    lifecycle::log(CLASS)
}
pub type OutputComparator<O> = Arc<dyn Fn(&O, &O) -> i32 + Send + Sync>;
// SortingCollectionCodec includes Clone, so a direct trait object cannot
// represent a Java Codec reference. Each clone must create a fresh codec,
// not alias a stream held by a different run of the external merge.
trait DynCodec<O>: Send + Sync {
    fn duplicate(&self) -> Box<dyn DynCodec<O>>;
    fn output(&mut self, s: &mut dyn Write) -> io::Result<()>;
    fn input(&mut self, s: &mut dyn Read) -> io::Result<()>;
    fn put(&mut self, o: &O, s: &mut dyn Write) -> io::Result<()>;
    fn take(&mut self, s: &mut dyn Read) -> io::Result<Option<O>>;
}
impl<O, C: SortingCollectionCodec<O> + Send + Sync + 'static> DynCodec<O> for C {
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
    pub fn new<C: SortingCollectionCodec<O> + Send + Sync + 'static>(c: C) -> Self {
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
type Compare<O> = Box<dyn Fn(&O, &O) -> i32 + Send>;
type Records<O> = SortingCollection<O, CodecPrototype<O>, Compare<O>>;

/// The failure of a pump, and the lengths of its files when it ended.
type Written = (Option<ThrowableRef>, Vec<u64>);

pub struct SortedBasecallsConverter<O> {
    pub base: BasecallsConverter<O>,
    outputRecordComparator: OutputComparator<O>,
    codecPrototype: CodecPrototype<O>,
    maxReadsInRamPerTile: i32,
    tmpDirs: Vec<PathBuf>,
    tileReadExecutor: Executor,
    numThreads: i32,
    /// The barcode lookups that no worker uses at present. There are never more than workers.
    lookups: Mutex<Vec<InlineMatching>>,
    /// The barcodes in the order of the map that Picard makes for each tile.
    barcodes: Vec<Option<String>>,
    readProgressLogger: SharedProgress,
    writeProgressLogger: Arc<SharedProgress>,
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
impl<O: Clone + Send + 'static> SortedBasecallsConverter<O> {
    // Equivalence: EQP-TILE-JOBS
    pub fn new(
        base: BasecallsConverter<O>,
        maxReadsInRamPerTile: i32,
        tmpDirs: Vec<PathBuf>,
        numThreads: i32,
        outputRecordComparator: OutputComparator<O>,
        codecPrototype: CodecPrototype<O>,
    ) -> JResult<Self> {
        let keys = base.barcodeRecordWriterMap.keys();
        let mut barcodes =
            JavaHashMap::with_initial_capacity_and_load_factor(keys.len() as i32, 1.0)
                .expect("the arguments are not negative");
        for key in keys {
            barcodes.put(key.map(str::to_owned), ());
        }
        let progress =
            |verb| SharedProgress::new(progress_logger(CLASS, 1_000_000, verb, "records"));
        Ok(Self {
            base,
            barcodes: barcodes.into_iter().map(|(key, ())| key).collect(),
            readProgressLogger: progress("Read"),
            writeProgressLogger: Arc::new(progress("Write")),
            outputRecordComparator,
            codecPrototype,
            maxReadsInRamPerTile,
            tmpDirs,
            tileReadExecutor: Executor::new(numThreads)?,
            numThreads,
            lookups: Mutex::default(),
        })
    }
    // Equivalence: EQP-TILE-WRITERS, EQP-FAILED-CONVERSIONS
    /// Write the tiles in order. Each of them has a pump for every writer.
    ///
    /// Picard waits for all writers after each tile. Here every writer has its own
    /// queue of tiles. If a pump fails, those of the later tiles do not start any
    /// more, and the files are cut to what they were at the end of the failed
    /// tile. So a failed command leaves the same files for every number of processors,
    /// and reports the last failure in the order of the writers. The limits of the
    /// equivalence say where these files are not those of Picard.
    fn awaitTileProcessingCompletion(
        &self,
        completedWork: Vec<Vec<SortedRecordToWriterPump<O>>>,
    ) -> Outcome {
        self.awaitExecutor("Tile Read Executor", &self.tileReadExecutor)?;
        let writers = &self.base.barcodeRecordWriterMap;
        let free = open_files::available();
        let failed = Arc::new(AtomicUsize::new(usize::MAX));
        // The temporary files of a pump are open until it ends.
        let mut open = 0;
        let pumps: Vec<_> = completedWork.iter().map(Vec::len).collect();
        let mut pending = VecDeque::with_capacity(pumps.iter().sum());
        let mut tiles = WrittenTiles::new(self, pumps.into_iter());
        tiles.start();
        for (tile, pumps) in completedWork.into_iter().enumerate() {
            for (i, pump) in pumps.into_iter().enumerate() {
                while open + pump.files > free
                    && let Some((files, pump)) = pending.pop_front()
                {
                    tiles.end_pump(pump)?;
                    open -= files;
                }
                open += pump.files;
                let (files, failed) = (pump.files, failed.clone());
                let progress = self.writeProgressLogger.clone();
                let pump = writers.writer(i).submit_with(move |output| {
                    if failed.load(Ordering::Acquire) < tile {
                        return Ok((None, Vec::new()));
                    }
                    let result = pump.run(output, &progress);
                    // A failed write comes before the failure to read a later record.
                    let failure = output.settle().map_err(thrown).and(result).err();
                    if failure.is_some() {
                        failed.fetch_min(tile, Ordering::AcqRel);
                    }
                    Ok((failure, output.lengths()))
                });
                pending.push_back((files, pump));
            }
        }
        for (_, pump) in pending {
            tiles.end_pump(pump)?;
        }
        self.base.closeWriters()
    }
    fn awaitExecutor(&self, name: &str, pool: &Executor) -> JResult<()> {
        ThreadPoolExecutorUtil::awaitThreadPoolTermination(name, pool);
        if pool.hasError() {
            return Err(self.base.interruptAndShutdownExecutors(pool));
        }
        pool.cleanUp();
        log().info([format!("Done with awaitExecutor: {name}")]);
        Ok(())
    }
}
impl<O: Clone + Send + 'static> TileProcessing for SortedBasecallsConverter<O> {
    // Equivalence: EQP-TILE-JOBS
    /// The keys of the writer map serve as the barcodes.
    fn processTilesAndWritePerSampleOutputs(&mut self) -> Outcome {
        log().info([format!(
            "Tile Read Executor - Queueing: {} TileProcessor jobs",
            self.base.tiles.len()
        )]);
        let order = Arc::new(ConversionOrder::default());
        let tiles = self.base.tiles.iter().enumerate();
        let mut jobs = tiles
            .map(|(i, &tile)| TileProcessor::new(self, tile, Turn::new(&order, i)))
            .collect::<Outcome<Vec<_>>>()?;
        let factories = self.base.laneFactories.iter();
        let files = factories.map(|factory| factory.openFiles());
        let files = files.collect::<JResult<Vec<_>>>()?.into_iter().max();
        // One more for a temporary file.
        let workers = open_files::workers(self.numThreads as usize, files.unwrap_or(0) + 1);
        let results = for_each_tile(&mut jobs, workers, TileProcessor::run);
        for e in results.into_iter().filter_map(Result::err) {
            self.tileReadExecutor.failed(&e);
        }
        let completedWork = jobs.into_iter().map(|job| job.pumps).collect();
        let lookups = self.lookups.get_mut();
        for inline in std::mem::take(lookups.unwrap_or_else(PoisonError::into_inner)) {
            self.base.updateMetrics(Some(&inline));
        }
        self.awaitTileProcessingCompletion(completedWork)
    }
}

/// The end of the pumps, tile after tile and in a tile in the order of the writers.
struct WrittenTiles<'a, O, I> {
    owner: &'a SortedBasecallsConverter<O>,
    tiles: std::slice::Iter<'a, i32>,
    /// The number of pumps of each tile.
    pumps: I,
    /// The current tile, its pumps that have not ended, and the results of the others.
    tile: i32,
    missing: usize,
    written: Vec<Outcome<Written>>,
}
impl<'a, O: Clone + Send + 'static, I: Iterator<Item = usize>> WrittenTiles<'a, O, I> {
    fn new(owner: &'a SortedBasecallsConverter<O>, pumps: I) -> Self {
        Self {
            owner,
            tiles: owner.base.tiles.iter(),
            pumps,
            tile: 0,
            missing: 0,
            written: Vec::new(),
        }
    }
    /// Turn to the next tile, if there is one.
    fn start(&mut self) {
        if let (Some(&tile), Some(pumps)) = (self.tiles.next(), self.pumps.next()) {
            (self.tile, self.missing) = (tile, pumps);
            log().info([format!("Tile {tile} Writer Executor Starting")]);
        }
    }
    /// Wait for the next pump. After the last one of a tile this ends the tile.
    fn end_pump(&mut self, pump: PendingWrite<Written>) -> Outcome {
        self.written.push(pump.wait());
        self.missing -= 1;
        if self.missing == 0 {
            self.end()?;
            self.start();
        }
        Ok(())
    }
    // Equivalence: EQP-FAILED-CONVERSIONS
    fn end(&mut self) -> Outcome {
        let pool = Executor::new(self.owner.numThreads)?;
        let writers = &self.owner.base.barcodeRecordWriterMap;
        let mut ends = Vec::new();
        for pump in self.written.drain(..) {
            let (failure, lengths) = pump.unwrap_or_else(|e| (Some(e), Vec::new()));
            ends.push(lengths);
            if let Some(e) = failure {
                pool.failed(&e);
            }
        }
        if pool.hasError() {
            // The writers do this after the pumps that wait in their queues.
            let cut = |(i, lengths): (usize, Vec<u64>)| {
                writers.writer(i).submit_with(move |output| {
                    // Nothing may be written behind the cut later on.
                    let _ = output.settle();
                    cut_files(output.files(), &lengths);
                    Ok(())
                })
            };
            let pending: Vec<_> = ends.into_iter().enumerate().map(cut).collect();
            pending.into_iter().try_for_each(PendingWrite::wait)?;
        }
        let name = format!("Tile {} Writer Executor", self.tile);
        Ok(self.owner.awaitExecutor(&name, &pool)?)
    }
}

struct SortedRecordToWriterPump<O> {
    recordCollection: Records<O>,
    /// The number of temporary files, which are all open while it runs.
    files: usize,
}
impl<O: Clone> SortedRecordToWriterPump<O> {
    // Equivalence: EQP-OPEN-FILES
    fn new(recordCollection: Records<O>, records: usize, maxRecordsInRam: usize) -> Self {
        let files = if records > maxRecordsInRam {
            records.div_ceil(maxRecordsInRam)
        } else {
            0
        };
        Self {
            recordCollection,
            files,
        }
    }
    fn run(mut self, writer: &mut dyn Writer<O>, progress: &SharedProgress) -> Outcome {
        let mut records = self.recordCollection.iterator().map_err(sorting_error)?;
        while records.hasNext() {
            let record = records.nextOrError().map_err(sorting_error)?;
            writer.write(record).map_err(thrown)?;
            progress.recordPosition(None, 0);
        }
        drop(records);
        self.recordCollection.cleanup();
        Ok(())
    }
}

struct TileProcessor<'a, O> {
    owner: &'a SortedBasecallsConverter<O>,
    tileNum: i32,
    turn: Option<Turn>,
    /// One collection for each writer, and the number of its records.
    barcodeToRecordCollection: Vec<(Records<O>, usize)>,
    pumps: Vec<SortedRecordToWriterPump<O>>,
}
impl<'a, O: Clone + Send + 'static> TileProcessor<'a, O> {
    fn new(owner: &'a SortedBasecallsConverter<O>, tileNum: i32, turn: Turn) -> Outcome<Self> {
        Ok(Self {
            owner,
            tileNum,
            turn: Some(turn),
            barcodeToRecordCollection: (0..owner.base.barcodeRecordWriterMap.len())
                .map(|_| Ok((Self::createSortingCollection(owner)?, 0)))
                .collect::<Outcome<_>>()?,
            pumps: Vec::new(),
        })
    }
    fn run(&mut self) -> Outcome {
        let base = &self.owner.base;
        let turn = self.turn.take().expect("a tile runs once");
        let lookups = || {
            let lookups = self.owner.lookups.lock();
            lookups.unwrap_or_else(PoisonError::into_inner)
        };
        let idle = lookups().pop();
        let mut inline = idle.or_else(|| base.barcodeExtractor.as_deref().map(InlineMatching::new));
        let converter=base.converter.as_ref().ok_or_else(||null(r#"Cannot invoke "picard.illumina.BasecallsConverter$ClusterDataConverter.convertClusterToOutputRecord(picard.illumina.parser.ClusterData)" because "this.this$0.converter" is null"#))?;
        for factory in &base.laneFactories {
            if !factory.getAvailableTiles().contains(&Some(self.tileNum)) {
                continue;
            }
            let structure = factory.getOutputReadStructure();
            let mut provider = factory.makeDataProviderForTile(Some(self.tileNum))?;
            while provider.hasNext()? {
                let mut cluster = provider.next()?;
                self.owner.readProgressLogger.recordPosition(None, 0);
                if !base.accepts(&cluster)? {
                    continue;
                }
                let barcode = base.maybeDemultiplex(&mut cluster, inline.as_mut(), structure)?;
                let writer = base.barcodeRecordWriterMap.position(barcode);
                let writer = writer.ok_or_else(|| barcode.map(str::to_owned));
                // Nothing is written before all tiles are converted.
                let record =
                    converter.convertClusterToOutputRecord(cluster, &turn, &mut || Ok(()))?;
                self.addRecord(writer, record)?;
            }
            provider.close()?;
        }
        let maximum = Self::maxRecordsInRam(self.owner) as usize;
        for (mut records, count) in std::mem::take(&mut self.barcodeToRecordCollection) {
            records.doneAdding().map_err(sorting_error)?;
            self.pumps
                .push(SortedRecordToWriterPump::new(records, count, maximum));
        }
        for barcode in &self.owner.barcodes {
            log().debugLazy(|| {
                let barcode = barcode.as_deref().unwrap_or("null");
                format!("Writing out barcode {barcode}")
            });
        }
        lookups().extend(inline);
        log().debugLazy(|| format!("Finished processing tile {}", self.tileNum));
        Ok(())
    }
    /// The writer's position, or the barcode if there is no writer for it.
    fn addRecord(&mut self, writer: Result<usize, Option<String>>, record: O) -> Outcome {
        match writer {
            Ok(i) => {
                let (records, count) = &mut self.barcodeToRecordCollection[i];
                *count += 1;
                records.add(record).map_err(sorting_error)
            }
            Err(_) if self.owner.base.ignoreUnexpectedBarcodes => Ok(()),
            Err(barcode) => Err(unexpected_barcode(barcode.as_deref()).into()),
        }
    }
    fn maxRecordsInRam(owner: &SortedBasecallsConverter<O>) -> i32 {
        let count = owner.base.barcodeRecordWriterMap.len() as i32;
        (owner.maxReadsInRamPerTile / count).max(1)
    }
    // Equivalence: EQP-SORT-USERS
    fn createSortingCollection(owner: &SortedBasecallsConverter<O>) -> Outcome<Records<O>> {
        let cmp = owner.outputRecordComparator.clone();
        SortingCollection::newInstanceFromPaths(
            owner.codecPrototype.clone(),
            Box::new(move |a: &O, b: &O| cmp(a, b)) as Compare<O>,
            Self::maxRecordsInRam(owner),
            &owner.tmpDirs,
        )
        .map_err(sorting_error)
    }
}

pub(super) fn unexpected_barcode(barcode: Option<&str>) -> JavaException {
    error(
        "picard.PicardException",
        format!(
            "Read records with barcode {}, but this barcode was not expected.  (Is it referenced in the parameters file?)",
            barcode.unwrap_or("null")
        ),
    )
}

#[cfg(test)]
mod tests {
    use super::{
        super::basecalls_converter::{
            ConvertedClusterDataWriter, OpenWriter, WriterThreads, tests::converter,
        },
        *,
    };
    use ruhtsjdk::htsjdk::io::WriterError;
    use std::fs::File;

    #[derive(Clone)]
    struct Values;
    impl SortingCollectionCodec<i32> for Values {
        fn encode(&mut self, value: &i32, s: &mut dyn Write) -> io::Result<()> {
            s.write_all(&value.to_le_bytes())
        }
        fn decode(&mut self, s: &mut dyn Read) -> io::Result<Option<i32>> {
            let mut bytes = [0; 4];
            Ok((s.read(&mut bytes)? != 0).then(|| i32::from_le_bytes(bytes)))
        }
    }

    /// Writes each value to its file at once.
    struct Lines(File, PathBuf);
    impl Writer<i32> for Lines {
        fn write(&mut self, value: i32) -> Result<(), WriterError> {
            if value < 0 {
                return Err(WriterError::new(
                    "java.io.IOException",
                    format!("no {value}"),
                ));
            }
            Ok(write!(self.0, "{value} ")?)
        }
        fn close(&mut self) -> Result<(), WriterError> {
            Ok(write!(self.0, "end")?)
        }
    }
    impl ConvertedClusterDataWriter<i32> for Lines {
        fn files(&self) -> &[PathBuf] {
            std::slice::from_ref(&self.1)
        }
    }

    /// Four writers and forty tiles. If `fail` is set, two writers fail in the
    /// third tile, and one in the fifth. Returns the failure and the files. If there are
    /// fewer files than writers, some writers have the same file.
    fn run(threads: i32, fail: bool, files: usize) -> (Option<String>, Vec<String>) {
        let directory = std::env::temp_dir();
        let path = |i| directory.join(format!("sorted-{files}-{}-{i}", std::process::id()));
        let (mut base, _) = converter(0, threads, false);
        let mut writers = WriterThreads::new(threads);
        for i in 0..4 {
            let open = move |path: PathBuf| Ok(Box::new(Lines(File::create(&path)?, path)) as _);
            let path = path(i % files);
            let writer = OpenWriter::new(vec![path.clone()], move || open(path));
            base.barcodeRecordWriterMap
                .push(Some(i.to_string()), writers.open(writer).unwrap());
        }
        base.writerThreads = Some(writers);
        base.tiles = (1..41).collect();
        let sorted = SortedBasecallsConverter::new(
            base,
            100,
            vec![directory.clone()],
            threads,
            Arc::new(|a, b| (b - a).signum()),
            CodecPrototype::new(Values),
        )
        .unwrap();
        let pump = |tile: i32, writer: i32| {
            let mut records = TileProcessor::createSortingCollection(&sorted).unwrap();
            // The first writer is the slowest.
            let count = if writer == 0 { 25 } else { 3 };
            for i in 0..count {
                records.add(1000 * tile + 100 * writer + i).unwrap();
            }
            if fail && (tile == 3 && writer % 2 == 0 || tile == 5 && writer == 3) {
                // It comes after all others.
                records.add(-10 * tile - writer).unwrap();
            }
            records.doneAdding().unwrap();
            SortedRecordToWriterPump::new(records, 5, 25)
        };
        let work = |tile| (0..4).map(|writer| pump(tile, writer)).collect();
        let result = sorted.awaitTileProcessingCompletion((1..41).map(work).collect());
        drop(sorted);
        let read = |i| {
            let text = std::fs::read_to_string(path(i)).unwrap();
            std::fs::remove_file(path(i)).unwrap();
            text
        };
        (
            result.err().map(|e| e.to_string()),
            (0..files).map(read).collect(),
        )
    }

    #[test]
    fn a_failed_tile_is_the_last_one_for_all_writers() {
        let expected = |tiles: std::ops::Range<i32>, end: &str| {
            let file = |writer: i32| {
                let count = if writer == 0 { 25 } else { 3 };
                let tile = |tile| {
                    (0..count)
                        .rev()
                        .map(move |i| 1000 * tile + 100 * writer + i)
                };
                let values = tiles.clone().flat_map(tile);
                values.map(|value| format!("{value} ")).collect::<String>() + end
            };
            (0..4).map(file).collect::<Vec<_>>()
        };
        for threads in [1, 2, 3, 8] {
            for _ in 0..5 {
                let (failure, files) = run(threads, true, 4);
                // The later one of the two failures in the first tile that has any.
                let failure = failure.unwrap();
                assert!(failure.contains("no -32"), "{failure}");
                assert_eq!(files, expected(1..4, ""));
            }
            assert_eq!(run(threads, false, 4), (None, expected(1..41, "end")));
        }
    }

    #[test]
    fn writers_with_one_file_leave_the_same_text_for_every_number_of_threads() {
        for files in [1, 2] {
            let expected = run(1, false, files);
            for threads in [2, 3, 8] {
                for _ in 0..5 {
                    assert_eq!(run(threads, false, files), expected);
                }
            }
        }
    }
}
