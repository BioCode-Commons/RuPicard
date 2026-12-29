//! Port of picard/illumina/BasecallsConverter.java.
#![allow(non_snake_case)]

use super::{
    barcode_extractor::{BarcodeExtractor, MetricMap, MetricRef},
    parser::{
        cluster_data::ClusterData,
        illumina_data_provider_factory::IlluminaDataProviderFactory as Factory,
        illumina_data_type::IlluminaDataType as Data, parameterized_file_util::Pattern,
        read_structure::ReadStructure,
        readers::bcl_quality_evaluation_strategy::BclQualityEvaluationStrategy as Strategy,
    },
};
use crate::helpers::h_tile::{TILE_NUMBER_COMPARATOR, get_tiled_files};
use crate::picard::util::thread_pool_executor_with_exceptions::ThreadPoolExecutorWithExceptions as Executor;
use ruhtsjdk::htsjdk::io::{AsyncWriterPool, Writer, WriterError};
use rupicard_jdk::java::lang::{
    j_str::JStr,
    throwable::{JResult, JavaException},
};
use std::{
    cell::RefCell,
    path::{Path, PathBuf},
    rc::Rc,
    sync::Arc,
};

// Java rebinds an empty DATA_TYPES field to a shared static set. A handle
// stays live after another check mutates the set, even across worker threads.
use std::{
    collections::BTreeSet,
    ops::Deref,
    sync::{
        LazyLock, OnceLock,
        atomic::{AtomicU8, Ordering},
    },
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

// A borrowed view cannot change under its caller. Cache at most 32 immutable
// views. Each subsequent dereference of a saved handle sees the latest mask.
struct TypeView {
    sorted: BTreeSet<Data>,
    requested: Vec<Option<Data>>,
}
static VIEWS: [OnceLock<TypeView>; 1 << Data::VALUES.len()] =
    [const { OnceLock::new() }; 1 << Data::VALUES.len()];

/// A shared set handle. Cloning preserves identity. Default creates a private
/// empty set until CheckIlluminaDirectory.doWork selects the global default.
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

/// Live handle to a BasecallsConverter default. Borrow it as a slice only
/// while consuming a request. Retain the handle to observe later changes.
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

fn fail(class: &'static str, message: impl Into<JStr>) -> JavaException {
    JavaException {
        class,
        message: Some(message.into()),
    }
}
fn npe(message: &str) -> JavaException {
    fail("java.lang.NullPointerException", message)
}

pub trait TileProcessor {
    fn processTilesAndWritePerSampleOutputs(
        &mut self,
        barcodes: Option<&[Option<String>]>,
    ) -> JResult<()>;
}
pub trait ClusterDataConverter<O> {
    fn convertClusterToOutputRecord(&mut self, cluster: &mut ClusterData) -> JResult<O>;
}
pub trait ConvertedClusterDataWriter<O>: Writer<O> {
    fn write(&mut self, rec: O) -> Result<(), WriterError> {
        Writer::write(self, rec)
    }
    fn close(&mut self) -> Result<(), WriterError> {
        Writer::close(self)
    }
}

/// The caller provides entries in map iteration order. A null key is
/// distinct from an empty barcode. Multiple entries may share a writer.
pub type SharedWriter<O> = Rc<RefCell<dyn Writer<O>>>;
pub type WriterMap<O> = Rc<RefCell<Vec<(Option<String>, Option<SharedWriter<O>>)>>>;
pub type SharedPool = Rc<RefCell<AsyncWriterPool>>;
pub type SharedConverter<O> = Rc<RefCell<dyn ClusterDataConverter<O>>>;

pub struct BasecallsConverter<O> {
    pub laneFactories: Vec<Factory>,
    pub demultiplex: bool,
    pub ignoreUnexpectedBarcodes: bool,
    pub barcodeRecordWriterMap: Option<WriterMap<O>>,
    pub includeNonPfReads: bool,
    pub writerPool: Option<SharedPool>,
    pub converter: Option<SharedConverter<O>>,
    pub tiles: Vec<i32>,
    pub barcodeExtractor: Option<Rc<BarcodeExtractor>>,
}

impl<O> BasecallsConverter<O> {
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        basecallsDir: Option<&Path>,
        barcodesDir: Option<&Path>,
        lanes: Option<&[i32]>,
        readStructure: Option<&ReadStructure>,
        barcodeRecordWriterMap: Option<WriterMap<O>>,
        demultiplex: bool,
        firstTile: Option<i32>,
        tileLimit: Option<i32>,
        strategy: Option<Arc<Strategy>>,
        ignoreUnexpectedBarcodes: bool,
        applyEamssFiltering: bool,
        includeNonPfReads: bool,
        writerPool: Option<SharedPool>,
        barcodeExtractor: Option<Rc<BarcodeExtractor>>,
    ) -> JResult<Self> {
        let lanes =
            lanes.ok_or_else(|| npe(r#"Cannot read the array length because "lanes" is null"#))?;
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
                    npe("Cannot invoke \"java.lang.Integer.toString()\" because the tile is null")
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
            converter: None,
            tiles,
            barcodeExtractor,
        };
        result.setTileLimits(firstTile, tileLimit)?;
        Ok(result)
    }
    pub fn closeWriters(&mut self) -> Result<(), WriterError> {
        if let Some(pool) = &self.writerPool {
            return pool.borrow_mut().close();
        }
        let map=self.barcodeRecordWriterMap.as_ref().ok_or_else(||WriterError::new("java.lang.NullPointerException",r#"Cannot invoke "java.util.Map.values()" because "this.barcodeRecordWriterMap" is null"#))?;
        let count = map.borrow().len();
        // A shared map can be changed by a writer's close callback. Remember
        // the key order only when an alias can reach the map. The public Vec
        // has no modification count for changes that leave the keys identical.
        let keys =
            (count > 1 && (Rc::strong_count(map) > 1 || Rc::weak_count(map) > 0)).then(|| {
                map.borrow()
                    .iter()
                    .map(|(k, _)| k.clone())
                    .collect::<Vec<_>>()
            });
        for index in 0..count {
            let writer = {
                let entries = map.borrow();
                // LinkedHashMap checks structural changes on next(), after the
                // previous close succeeded, and never after the final close.
                if index != 0
                    && keys.as_ref().is_some_and(|expected| {
                        entries.len() != count
                            || entries.iter().map(|(key, _)| key).ne(expected.iter())
                    })
                {
                    return Err(WriterError::withoutMessage(
                        "java.util.ConcurrentModificationException",
                    ));
                }
                // Replacements are visible and can include a null value.
                entries[index].1.clone()
            };
            writer
                .ok_or_else(|| {
                    WriterError::new(
                        "java.lang.NullPointerException",
                        r#"Cannot invoke "htsjdk.io.Writer.close()" because "writer" is null"#,
                    )
                })?
                .borrow_mut()
                .close()?;
        }
        Ok(())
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
        let r=structure.ok_or_else(||npe(r#"Cannot invoke "picard.illumina.parser.ReadStructure.hasSampleBarcode()" because "readStructure" is null"#))?;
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
                fail(
                    "java.lang.IndexOutOfBoundsException",
                    "Index 0 out of bounds for length 0",
                )
            })?;
            if *start != first {
                return Err(fail(
                    "picard.PicardException",
                    format!("firstTile={first}, but that tile was not found."),
                ));
            }
        }
        if let Some(limit) = tileLimit {
            let n = usize::try_from(limit).map_err(|_| {
                fail(
                    "java.lang.IllegalArgumentException",
                    format!("fromIndex(0) > toIndex({limit})"),
                )
            })?;
            self.tiles.truncate(n);
        }
        Ok(())
    }
    pub fn maybeDemultiplex(
        &self,
        cluster: Option<&mut ClusterData>,
        metrics: Option<&MetricMap>,
        noMatch: Option<&MetricRef>,
        outputReadStructure: Option<&ReadStructure>,
    ) -> JResult<Option<String>> {
        if !self.demultiplex {
            return Ok(None);
        }
        let Some(extractor) = &self.barcodeExtractor else {
            let c=cluster.ok_or_else(||npe(r#"Cannot invoke "picard.illumina.parser.ClusterData.getMatchedBarcode()" because "cluster" is null"#))?;
            return Ok(c.get_matched_barcode().map(str::to_owned));
        };
        let r = outputReadStructure.ok_or_else(|| {
            npe(r#"Cannot read field "sampleBarcodes" because "outputReadStructure" is null"#)
        })?;
        let indexes = r.sample_barcodes.get_indices();
        let idx = indexes.borrow();
        let mut subsequences = Vec::with_capacity(idx.len());
        let mut qualities = Vec::with_capacity(idx.len());
        for &n in idx.iter() {
            let c=cluster.as_ref().ok_or_else(||npe(r#"Cannot invoke "picard.illumina.parser.ClusterData.getRead(int)" because "cluster" is null"#))?;
            let rd=c.get_read(n)?.ok_or_else(||npe(r#"Cannot invoke "picard.illumina.parser.ReadData.getBases()" because "barcodeRead" is null"#))?;
            let rd = rd.borrow();
            subsequences.push(rd.get_bases());
            qualities.push(rd.get_qualities());
        }
        let reads = Rc::new(RefCell::new(subsequences));
        let scores = Rc::new(RefCell::new(qualities));
        let hit = extractor.findBestBarcode(Some(&reads), Some(&scores), true)?;
        let c=cluster.ok_or_else(||npe(r#"Cannot invoke "picard.illumina.parser.ClusterData.isPf()" because "cluster" is null"#))?;
        let pf=c.is_pf().ok_or_else(||npe(r#"Cannot invoke "java.lang.Boolean.booleanValue()" because the return value of "picard.illumina.parser.ClusterData.isPf()" is null"#))?;
        BarcodeExtractor::updateMetrics(Some(&hit), pf, metrics, noMatch)?;
        let barcode = if hit.isMatched() {
            hit.getBarcode().map(str::to_owned)
        } else {
            None
        };
        c.set_matched_barcode(barcode.clone());
        Ok(barcode)
    }

    pub fn interruptAndShutdownExecutors(
        &self,
        executors: Option<&[Option<&Executor>]>,
    ) -> JResult<()> {
        let all = executors
            .ok_or_else(|| npe(r#"Cannot read the array length because "<parameter1>" is null"#))?;
        let mut count = 0_i32;
        for e in all {
            let executor=e.ok_or_else(||npe(r#"Cannot invoke "picard.util.ThreadPoolExecutorWithExceptions.shutdownNow()" because "test" is null"#))?;
            count = count.wrapping_add(executor.shutdownNow().len() as i32);
        }
        // shutdownNow may expose a worker failure, so repeat the traversal
        // after the final executor has been asked to shut down.
        let mut message = JStr::from(format!(
            "Exceptions in tile processing. There were {count} tasks still running or queued and they have been cancelled. Errors: "
        ));
        for (i, e) in all.iter().enumerate() {
            if i != 0 {
                message.push_str(",");
            }
            if let Some(error) = e.and_then(|pool| pool.exception()) {
                message.push_str(error.class);
                if let Some(text) = &error.message {
                    message.push_str(": ");
                    message.push_jstr(text);
                }
            }
        }
        Err(fail("picard.PicardException", message))
    }
    /// Apply a complete worker's counts under exclusive access. An aliased
    /// metric doubles its own counters without borrowing its RefCell twice.
    pub fn updateMetrics(
        &mut self,
        metrics: Option<&MetricMap>,
        noMatch: Option<&MetricRef>,
    ) -> JResult<()> {
        let Some(extractor) = &self.barcodeExtractor else {
            return Ok(());
        };
        let metrics = metrics.ok_or_else(|| {
            npe(r#"Cannot invoke "java.util.Map.keySet()" because "metrics" is null"#)
        })?;
        let live = extractor.getMetrics();
        for (key, value) in metrics.entrySet() {
            let to=live.borrow().get(key.as_ref()).ok_or_else(||npe(r#"Cannot invoke "picard.illumina.BarcodeMetric.merge(picard.illumina.BarcodeMetric)" because the return value of "java.util.Map.get(Object)" is null"#))?;
            mergeCounters(&to, value.as_ref())?;
        }
        mergeCounters(&extractor.getNoMatchMetric(), noMatch)
    }
}
fn mergeCounters(to: &MetricRef, from: Option<&MetricRef>) -> JResult<()> {
    if from.is_some_and(|v| Rc::ptr_eq(v, to)) {
        to.borrow_mut().merge_self();
        Ok(())
    } else {
        let source = from.map(|v| v.borrow());
        to.borrow_mut().merge(source.as_deref())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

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
}
