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

pub const DATA_TYPES_WITH_BARCODE: [Option<Data>; 5] = [
    Some(Data::BaseCalls),
    Some(Data::QualityScores),
    Some(Data::Position),
    Some(Data::PF),
    Some(Data::Barcodes),
];
pub const DATA_TYPES_WITHOUT_BARCODE: [Option<Data>; 4] = [
    Some(Data::BaseCalls),
    Some(Data::QualityScores),
    Some(Data::Position),
    Some(Data::PF),
];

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
        let writers: Vec<_> = map.borrow().iter().map(|(_, w)| w.clone()).collect();
        for writer in writers {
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
    ) -> JResult<&'static [Option<Data>]> {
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
