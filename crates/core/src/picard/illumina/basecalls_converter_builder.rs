//! Port of picard/illumina/BasecallsConverterBuilder.java.
#![allow(non_snake_case)]
use super::{
    barcode_extractor::BarcodeExtractor,
    basecalls_converter::{BasecallsConverter, Outcome, TileProcessor, WriterMap, WriterThreads},
    parser::{
        read_structure::ReadStructure,
        readers::bcl_quality_evaluation_strategy::BclQualityEvaluationStrategy as Strategy,
    },
    sorted_basecalls_converter::{CodecPrototype, OutputComparator, SortedBasecallsConverter},
    unsorted_basecalls_converter::UnsortedBasecallsConverter,
};
use crate::helpers::exceptions;
use ruhtsjdk::htsjdk::samtools::SAMFileWriterImpl;
use ruhtsjdk::htsjdk::samtools::util::parallelism::java_processors;
use rupicard_jdk::java::lang::throwable::JResult;
use std::{
    ops::{Deref, DerefMut},
    path::{Path, PathBuf},
    sync::Arc,
};

pub struct BasecallsConverterBuilder<O> {
    basecallsDir: Option<PathBuf>,
    lanes: Option<Vec<i32>>,
    readStructure: Option<ReadStructure>,
    barcodeRecordWriterMap: WriterMap<O>,
    outputRecordComparator: Option<OutputComparator<O>>,
    codecPrototype: Option<CodecPrototype<O>>,
    maxReadsInRamPerThread: i32,
    tmpDirs: Vec<PathBuf>,
    barcodesDir: Option<PathBuf>,
    demultiplex: bool,
    numProcessors: i32,
    firstTile: Option<i32>,
    tileLimit: Option<i32>,
    bclQualityEvaluationStrategy: Option<Arc<Strategy>>,
    ignoreUnexpectedBarcodes: bool,
    applyEamssFiltering: bool,
    includeNonPfReads: bool,
    barcodeExtractor: Option<Arc<BarcodeExtractor>>,
    writerPool: Option<WriterThreads<O>>,
    writerThreads: Option<WriterThreads<O>>,
}

/// A built converter retains all the common fields and the concrete dispatch.
pub enum BuiltBasecallsConverter<O> {
    Sorted(Box<SortedBasecallsConverter<O>>),
    Unsorted(Box<UnsortedBasecallsConverter<O>>),
}
impl<O> Deref for BuiltBasecallsConverter<O> {
    type Target = BasecallsConverter<O>;
    fn deref(&self) -> &Self::Target {
        match self {
            Self::Sorted(s) => &s.base,
            Self::Unsorted(u) => &u.base,
        }
    }
}
impl<O> DerefMut for BuiltBasecallsConverter<O> {
    fn deref_mut(&mut self) -> &mut Self::Target {
        match self {
            Self::Sorted(s) => &mut s.base,
            Self::Unsorted(u) => &mut u.base,
        }
    }
}
impl<O: Clone + Send + 'static> TileProcessor for BuiltBasecallsConverter<O> {
    fn processTilesAndWritePerSampleOutputs(&mut self) -> Outcome {
        match self {
            Self::Sorted(s) => s.processTilesAndWritePerSampleOutputs(),
            Self::Unsorted(u) => u.processTilesAndWritePerSampleOutputs(),
        }
    }
}

impl<O> BasecallsConverterBuilder<O> {
    // Equivalence: EQP-TILE-WRITERS
    pub fn new(
        basecallsDir: Option<&Path>,
        lanes: Option<&[i32]>,
        readStructure: Option<&ReadStructure>,
        barcodeRecordWriterMap: WriterMap<O>,
    ) -> Self {
        Self {
            basecallsDir: basecallsDir.map(Path::to_owned),
            lanes: lanes.map(<[_]>::to_vec),
            readStructure: readStructure.cloned(),
            barcodeRecordWriterMap,
            outputRecordComparator: None,
            codecPrototype: None,
            maxReadsInRamPerThread: SAMFileWriterImpl::getDefaultMaxRecordsInRam(),
            tmpDirs: vec![std::env::temp_dir()],
            barcodesDir: None,
            demultiplex: false,
            numProcessors: java_processors() as i32,
            firstTile: None,
            tileLimit: None,
            bclQualityEvaluationStrategy: Some(Arc::new(Strategy::new(
                Strategy::ILLUMINA_ALLEGED_MINIMUM_QUALITY,
            ))),
            ignoreUnexpectedBarcodes: false,
            applyEamssFiltering: false,
            includeNonPfReads: false,
            barcodeExtractor: None,
            writerPool: None,
            writerThreads: None,
        }
    }
    pub fn withSorting(
        &mut self,
        outputRecordComparator: OutputComparator<O>,
        codecPrototype: CodecPrototype<O>,
        tmpDirs: Vec<PathBuf>,
    ) -> &mut Self {
        self.outputRecordComparator = Some(outputRecordComparator);
        self.codecPrototype = Some(codecPrototype);
        self.tmpDirs = tmpDirs;
        self
    }
    pub fn build(self) -> Outcome<BuiltBasecallsConverter<O>>
    where
        O: Clone + Send + 'static,
    {
        let base = BasecallsConverter::new(
            self.basecallsDir.as_deref(),
            self.barcodesDir.as_deref(),
            self.lanes.as_deref(),
            self.readStructure.as_ref(),
            self.barcodeRecordWriterMap,
            self.demultiplex,
            self.firstTile,
            self.tileLimit,
            self.bclQualityEvaluationStrategy,
            self.ignoreUnexpectedBarcodes,
            self.applyEamssFiltering,
            self.includeNonPfReads,
            self.writerPool,
            self.writerThreads,
            self.barcodeExtractor,
        )?;
        let (Some(comparator), Some(codec)) = (self.outputRecordComparator, self.codecPrototype)
        else {
            let (threads, records) = (self.numProcessors, self.maxReadsInRamPerThread);
            let converter = UnsortedBasecallsConverter::new(base, threads, records);
            return Ok(BuiltBasecallsConverter::Unsorted(Box::new(converter)));
        };
        let converter = SortedBasecallsConverter::new(
            base,
            self.maxReadsInRamPerThread,
            self.tmpDirs,
            self.numProcessors,
            comparator,
            codec,
        )?;
        Ok(BuiltBasecallsConverter::Sorted(Box::new(converter)))
    }
    pub fn withIgnoreUnexpectedBarcodes(&mut self, v: bool) -> &mut Self {
        self.ignoreUnexpectedBarcodes = v;
        self
    }
    pub fn withApplyEamssFiltering(&mut self, v: bool) -> &mut Self {
        self.applyEamssFiltering = v;
        self
    }
    pub fn withIncludeNonPfReads(&mut self, v: bool) -> &mut Self {
        self.includeNonPfReads = v;
        self
    }
    pub fn withBclQualityEvaluationStrategy(&mut self, v: Option<Arc<Strategy>>) -> &mut Self {
        self.bclQualityEvaluationStrategy = v;
        self
    }
    pub fn tileLimit(&mut self, v: Option<i32>) -> &mut Self {
        self.tileLimit = v;
        self
    }
    pub fn firstTile(&mut self, v: Option<i32>) -> &mut Self {
        self.firstTile = v;
        self
    }
    pub fn numProcessors(&mut self, v: i32) -> &mut Self {
        self.numProcessors = v;
        self
    }
    pub fn withDemultiplex(&mut self, v: bool) -> &mut Self {
        self.demultiplex = v;
        self
    }
    pub fn withBarcodesDir(&mut self, v: Option<&Path>) -> &mut Self {
        self.barcodesDir = v.map(Path::to_owned);
        self
    }
    pub fn withMaxRecordsInRam(&mut self, maxReadsInRam: i32) -> JResult<&mut Self> {
        // Java divides immediately using the current processor count. The setter for
        // numProcessors does not recompute this budget or normalize negative counts.
        if self.numProcessors == 0 {
            return Err(exceptions::error(
                "java.lang.ArithmeticException",
                "/ by zero",
            ));
        }
        self.maxReadsInRamPerThread = maxReadsInRam.wrapping_div(self.numProcessors).max(1);
        Ok(self)
    }
    /// The threads that the writers of the map live on, in the place of Picard's pool.
    pub fn withAsyncWriterPool(&mut self, v: WriterThreads<O>) -> &mut Self {
        self.writerPool = Some(v);
        self
    }
    /// The threads that the writers of the map live on where Picard has no pool.
    pub fn withWriterThreads(&mut self, v: WriterThreads<O>) -> &mut Self {
        self.writerThreads = Some(v);
        self
    }
    pub fn withBarcodeExtractor(&mut self, v: Option<Arc<BarcodeExtractor>>) -> &mut Self {
        self.barcodeExtractor = v;
        self
    }
}
