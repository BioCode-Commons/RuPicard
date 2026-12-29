//! Port of picard/illumina/BasecallsConverterBuilder.java.
#![allow(non_snake_case)]
use super::{
    barcode_extractor::BarcodeExtractor,
    basecalls_converter::{BasecallsConverter, SharedPool, TileProcessor, WriterMap},
    parser::{
        read_structure::ReadStructure,
        readers::bcl_quality_evaluation_strategy::BclQualityEvaluationStrategy as Strategy,
    },
    sorted_basecalls_converter::{CodecPrototype, OutputComparator, SortedBasecallsConverter},
    unsorted_basecalls_converter::UnsortedBasecallsConverter,
};
use ruhtsjdk::htsjdk::samtools::{SAMFileWriterImpl, util::SortingCollectionCodec};
use rupicard_jdk::java::lang::throwable::{JResult, JavaException};
use std::{
    borrow::Cow,
    cell::{Cell, RefCell},
    io::{self, Read, Write},
    ops::{Deref, DerefMut},
    path::{Path, PathBuf},
    rc::Rc,
    sync::Arc,
};

enum Lanes {
    Snapshot(Vec<i32>),
    Shared(Rc<[Cell<i32>]>),
}
impl Lanes {
    fn current(&self) -> Cow<'_, [i32]> {
        match self {
            Self::Snapshot(lanes) => Cow::Borrowed(lanes),
            Self::Shared(lanes) => Cow::Owned(lanes.iter().map(Cell::get).collect()),
        }
    }
}

pub struct BasecallsConverterBuilder<O> {
    basecallsDir: Option<PathBuf>,
    lanes: Option<Lanes>,
    readStructure: Option<ReadStructure>,
    barcodeRecordWriterMap: Option<WriterMap<O>>,
    outputRecordComparator: Option<OutputComparator<O>>,
    codecPrototype: Option<Rc<RefCell<CodecPrototype<O>>>>,
    outputRecordClass: Option<&'static str>,
    maxReadsInRamPerThread: i32,
    tmpDirs: Option<Rc<RefCell<Vec<PathBuf>>>>,
    barcodesDir: Option<PathBuf>,
    demultiplex: bool,
    numProcessors: i32,
    firstTile: Option<i32>,
    tileLimit: Option<i32>,
    bclQualityEvaluationStrategy: Option<Arc<Strategy>>,
    ignoreUnexpectedBarcodes: bool,
    applyEamssFiltering: bool,
    includeNonPfReads: bool,
    barcodeExtractor: Option<Rc<BarcodeExtractor>>,
    writerPool: Option<SharedPool>,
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
impl<O: Clone + 'static> TileProcessor for BuiltBasecallsConverter<O> {
    fn processTilesAndWritePerSampleOutputs(
        &mut self,
        keys: Option<&[Option<String>]>,
    ) -> JResult<()> {
        match self {
            Self::Sorted(s) => s.processTilesAndWritePerSampleOutputs(keys),
            Self::Unsorted(u) => u.processTilesAndWritePerSampleOutputs(keys),
        }
    }
}

// Building the converter passes the original codec reference unchanged. It
// is cloned only when an individual tile collection or merge reader requests
// one. A caller can therefore reuse the same builder without extra clones.
struct SharedPrototype<O>(Rc<RefCell<CodecPrototype<O>>>);
impl<O> Clone for SharedPrototype<O> {
    fn clone(&self) -> Self {
        Self(Rc::new(RefCell::new(self.0.borrow().clone())))
    }
}
impl<O> SortingCollectionCodec<O> for SharedPrototype<O> {
    fn setInputStream(&mut self, s: &mut dyn Read) -> io::Result<()> {
        self.0.borrow_mut().setInputStream(s)
    }
    fn setOutputStream(&mut self, s: &mut dyn Write) -> io::Result<()> {
        self.0.borrow_mut().setOutputStream(s)
    }
    fn encode(&mut self, t: &O, s: &mut dyn Write) -> io::Result<()> {
        self.0.borrow_mut().encode(t, s)
    }
    fn decode(&mut self, s: &mut dyn Read) -> io::Result<Option<O>> {
        self.0.borrow_mut().decode(s)
    }
}

impl<O> BasecallsConverterBuilder<O> {
    pub fn new(
        basecallsDir: Option<&Path>,
        lanes: Option<&[i32]>,
        readStructure: Option<&ReadStructure>,
        barcodeRecordWriterMap: Option<WriterMap<O>>,
    ) -> Self {
        Self {
            basecallsDir: basecallsDir.map(Path::to_owned),
            lanes: lanes.map(|v| Lanes::Snapshot(v.to_vec())),
            readStructure: readStructure.cloned(),
            barcodeRecordWriterMap,
            outputRecordComparator: None,
            codecPrototype: None,
            outputRecordClass: None,
            maxReadsInRamPerThread: SAMFileWriterImpl::getDefaultMaxRecordsInRam(),
            tmpDirs: Some(Rc::new(RefCell::new(vec![std::env::temp_dir()]))),
            barcodesDir: None,
            demultiplex: false,
            numProcessors: std::thread::available_parallelism().map_or(1, |p| p.get() as i32),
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
        }
    }
    /// Keep the caller's mutable lane array, as in the Java constructor.
    /// Each build reads the current lane values. Previously built converters
    /// keep their own factories. Use `new` for a snapshot of a borrowed slice.
    pub fn new_with_shared_lanes(
        basecallsDir: Option<&Path>,
        lanes: Option<Rc<[Cell<i32>]>>,
        readStructure: Option<&ReadStructure>,
        barcodeRecordWriterMap: Option<WriterMap<O>>,
    ) -> Self {
        Self {
            lanes: lanes.map(Lanes::Shared),
            ..Self::new(basecallsDir, None, readStructure, barcodeRecordWriterMap)
        }
    }

    pub fn withSorting(
        &mut self,
        outputRecordComparator: Option<OutputComparator<O>>,
        codecPrototype: Option<CodecPrototype<O>>,
        outputRecordClass: Option<&'static str>,
        tmpDirs: Option<Vec<PathBuf>>,
    ) -> JResult<&mut Self> {
        self.with_sorting_shared_tmp_dirs(
            outputRecordComparator,
            codecPrototype,
            outputRecordClass,
            tmpDirs.map(|dirs| Rc::new(RefCell::new(dirs))),
        )
    }

    /// Keep the Java list identity across builds and tile processing.
    /// The list is read when each sorting collection is created, after the
    /// codec is cloned. Do not hold a mutable borrow while processing tiles.
    pub fn with_sorting_shared_tmp_dirs(
        &mut self,
        outputRecordComparator: Option<OutputComparator<O>>,
        codecPrototype: Option<CodecPrototype<O>>,
        outputRecordClass: Option<&'static str>,
        tmpDirs: Option<Rc<RefCell<Vec<PathBuf>>>>,
    ) -> JResult<&mut Self> {
        if outputRecordComparator.is_none()
            || codecPrototype.is_none()
            || outputRecordClass.is_none()
        {
            return Err(JavaException{class:"picard.PicardException",message:Some("outputRecordComparator, codecPrototype and outputRecordClasse can not be null.".into())});
        }
        self.outputRecordComparator = outputRecordComparator;
        self.codecPrototype = codecPrototype.map(|c| Rc::new(RefCell::new(c)));
        self.outputRecordClass = outputRecordClass;
        self.tmpDirs = tmpDirs;
        Ok(self)
    }
    pub fn build(&self) -> JResult<BuiltBasecallsConverter<O>>
    where
        O: Clone + 'static,
    {
        let lanes = self.lanes.as_ref().map(Lanes::current);
        if let (Some(cmp), Some(codec), Some(class), Some(dirs)) = (
            &self.outputRecordComparator,
            &self.codecPrototype,
            self.outputRecordClass,
            &self.tmpDirs,
        ) {
            Ok(BuiltBasecallsConverter::Sorted(Box::new(
                SortedBasecallsConverter::new(
                    self.basecallsDir.as_deref(),
                    self.barcodesDir.as_deref(),
                    lanes.as_deref(),
                    self.readStructure.as_ref(),
                    self.barcodeRecordWriterMap.clone(),
                    self.demultiplex,
                    self.maxReadsInRamPerThread,
                    None,
                    self.numProcessors,
                    self.firstTile,
                    self.tileLimit,
                    Some(cmp.clone()),
                    Some(CodecPrototype::new(SharedPrototype(codec.clone()))),
                    Some(class),
                    self.bclQualityEvaluationStrategy.clone(),
                    self.ignoreUnexpectedBarcodes,
                    self.applyEamssFiltering,
                    self.includeNonPfReads,
                    self.writerPool.clone(),
                    self.barcodeExtractor.clone(),
                )?
                .with_shared_tmp_dirs(dirs.clone()),
            )))
        } else {
            Ok(BuiltBasecallsConverter::Unsorted(Box::new(
                UnsortedBasecallsConverter::new(
                    self.basecallsDir.as_deref(),
                    self.barcodesDir.as_deref(),
                    lanes.as_deref(),
                    self.readStructure.as_ref(),
                    self.barcodeRecordWriterMap.clone(),
                    self.demultiplex,
                    self.firstTile,
                    self.tileLimit,
                    self.bclQualityEvaluationStrategy.clone(),
                    self.ignoreUnexpectedBarcodes,
                    self.applyEamssFiltering,
                    self.includeNonPfReads,
                    self.writerPool.clone(),
                    self.barcodeExtractor.clone(),
                    Some(self.numProcessors),
                )?,
            )))
        }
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
            return Err(JavaException {
                class: "java.lang.ArithmeticException",
                message: Some("/ by zero".into()),
            });
        }
        self.maxReadsInRamPerThread = maxReadsInRam.wrapping_div(self.numProcessors).max(1);
        Ok(self)
    }
    pub fn withAsyncWriterPool(&mut self, v: Option<SharedPool>) -> &mut Self {
        self.writerPool = v;
        self
    }
    pub fn withBarcodeExtractor(&mut self, v: Option<Rc<BarcodeExtractor>>) -> &mut Self {
        self.barcodeExtractor = v;
        self
    }
}
