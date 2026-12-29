//! Port of picard/illumina/IlluminaBasecallsToFastq.java.
#![allow(non_snake_case, non_camel_case_types)]
use super::{
    basecalls_converter::{
        BufferedOutput, ClusterDataConverter, ConvertedClusterDataWriter, OpenWriter, Outcome,
        TileProcessor, Turn, WriterMap, WriterThreads, cut_files, thrown, writer_threads,
    },
    basecalls_converter_builder::{BasecallsConverterBuilder, BuiltBasecallsConverter},
    custom_adapter_pair::CustomAdapterPair,
    extract_barcodes_program::ExtractBarcodesProgram,
    extract_illumina_barcodes::{missing_params, unboxed},
    parser::{
        cluster_data::ClusterData, read_data::ReadData, read_structure::ReadStructure,
        read_type::ReadType,
    },
    sorted_basecalls_converter::CodecPrototype,
};
use crate::helpers::paths::absolute_path;
use crate::helpers::{
    exceptions::{self, caused, picard_error},
    hts_records::output_uri,
    lifecycle,
};
use crate::picard::{
    cmdline::command_line_program::NativeResult,
    fastq::{
        casava18_read_name_encoder::Casava18ReadNameEncoder,
        illumina_read_name_encoder::IlluminaReadNameEncoder, read_name_encoder::ReadNameEncoder,
    },
    util::{
        adapter_marker::AdapterMarker, clipping_utility::AdapterRef,
        illumina_util::IlluminaAdapterId,
        tabbed_text_file_with_header_parser::TabbedTextFileWithHeaderParser as Sheet,
    },
};
use ruhtsjdk::htsjdk::samtools::util::parallelism::java_processors;
use ruhtsjdk::htsjdk::{
    io::{AsyncWriterPool, Writer, WriterError, WriterQueue},
    samtools::{
        Defaults, SAMUtils,
        util::{
            BlockCompressedOutputStream, IOUtil, IOUtilError, Md5CalculatingOutputStream,
            TrimmingUtil,
        },
    },
};
use rupicard_jdk::java::{
    lang::{
        j_str::JStr,
        throwable::{JResult, JavaException},
    },
    util::hash_map::JavaHashMap,
};
use std::{
    cell::RefCell,
    cmp::Ordering,
    collections::HashSet,
    fs::File,
    io::{self, BufWriter, Write},
    path::{Path, PathBuf},
    rc::Rc,
    sync::Arc,
};

const CLASS: &str = "IlluminaBasecallsToFastq";
type Encoder = Arc<dyn ReadNameEncoder + Send + Sync>;
fn file_error(e: IOUtilError) -> JavaException {
    exceptions::error(e.className(), e.getMessage())
}
#[derive(Copy, Clone, Debug, PartialEq, Eq)]
pub enum ReadNameFormat {
    CASAVA_1_8,
    ILLUMINA,
}
impl ReadNameFormat {
    pub const VALUES: [Self; 2] = [Self::CASAVA_1_8, Self::ILLUMINA];
    pub const fn name(self) -> &'static str {
        match self {
            Self::CASAVA_1_8 => "CASAVA_1_8",
            Self::ILLUMINA => "ILLUMINA",
        }
    }
}
pub struct IlluminaBasecallsToFastq {
    pub args: ExtractBarcodesProgram,
    pub BARCODES_DIR: Option<PathBuf>,
    pub OUTPUT_PREFIX: Option<PathBuf>,
    pub RUN_BARCODE: Option<String>,
    pub MACHINE_NAME: Option<String>,
    pub FLOWCELL_BARCODE: Option<String>,
    pub MULTIPLEX_PARAMS: Option<String>,
    pub ADAPTERS_TO_CHECK: Vec<IlluminaAdapterId>,
    pub FIVE_PRIME_ADAPTER: Option<String>,
    pub THREE_PRIME_ADAPTER: Option<String>,
    pub NUM_PROCESSORS: Option<i32>,
    pub FIRST_TILE: Option<i32>,
    pub TILE_LIMIT: Option<i32>,
    pub APPLY_EAMSS_FILTER: bool,
    pub SORT: Option<bool>,
    pub MAX_READS_IN_RAM_PER_TILE: i32,
    pub INCLUDE_NON_PF_READS: bool,
    pub IGNORE_UNEXPECTED_BARCODES: bool,
    pub READ_NAME_FORMAT: Option<ReadNameFormat>,
    pub MATCH_BARCODES_INLINE: Option<bool>,
    pub TRIMMING_QUALITY: Option<i32>,
    pub MIN_TRIMMED_LENGTH: Option<i32>,
    pub TMP_DIR: Vec<PathBuf>,
    pub MAX_RECORDS_IN_RAM: Option<i32>,
    pub COMPRESSION_LEVEL: i32,
    converter: Option<BuiltBasecallsConverter<ClusterData>>,
    encoder: Option<Encoder>,
    adapters: Vec<Option<AdapterRef>>,
}
impl Default for IlluminaBasecallsToFastq {
    fn default() -> Self {
        Self {
            args: ExtractBarcodesProgram::default(),
            BARCODES_DIR: None,
            OUTPUT_PREFIX: None,
            RUN_BARCODE: None,
            MACHINE_NAME: None,
            FLOWCELL_BARCODE: None,
            MULTIPLEX_PARAMS: None,
            ADAPTERS_TO_CHECK: Vec::new(),
            FIVE_PRIME_ADAPTER: None,
            THREE_PRIME_ADAPTER: None,
            NUM_PROCESSORS: Some(0),
            FIRST_TILE: None,
            TILE_LIMIT: None,
            APPLY_EAMSS_FILTER: true,
            SORT: Some(true),
            MAX_READS_IN_RAM_PER_TILE: -1,
            INCLUDE_NON_PF_READS: true,
            IGNORE_UNEXPECTED_BARCODES: false,
            READ_NAME_FORMAT: Some(ReadNameFormat::CASAVA_1_8),
            MATCH_BARCODES_INLINE: Some(false),
            TRIMMING_QUALITY: None,
            MIN_TRIMMED_LENGTH: Some(20),
            TMP_DIR: vec![],
            MAX_RECORDS_IN_RAM: Some(500000),
            COMPRESSION_LEVEL: 5,
            converter: None,
            encoder: None,
            adapters: Vec::new(),
        }
    }
}
impl IlluminaBasecallsToFastq {
    pub fn doWork(&mut self) -> NativeResult<i32> {
        self.initialize()?;
        if let Err(e) = self
            .converter
            .as_mut()
            .unwrap()
            .processTilesAndWritePerSampleOutputs()
        {
            if exceptions::is_subclass(e.class(), "java.io.IOException") {
                return Err(caused(picard_error("Error converting basecalls to Fastq."), e).into());
            }
            return Err(e.into());
        }
        if self.args.METRICS_FILE.is_some() && self.MATCH_BARCODES_INLINE == Some(true) {
            let no_match = self
                .args
                .noMatchMetric
                .as_ref()
                .ok_or("java.lang.NullPointerException")?;
            ExtractBarcodesProgram::finalizeMetrics(&self.args.barcodeToMetrics, no_match);
            self.args.outputMetrics()?;
        }
        Ok(0)
    }
    pub fn customCommandLineValidation(&mut self) -> NativeResult<Option<Vec<String>>> {
        if self.args.INPUT_PARAMS_FILE.is_none() {
            self.args.INPUT_PARAMS_FILE = self.MULTIPLEX_PARAMS.clone();
        }
        let mut errors = Vec::new();
        IOUtil::assertDirectoryIsReadableNullable(
            self.args.BASECALLS_DIR.as_deref().map(Path::new),
        )
        .map_err(file_error)?;
        if let Some(p) = &self.BARCODES_DIR {
            IOUtil::assertDirectoryIsReadable(p).map_err(file_error)?;
        }
        let mut processors = self
            .NUM_PROCESSORS
            .ok_or_else(|| unboxed("NUM_PROCESSORS"))?;
        if processors <= 0 {
            processors = processors.wrapping_add(java_processors() as i32);
            self.NUM_PROCESSORS = Some(processors);
        }
        // The threads of `WriterThreads` take the place of this pool. It still
        // decides which numbers of processors are valid.
        AsyncWriterPool::withThreads(processors).map_err(thrown)?;
        if self.MAX_READS_IN_RAM_PER_TILE != -1 {
            let log = lifecycle::log(CLASS);
            log.warn(["Setting deprecated parameter `MAX_READS_IN_RAM_PER_TILE` use ` MAX_RECORDS_IN_RAM` instead"]);
            self.MAX_RECORDS_IN_RAM = Some(self.MAX_READS_IN_RAM_PER_TILE.wrapping_mul(processors));
        }
        if self.READ_NAME_FORMAT == Some(ReadNameFormat::CASAVA_1_8) {
            if self.MACHINE_NAME.is_none() {
                errors.push(
                    "MACHINE_NAME is required when using Casava1.8-style read name headers."
                        .to_owned(),
                );
            }
            if self.FLOWCELL_BARCODE.is_none() {
                errors.push(
                    "FLOWCELL_BARCODE is required when using Casava1.8-style read name headers."
                        .to_owned(),
                );
            }
        }
        if self.FIVE_PRIME_ADAPTER.is_some() != self.THREE_PRIME_ADAPTER.is_some() {
            errors.push("THREE_PRIME_ADAPTER and FIVE_PRIME_ADAPTER must either both be null or both be set.".to_owned());
        }
        let rest = self.args.customCommandLineValidation()?;
        Ok(self.args.collectErrorMessages(&mut errors, Some(&rest)))
    }
    fn initialize(&mut self) -> NativeResult<()> {
        self.adapters = self
            .ADAPTERS_TO_CHECK
            .iter()
            .map(|a| Some(AdapterRef::Illumina(*a)))
            .collect();
        if let (Some(a), Some(b)) = (&self.FIVE_PRIME_ADAPTER, &self.THREE_PRIME_ADAPTER) {
            let custom =
                CustomAdapterPair::new(Some(JStr::from(a.as_str())), Some(JStr::from(b.as_str())))?;
            self.adapters
                .push(Some(AdapterRef::Other(Rc::new(RefCell::new(custom)))));
        }
        let format = self
            .READ_NAME_FORMAT
            .ok_or_else(|| exceptions::null(r#"Cannot invoke "picard.illumina.IlluminaBasecallsToFastq$ReadNameFormat.ordinal()" because "this.READ_NAME_FORMAT" is null"#))?;
        let encoder: Encoder = match format {
            ReadNameFormat::CASAVA_1_8 => Arc::new(Casava18ReadNameEncoder::new(
                self.MACHINE_NAME.as_deref(),
                self.RUN_BARCODE.as_deref(),
                self.FLOWCELL_BARCODE.as_deref(),
            )),
            ReadNameFormat::ILLUMINA => {
                Arc::new(IlluminaReadNameEncoder::new(self.RUN_BARCODE.as_deref()))
            }
        };
        self.encoder = Some(encoder);
        self.args.inputReadStructure =
            Some(ReadStructure::parse(self.args.READ_STRUCTURE.as_deref())?);
        if let Some(p) = &self.MULTIPLEX_PARAMS {
            IOUtil::assertFileIsReadable(p).map_err(file_error)?;
        }
        let demux = self.OUTPUT_PREFIX.is_none();
        let processors = self
            .NUM_PROCESSORS
            .ok_or_else(|| unboxed("NUM_PROCESSORS"))?;
        // SORT determines the thread budget, but Picard only unboxes it after opening files.
        let mut threads = WriterThreads::new(writer_threads(processors, self.SORT == Some(true)));
        let writers = if let Some(prefix) = &self.OUTPUT_PREFIX {
            let open = self.buildWriter(prefix, 1)?;
            let mut writers = WriterMap::default();
            writers.push(None, threads.open(open).map_err(thrown)?);
            writers
        } else {
            self.populateWritersFromMultiplexParams(&mut threads)?
        };
        let mut builder = BasecallsConverterBuilder::new(
            self.args.BASECALLS_DIR.as_deref().map(Path::new),
            Some(self.args.lanes_for_stream()?),
            self.args.inputReadStructure.as_ref(),
            writers,
        );
        builder
            .withBarcodesDir(self.BARCODES_DIR.as_deref())
            .withDemultiplex(demux)
            .numProcessors(processors)
            .firstTile(self.FIRST_TILE)
            .tileLimit(self.TILE_LIMIT)
            .withMaxRecordsInRam(self.maxRecordsInRam()?)?
            .withApplyEamssFiltering(self.APPLY_EAMSS_FILTER)
            .withIncludeNonPfReads(self.INCLUDE_NON_PF_READS)
            .withIgnoreUnexpectedBarcodes(self.IGNORE_UNEXPECTED_BARCODES)
            .withBclQualityEvaluationStrategy(Some(self.args.bclQualityEvaluationStrategy.clone()))
            .withAsyncWriterPool(threads);
        let inline = self
            .MATCH_BARCODES_INLINE
            .ok_or_else(|| unboxed("MATCH_BARCODES_INLINE"))?;
        if inline && demux {
            builder
                .withBarcodeExtractor(Some(Arc::new(self.args.createBarcodeExtractor()?)))
                .withBarcodesDir(None);
        } else {
            builder.withBarcodesDir(
                self.BARCODES_DIR
                    .as_deref()
                    .or_else(|| self.args.BASECALLS_DIR.as_deref().map(Path::new)),
            );
        }
        if self.SORT.ok_or_else(|| unboxed("SORT"))? {
            let cmp = ClusterDataQueryNameComparator::new();
            builder.withSorting(
                Arc::new(move |a, b| cmp.compare(a, b)),
                CodecPrototype::new(ClusterDataCodec::default()),
                self.TMP_DIR.clone(),
            );
        }
        let mut converter = builder.build()?;
        converter.setConverter(Some(Arc::new(NoOpClusterConverter)));
        self.converter = Some(converter);
        let structure = self.args.inputReadStructure.as_ref().expect("set above");
        let structure = structure.to_string_java()?;
        lifecycle::log(CLASS).info([format!("READ STRUCTURE IS {structure}")]);
        Ok(())
    }
    fn assertExpectedColumns(
        &self,
        actual: &[Option<String>],
        expected: &[String],
    ) -> NativeResult<()> {
        let absent = expected
            .iter()
            .filter(|&e| !actual.iter().flatten().any(|v| v == e))
            .cloned()
            .collect::<Vec<_>>();
        if !absent.is_empty() {
            let p = absolute_path(self.MULTIPLEX_PARAMS.as_ref().unwrap().as_ref());
            return Err(exceptions::error(
                "picard.PicardException",
                format!(
                    "MULTIPLEX_PARAMS file {} is missing the following columns: {}.",
                    p.display(),
                    absent.join(", ")
                ),
            )
            .into());
        }
        Ok(())
    }
    // Equivalence: EQP-FAILED-CONVERSIONS
    fn populateWritersFromMultiplexParams(
        &self,
        threads: &mut WriterThreads<ClusterData>,
    ) -> NativeResult<WriterMap<ClusterData>> {
        let file = self
            .MULTIPLEX_PARAMS
            .as_deref()
            .ok_or_else(missing_params)?;
        let p = Sheet::file(file)?;
        let mut expected = vec!["OUTPUT_PREFIX".to_string()];
        let n = self
            .args
            .inputReadStructure
            .as_ref()
            .unwrap()
            .sample_barcodes
            .length();
        expected.extend((1..=n).map(|i| format!("BARCODE_{i}")));
        self.assertExpectedColumns(&p.columnLabelsList(), &expected)?;
        let mut rows = vec![];
        let iter = p.iterator()?;
        while iter.hasNext()? {
            rows.push(iter.next()?);
        }
        let mut seen = HashSet::new();
        let mut writers = JavaHashMap::with_initial_capacity_and_load_factor(1, 0.5)
            .expect("the arguments are not negative");
        for row in &rows {
            let parts = expected[1..]
                .iter()
                .map(|s| row.getField(s.as_str()))
                .collect::<Result<Vec<_>, _>>()?;
            let key = if parts.is_empty() || parts.contains(&Some("N")) {
                None
            } else {
                Some(
                    parts
                        .into_iter()
                        .map(|v| v.unwrap_or("null"))
                        .collect::<String>(),
                )
            };
            if !seen.insert(key.clone()) {
                return Err(exceptions::error(
                    "picard.PicardException",
                    format!(
                        "Row for barcode {} appears more than once in MULTIPLEX_PARAMS file {file}",
                        key.as_deref().unwrap_or("null")
                    ),
                )
                .into());
            }
            let prefix = row
                .getField("OUTPUT_PREFIX")?
                .ok_or("java.lang.NullPointerException")?;
            let open = self.buildWriter(Path::new(prefix), rows.len() as i32)?;
            writers.put(key, threads.open(open).map_err(thrown)?);
        }
        if seen.is_empty() {
            return Err(exceptions::error(
                "picard.PicardException",
                format!("MULTIPLEX_PARAMS file {file} does have any data rows."),
            )
            .into());
        }
        p.close();
        // Picard writes and closes the outputs in the order of its map.
        let mut ordered = WriterMap::default();
        for (key, writer) in writers {
            ordered.push(key, writer);
        }
        Ok(ordered)
    }
    // Equivalence: EQP-TILE-WRITERS
    fn buildWriter(&self, prefix: &Path, samples: i32) -> NativeResult<OpenWriter<ClusterData>> {
        let full = IOUtil::absolutePath(prefix)?;
        let dir = full.parent().ok_or("java.lang.NullPointerException")?;
        IOUtil::assertDirectoryIsWritable(dir).map_err(file_error)?;
        let name = prefix.file_name().unwrap_or_default().to_string_lossy();
        let suffix = if self.args.COMPRESS_OUTPUTS {
            "fastq.gz"
        } else {
            "fastq"
        };
        let structure = self.args.inputReadStructure.as_ref().unwrap();
        let lengths = [
            structure.templates.length(),
            structure.sample_barcodes.length(),
            structure.molecular_barcode.length(),
        ];
        let mut paths = Vec::new();
        for (kind, n) in ["", "barcode_", "index_"].into_iter().zip(lengths) {
            paths.extend(Self::writeFileWithFormat(dir, kind, &name, suffix, n));
        }
        let capacity = (self.maxRecordsInRam()? / 2)
            .checked_div(samples)
            .ok_or_else(|| exceptions::error("java.lang.ArithmeticException", "/ by zero"))?;
        let marker = if self.adapters.is_empty() {
            None
        } else {
            Some(AdapterMarker::new(Some(&self.adapters))?)
        };
        let encoder = self
            .encoder
            .clone()
            .ok_or("java.lang.NullPointerException")?;
        let trimming = (self.TRIMMING_QUALITY, self.MIN_TRIMMED_LENGTH);
        let level = self.COMPRESSION_LEVEL;
        Ok(OpenWriter::new(paths.clone(), move || {
            let writer =
                ClusterToFastqWriter::new(paths, lengths, encoder, level, trimming, marker)?;
            // Picard queues the clusters for its writer pool. Here the writer
            // gets whole tiles, but the limits of that queue remain.
            WriterQueue::<ClusterData>::bounded(capacity)?;
            let threshold = capacity / 2;
            if threshold < 1 {
                return Err(WriterError::new(
                    "java.lang.IllegalArgumentException",
                    format!("writeThreshold must be >= 1: {threshold}"),
                ));
            }
            Ok(Box::new(PooledWriter::new(writer, threshold)))
        }))
    }
    fn maxRecordsInRam(&self) -> JResult<i32> {
        self.MAX_RECORDS_IN_RAM
            .ok_or_else(|| unboxed("MAX_RECORDS_IN_RAM"))
    }
    fn writeFileWithFormat(
        dir: &Path,
        kind: &str,
        name: &str,
        suffix: &str,
        n: i32,
    ) -> Vec<PathBuf> {
        (1..=n)
            .map(|i| dir.join(format!("{name}.{kind}{i}.{suffix}")))
            .collect()
    }
}
struct NoOpClusterConverter;
impl ClusterDataConverter<ClusterData> for NoOpClusterConverter {
    fn convertClusterToOutputRecord(
        &self,
        cluster: ClusterData,
        _turn: &Turn,
        _settle: &mut dyn FnMut() -> Outcome,
    ) -> Outcome<ClusterData> {
        Ok(cluster)
    }
}
/// Dropping an output without `finish` leaves an incomplete file, as Java does.
trait FastqOutput: Write {
    fn finish(&mut self) -> io::Result<()>;
    /// Write a record. Picard writes each of its `parts`, which are given by their
    /// ends, on its own. This matters where a full buffer is cut.
    fn write_record(&mut self, record: &[u8], _parts: &[usize]) -> io::Result<()> {
        self.write_all(record)
    }
}
impl<W: Write> FastqOutput for BufferedOutput<W> {
    fn finish(&mut self) -> io::Result<()> {
        self.flush()
    }
    // Equivalence: EQP-FAILED-CONVERSIONS
    fn write_record(&mut self, record: &[u8], parts: &[usize]) -> io::Result<()> {
        if record.len() <= self.room() {
            return self.write_all(record);
        }
        let mut start = 0;
        for &end in parts {
            self.write_all(&record[start..end])?;
            start = end;
        }
        Ok(())
    }
}
impl FastqOutput for BlockCompressedOutputStream<'static> {
    fn finish(&mut self) -> io::Result<()> {
        self.close()
    }
}
impl FastqOutput for Md5CalculatingOutputStream<Box<dyn FastqOutput>> {
    fn finish(&mut self) -> io::Result<()> {
        self.close()
    }
}
struct ClusterToFastqWriter {
    encoder: Encoder,
    /// The numbers of template, sample barcode and molecular barcode files.
    limits: [i32; 3],
    /// All files in this order.
    files: Vec<PathBuf>,
    output: Vec<Box<dyn FastqOutput>>,
    trimmingQuality: Option<i32>,
    minimum: Option<i32>,
    marker: Option<AdapterMarker>,
}
fn as_writer(e: JavaException) -> WriterError {
    match e.message {
        Some(msg) => WriterError::new(e.class, msg.to_string()),
        None => WriterError::withoutMessage(e.class),
    }
}
fn null() -> WriterError {
    WriterError::withoutMessage("java.lang.NullPointerException")
}
/// `new RuntimeIOException(e)`.
fn write_error(e: io::Error) -> WriterError {
    let cause = WriterError::from(e);
    let text = cause.qualifiedMessage();
    WriterError::withCause("htsjdk.samtools.util.RuntimeIOException", text, cause)
}
impl ClusterToFastqWriter {
    fn new(
        files: Vec<PathBuf>,
        limits: [i32; 3],
        encoder: Encoder,
        level: i32,
        (trimmingQuality, minimum): (Option<i32>, Option<i32>),
        marker: Option<AdapterMarker>,
    ) -> Result<Self, WriterError> {
        let output = files.iter().map(|path| Self::makeWriter(path, level));
        Ok(Self {
            encoder,
            limits,
            output: output.collect::<Result<_, _>>()?,
            files,
            trimmingQuality,
            minimum,
            marker,
        })
    }
    fn makeWriter(path: &Path, level: i32) -> Result<Box<dyn FastqOutput>, WriterError> {
        let name = path.to_string_lossy();
        let fail = |cause| {
            let text = format!("Error opening file: {}", output_uri(&name));
            WriterError::withCause("htsjdk.samtools.util.RuntimeIOException", text, cause)
        };
        let f = File::create(path).map_err(|e| fail(as_writer(exceptions::nio_file(&name, &e))))?;
        let out: Box<dyn FastqOutput> = if IOUtil::hasGzipFileExtension(path) {
            Box::new(
                BlockCompressedOutputStream::withCompressionLevel(f, None, level)
                    .map_err(|e| fail(e.into()))?,
            )
        } else {
            Box::new(BufferedOutput::new(BufWriter::with_capacity(
                Defaults::BUFFER_SIZE as usize,
                f,
            )))
        };
        if Defaults::CREATE_MD5 {
            let mut digest = path.as_os_str().to_owned();
            digest.push(".md5");
            return Ok(Box::new(Md5CalculatingOutputStream::withCloseAction(
                out,
                Some(Path::new(&digest)),
                |w| w.finish(),
            )));
        }
        Ok(out)
    }
    fn trimRead(&self, read: &mut ReadData, template: i32) -> Result<(), WriterError> {
        if self.trimmingQuality.is_none() && self.marker.is_none() {
            return Ok(());
        }
        // Arrays.copyOfRange pads a shorter read with zeros.
        let trim = |read: &mut ReadData, index: i32| {
            let minimum = self
                .minimum
                .ok_or_else(|| as_writer(unboxed("this$0.MIN_TRIMMED_LENGTH")))?;
            let (Some(bases), Some(quals)) = read.arrays_mut() else {
                return Err(as_writer(exceptions::null(
                    r#"Cannot read the array length because "original" is null"#,
                )));
            };
            let length = index.max(minimum) as usize;
            quals.resize(length, 0);
            bases.resize(length, 0);
            Ok(())
        };
        if let Some(q) = self.trimmingQuality {
            let scores = read.get_qualities().ok_or_else(|| {
                as_writer(exceptions::null(
                    r#"Cannot read the array length because "quals" is null"#,
                ))
            })?;
            let index = TrimmingUtil::findQualityTrimPoint(scores, q);
            trim(read, index)?;
        }
        if let Some(marker) = &self.marker {
            let pair = marker
                .findAdapterPairAndIndexForSingleRead(read.get_bases(), template)
                .map_err(as_writer)?;
            if let Some(hit) = pair {
                trim(read, hit.b)?;
            }
        }
        Ok(())
    }
    fn writeSingle(
        out: &mut dyn FastqOutput,
        name: &str,
        read: &mut ReadData,
    ) -> Result<(), WriterError> {
        let missing = |message: &str| as_writer(exceptions::null(message));
        let (bases, mut quals) = read.arrays_mut();
        let bases = bases
            .ok_or_else(|| missing(r#"Cannot read the array length because "bases" is null"#))?;
        let len = bases.len();
        // Java converts in place before writing anything. An empty read skips
        // the loop and first needs the quality array after the separator.
        if len != 0 {
            let scores = quals.as_deref_mut().ok_or_else(|| {
                missing(r#"Cannot load from byte/boolean array because "quals" is null"#)
            })?;
            for q in scores.iter_mut().take(len) {
                *q = SAMUtils::phredToFastqScore(i32::from(*q as i8)).map_err(|e| {
                    WriterError::new("java.lang.IllegalArgumentException", e.to_string())
                })? as u8;
            }
            if scores.len() < len {
                let i = scores.len();
                return Err(WriterError::new(
                    "java.lang.ArrayIndexOutOfBoundsException",
                    format!("Index {i} out of bounds for length {i}"),
                ));
            }
        }
        let quals = quals.as_deref().map(Vec::as_slice);
        let mut v = Vec::with_capacity(name.len() + len + quals.map_or(0, <[u8]>::len) + 6);
        v.push(b'@');
        v.extend_from_slice(name.as_bytes());
        v.push(b'\n');
        v.extend_from_slice(bases);
        v.extend_from_slice(b"\n+\n");
        let name = 1 + name.len();
        let plus = name + 1 + bases.len() + 1;
        let Some(scores) = quals else {
            out.write_record(&v, &[1, name, name + 1, plus, plus + 1, plus + 2])
                .map_err(write_error)?;
            return Err(missing(
                r#"Cannot read the array length because "b" is null"#,
            ));
        };
        v.extend_from_slice(scores);
        v.push(b'\n');
        let parts = [
            1,
            name,
            name + 1,
            plus - 1,
            plus,
            plus + 1,
            plus + 2,
            v.len() - 1,
            v.len(),
        ];
        out.write_record(&v, &parts).map_err(write_error)
    }
}
impl Writer<ClusterData> for ClusterToFastqWriter {
    fn write(&mut self, mut record: ClusterData) -> Result<(), WriterError> {
        let mut indices = [0i32; 3];
        for i in 0..self.limits.iter().sum::<i32>() {
            let read = record.get_read(i).map_err(as_writer)?;
            let kind = match read.get_read_type().ok_or_else(null)? {
                ReadType::T => 0,
                ReadType::B => 1,
                ReadType::M => 2,
                ReadType::S => {
                    return Err(WriterError::new(
                        "java.lang.IllegalStateException",
                        "Read type other than T/B/M encountered.",
                    ));
                }
            };
            let index = indices[kind];
            indices[kind] += 1;
            if index >= self.limits[kind] {
                return Err(WriterError::new(
                    "java.lang.ArrayIndexOutOfBoundsException",
                    format!(
                        "Index {index} out of bounds for length {}",
                        self.limits[kind]
                    ),
                ));
            }
            let pair = (kind != 1 && self.limits[kind] > 1).then_some(index + 1);
            let name = self
                .encoder
                .generate_read_name(Some(&record), pair)
                .map_err(as_writer)?;
            let read = record.get_read_mut(i).map_err(as_writer)?;
            if kind == 0 {
                self.trimRead(read, index + 1)?;
            }
            let file = self.limits[..kind].iter().sum::<i32>() + index;
            Self::writeSingle(&mut *self.output[file as usize], &name, read)?;
        }
        Ok(())
    }
    fn close(&mut self) -> Result<(), WriterError> {
        for file in &mut self.output {
            file.finish()?;
        }
        Ok(())
    }
}
impl ConvertedClusterDataWriter<ClusterData> for ClusterToFastqWriter {
    fn files(&self) -> &[PathBuf] {
        &self.files
    }
}

// Equivalence: EQP-FAILED-CONVERSIONS
/// Reports the failures of a writer when Picard's `AsyncWriterPool` can do so.
///
/// Picard queues the clusters of a writer, and a task of the pool writes them
/// once there are `threshold` of them. The next cluster after the task brings its
/// failure to light. If there is none, closing the pool does. How many clusters
/// come before the task has ended depends on the timing. For a failed trim
/// we let the producer fill the queue behind the offending record.
///
/// A failed command loses the clusters that are still in the queue. Here they are
/// written at once, so its files are cut to what the tasks have written.
struct PooledWriter<W: ConvertedClusterDataWriter<ClusterData>> {
    writer: Option<W>,
    threshold: i32,
    queued: i32,
    /// First failure and how many more records the producer can enqueue.
    failure: Option<(WriterError, i32)>,
    /// The lengths of the files after the last task. None once the pool is closed.
    written: Option<Vec<u64>>,
}
impl<W: ConvertedClusterDataWriter<ClusterData>> PooledWriter<W> {
    fn new(writer: W, threshold: i32) -> Self {
        Self {
            written: Some(vec![0; writer.files().len()]),
            writer: Some(writer),
            threshold,
            queued: 0,
            failure: None,
        }
    }
    fn writer(&mut self) -> &mut W {
        self.writer.as_mut().expect("present until it is dropped")
    }
    fn rethrow(&mut self) -> Result<(), WriterError> {
        self.failure.take().map_or(Ok(()), |(e, _)| {
            Err(WriterError::withCause(
                "java.lang.RuntimeException",
                "Exception while writing records asynchronously",
                e,
            ))
        })
    }
}
impl<W: ConvertedClusterDataWriter<ClusterData>> Drop for PooledWriter<W> {
    fn drop(&mut self) {
        let files = self.files().to_vec();
        drop(self.writer.take());
        cut_files(&files, self.written.as_deref().unwrap_or_default());
    }
}
impl<W: ConvertedClusterDataWriter<ClusterData>> ConvertedClusterDataWriter<ClusterData>
    for PooledWriter<W>
{
    fn files(&self) -> &[PathBuf] {
        self.writer.as_ref().map_or(&[], W::files)
    }
    fn lengths(&self) -> Vec<u64> {
        let writer = self.writer.as_ref();
        let lengths = || writer.map(W::lengths).unwrap_or_default();
        self.written.clone().unwrap_or_else(lengths)
    }
}
impl<W: ConvertedClusterDataWriter<ClusterData>> Writer<ClusterData> for PooledWriter<W> {
    fn write(&mut self, record: ClusterData) -> Result<(), WriterError> {
        if let Some((_, remaining)) = &mut self.failure {
            if *remaining == 0 {
                return self.rethrow();
            }
            *remaining -= 1;
        } else if let Err(error) = Writer::write(self.writer(), record) {
            // With a null trim length Picard can finish submitting the
            // records before noticing the failure. Report it at close
            // unless the queue would block. I/O errors keep the task boundary.
            let remaining = if error.className() == "java.lang.NullPointerException" {
                2 * self.threshold
            } else {
                self.threshold - self.queued - 1
            };
            self.failure = Some((error, remaining));
        }
        self.queued += 1;
        if self.queued == self.threshold {
            self.queued = 0;
            self.written = Some(self.writer().lengths());
        }
        Ok(())
    }
    fn close(&mut self) -> Result<(), WriterError> {
        // The last task runs now, and writes until it fails.
        self.written = Some(self.writer().lengths());
        let result = self.rethrow().and_then(|()| {
            self.written = None;
            Writer::close(self.writer())
        });
        result.map_err(|e| {
            let text = "Caught exception while closing PooledWriter.";
            WriterError::withCause(
                "java.util.concurrent.CompletionException",
                format!("java.lang.RuntimeException: {text}"),
                WriterError::withCause("java.lang.RuntimeException", text, e),
            )
        })
    }
}

use ruhtsjdk::htsjdk::samtools::util::{BinaryCodec, RuntimeEOFException, SortingCollectionCodec};
use std::io::Read;
fn failure(class: &'static str, message: impl Into<String>) -> io::Error {
    let text: String = message.into();
    io::Error::other(JavaException {
        class,
        message: Some(text.into()),
    })
}

fn codec_null(message: &str) -> io::Error {
    failure("java.lang.NullPointerException", message)
}

fn array_size(n: i32) -> io::Result<usize> {
    usize::try_from(n).map_err(|_| failure("java.lang.NegativeArraySizeException", n.to_string()))
}

#[derive(Default)]
struct ClusterDataCodec {
    /// One record, or the bases and qualities of one read.
    buffer: Vec<u8>,
}

impl Clone for ClusterDataCodec {
    fn clone(&self) -> Self {
        Self::default()
    }
}

impl SortingCollectionCodec<ClusterData> for ClusterDataCodec {
    // SortingCollection passes the active borrowed stream again on every
    // encode/decode call. A clone retains no borrow from the previous run.
    fn setOutputStream(&mut self, _stream: &mut dyn Write) -> io::Result<()> {
        Ok(())
    }

    fn setInputStream(&mut self, _stream: &mut dyn Read) -> io::Result<()> {
        Ok(())
    }

    fn encode(&mut self, data: &ClusterData, stream: &mut dyn Write) -> io::Result<()> {
        self.buffer.clear();
        let mut binary = BinaryCodec::fromOutputStream(&mut self.buffer);
        binary.writeInt(data.get_num_reads())?;
        binary.writeInt(data.get_lane())?;
        binary.writeInt(data.get_tile())?;
        binary.writeInt(data.get_x())?;
        binary.writeInt(data.get_y())?;
        binary.writeBoolean(data.is_pf().ok_or_else(|| {
                codec_null(r#"Cannot invoke "java.lang.Boolean.booleanValue()" because the return value of "picard.illumina.parser.ClusterData.isPf()" is null"#)
            })?)?;
        binary.writeString(data.get_matched_barcode().unwrap_or(""), true, true)?;
        for read in data.reads() {
            let bases = read.get_bases();
            let bases = bases.ok_or_else(|| {
                codec_null(r#"Cannot read the array length because "bases" is null"#)
            })?;
            binary.writeInt(bases.len() as i32)?;
            let ty = read.get_read_type().ok_or_else(|| {
                    codec_null(r#"Cannot invoke "picard.illumina.parser.ReadType.name()" because the return value of "picard.illumina.parser.ReadData.getReadType()" is null"#)
                })?;
            binary.writeString(ty.name(), false, false)?;
            let quals = read.get_qualities().unwrap_or_default();
            if quals.len() < bases.len() {
                let length = quals.len();
                return Err(failure(
                    "java.lang.ArrayIndexOutOfBoundsException",
                    format!("Index {length} out of bounds for length {length}"),
                ));
            }
            let pairs: Vec<u8> = bases
                .iter()
                .zip(quals)
                .flat_map(|(&b, &q)| [b, q])
                .collect();
            binary.writeBytes(&pairs)?;
        }
        drop(binary);
        stream.write_all(&self.buffer)
    }

    fn decode(&mut self, stream: &mut dyn Read) -> io::Result<Option<ClusterData>> {
        let mut binary = BinaryCodec::fromInputStream(stream);
        let n = match binary.readInt() {
            Ok(n) => array_size(n)?,
            // Java catches RuntimeEOFException only at the initial read,
            // even when one to three bytes of this integer were present.
            Err(e) if e.get_ref().is_some_and(|x| x.is::<RuntimeEOFException>()) => {
                return Ok(None);
            }
            Err(e) => return Err(e),
        };
        let mut cluster = ClusterData::from_reads(Vec::with_capacity(n));
        cluster.set_lane(binary.readInt()?);
        cluster.set_tile(binary.readInt()?);
        cluster.set_x(binary.readInt()?);
        cluster.set_y(binary.readInt()?);
        cluster.set_pf(binary.readBoolean()?);
        let barcode = binary.readLengthAndString(true)?;
        cluster.set_matched_barcode((!barcode.is_empty()).then_some(barcode));
        for _ in 0..n {
            let mut read = ReadData::new();
            let length = binary.readInt()?;
            let name = binary.readString(1)?;
            let ty = ReadType::VALUES
                .into_iter()
                .find(|ty| ty.name() == name)
                .ok_or_else(|| {
                    failure(
                        "java.lang.IllegalArgumentException",
                        format!("No enum constant picard.illumina.parser.ReadType.{name}"),
                    )
                })?;
            read.set_read_type(Some(ty));
            let length = array_size(length)?;
            self.buffer.resize(2 * length, 0);
            binary.readBytes(&mut self.buffer)?;
            let (pairs, _) = self.buffer.as_chunks::<2>();
            read.set_bases(Some(pairs.iter().map(|pair| pair[0]).collect()));
            read.set_qualities(Some(pairs.iter().map(|pair| pair[1]).collect()));
            cluster.reads_mut().push(read);
        }
        Ok(Some(cluster))
    }
}

/// Both encoders start the names of all clusters with the same text. After it
/// come the lane, the tile, x and y with ':' in between.
struct ClusterDataQueryNameComparator;

impl ClusterDataQueryNameComparator {
    fn new() -> Self {
        Self
    }

    /// The order of the short names.
    fn compare(&self, a: &ClusterData, b: &ClusterData) -> i32 {
        let order = Self::compare_numbers(a.get_lane(), b.get_lane(), false)
            .then_with(|| Self::compare_numbers(a.get_tile(), b.get_tile(), false))
            .then_with(|| Self::compare_numbers(a.get_x(), b.get_x(), false))
            .then_with(|| Self::compare_numbers(a.get_y(), b.get_y(), true));
        order as i32
    }

    /// The order of two numbers in decimal digits. A number that is the start
    /// of the other one comes first at the end of the name, and last before a
    /// ':', which is greater than all digits. The '-' is less than all digits.
    fn compare_numbers(a: i32, b: i32, end: bool) -> Ordering {
        if a == b {
            return Ordering::Equal;
        }
        if (a < 0) != (b < 0) {
            return a.cmp(&b);
        }
        let (a, b) = (a.unsigned_abs(), b.unsigned_abs());
        let digits = |n: u32| n.checked_ilog10().unwrap_or(0);
        let (long_a, long_b) = (digits(a), digits(b));
        let start_a = a / 10_u32.pow(long_a.saturating_sub(long_b));
        let start_b = b / 10_u32.pow(long_b.saturating_sub(long_a));
        let shorter_first = long_a.cmp(&long_b);
        start_a.cmp(&start_b).then(if end {
            shorter_first
        } else {
            shorter_first.reverse()
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn trimming_checks_scores_then_minimum_then_arrays() {
        let mut writer = ClusterToFastqWriter::new(
            Vec::new(),
            [0; 3],
            Arc::new(IlluminaReadNameEncoder::new(Some("r"))),
            5,
            (Some(5), None),
            None,
        )
        .unwrap();
        let mut read = ReadData::new();
        let err = writer.trimRead(&mut read, 1).unwrap_err();
        assert_eq!(
            err.getMessage(),
            Some(r#"Cannot read the array length because "quals" is null"#)
        );
        read.set_qualities(Some(vec![10]));
        let err = writer.trimRead(&mut read, 1).unwrap_err();
        assert_eq!(
            err.getMessage(),
            Some(
                r#"Cannot invoke "java.lang.Integer.intValue()" because "this.this$0.MIN_TRIMMED_LENGTH" is null"#
            )
        );
        writer.minimum = Some(20);
        let err = writer.trimRead(&mut read, 1).unwrap_err();
        assert_eq!(
            err.getMessage(),
            Some(r#"Cannot read the array length because "original" is null"#)
        );
        assert_eq!(read.get_qualities().unwrap(), &[10]);
    }

    #[test]
    fn single_read_errors_preserve_java_write_order() {
        for (bases, prefix, message) in [
            (
                None,
                b"".as_slice(),
                r#"Cannot read the array length because "bases" is null"#,
            ),
            (
                Some(vec![b'A']),
                b"".as_slice(),
                r#"Cannot load from byte/boolean array because "quals" is null"#,
            ),
            (
                Some(Vec::new()),
                b"@r\n\n+\n".as_slice(),
                r#"Cannot read the array length because "b" is null"#,
            ),
        ] {
            let mut read = ReadData::new();
            read.set_bases(bases);
            let mut bytes = Vec::new();
            let mut out = BufferedOutput::new(BufWriter::new(&mut bytes));
            let err = ClusterToFastqWriter::writeSingle(&mut out, "r", &mut read).unwrap_err();
            assert_eq!(err.className(), "java.lang.NullPointerException");
            assert_eq!(err.getMessage(), Some(message));
            out.finish().unwrap();
            drop(out);
            assert_eq!(bytes, prefix);
        }
    }

    #[test]
    fn single_read_quality_failure_keeps_only_completed_edits() {
        for (scores, expected, class) in [
            (
                vec![7, 255, 3],
                vec![40, 255, 3],
                "java.lang.IllegalArgumentException",
            ),
            (
                vec![7, 255],
                vec![40, 255],
                "java.lang.IllegalArgumentException",
            ),
            (
                vec![7],
                vec![40],
                "java.lang.ArrayIndexOutOfBoundsException",
            ),
        ] {
            let mut read = ReadData::new();
            read.set_bases(Some(vec![7, 255, 3]));
            read.set_qualities(Some(scores));
            let mut out = BufferedOutput::new(BufWriter::new(Vec::new()));
            let err = ClusterToFastqWriter::writeSingle(&mut out, "r", &mut read).unwrap_err();
            assert_eq!(err.className(), class);
            assert_eq!(read.get_qualities(), Some(expected.as_slice()));
            out.finish().unwrap();
            assert!(out.get_mut().is_empty());
        }
    }

    #[test]
    fn fastq_drop_only_discards_an_uncommitted_tail() {
        for closed in [false, true] {
            let mut bytes = Vec::new();
            {
                let mut writer = BufferedOutput::new(BufWriter::with_capacity(8, &mut bytes));
                writer.write_all(b"aa").unwrap();
                writer.flush().unwrap();
                writer.write_all(b"12345678").unwrap();
                writer.write_all(b"tail").unwrap();
                if closed {
                    writer.finish().unwrap();
                }
            }
            let expected = if closed {
                b"aa12345678tail".as_slice()
            } else {
                b"aa12345678"
            };
            assert_eq!(bytes, expected);
        }
    }

    #[test]
    fn pooled_writer_reports_first_error_after_prior_bytes() {
        for empty in [false, true] {
            let path = std::env::temp_dir().join(format!("fastq-prefix-{}", std::process::id()));
            let mut writer = ClusterToFastqWriter::new(
                vec![path.clone()],
                [1, 0, 0],
                Arc::new(IlluminaReadNameEncoder::new(Some("r"))),
                5,
                (None, None),
                None,
            )
            .unwrap();
            // Unbuffered output exposes every write before the failure.
            writer.output[0] = Box::new(BufferedOutput::new(BufWriter::with_capacity(
                0,
                File::create(&path).unwrap(),
            )));
            let mut pool = PooledWriter::new(writer, 8);
            let mut read = ReadData::with_type(Some(ReadType::T));
            read.set_bases(Some(vec![b'C']));
            read.set_qualities(Some(vec![0]));
            let first = ClusterData::from_reads(vec![read.clone()]);
            Writer::write(&mut pool, first.clone()).unwrap();
            read.set_qualities(None);
            if empty {
                read.set_bases(Some(Vec::new()));
            }
            Writer::write(&mut pool, ClusterData::from_reads(vec![read])).unwrap();
            Writer::write(&mut pool, first).unwrap();
            let err = Writer::close(&mut pool).unwrap_err();
            assert_eq!(err.className(), "java.util.concurrent.CompletionException");
            let close = err.getCause().unwrap();
            assert_eq!(close.className(), "java.lang.RuntimeException");
            assert_eq!(
                close.getMessage(),
                Some("Caught exception while closing PooledWriter.")
            );
            let write = close.getCause().unwrap();
            assert_eq!(write.className(), "java.lang.RuntimeException");
            assert_eq!(
                write.getMessage(),
                Some("Exception while writing records asynchronously")
            );
            let cause = write.getCause().unwrap();
            assert_eq!(cause.className(), "java.lang.NullPointerException");
            assert_eq!(
                cause.getMessage(),
                Some(if empty {
                    r#"Cannot read the array length because "b" is null"#
                } else {
                    r#"Cannot load from byte/boolean array because "quals" is null"#
                })
            );
            drop(pool);
            let mut expected = String::from("@r:-1:-1:-1:-1\nC\n+\n!\n");
            if empty {
                expected.push_str("@r:-1:-1:-1:-1\n\n+\n");
            }
            assert_eq!(std::fs::read_to_string(&path).unwrap(), expected);
            std::fs::remove_file(path).unwrap();
        }
    }

    #[test]
    fn null_sort_follows_writer_creation_and_inline_check() {
        let dir = std::env::temp_dir().join(format!("fastq-sort-{}", std::process::id()));
        std::fs::create_dir(&dir).unwrap();
        let mut cmd = IlluminaBasecallsToFastq {
            OUTPUT_PREFIX: Some(dir.join("q")),
            SORT: None,
            NUM_PROCESSORS: Some(1),
            READ_NAME_FORMAT: Some(ReadNameFormat::ILLUMINA),
            ..Default::default()
        };
        cmd.args.BASECALLS_DIR = Some(dir.display().to_string());
        cmd.args.READ_STRUCTURE = Some("1T".into());
        cmd.args.LANE = Some(vec![1]);
        for (inline, field) in [(None, "MATCH_BARCODES_INLINE"), (Some(false), "SORT")] {
            cmd.MATCH_BARCODES_INLINE = inline;
            let err = cmd.initialize().unwrap_err();
            assert_eq!(
                err.to_string(),
                format!(
                    r#"java.lang.NullPointerException: Cannot invoke "java.lang.Boolean.booleanValue()" because "this.{field}" is null"#
                )
            );
            let file = dir.join("q.1.fastq");
            assert_eq!(std::fs::metadata(&file).unwrap().len(), 0);
            std::fs::remove_file(file).unwrap();
        }
        std::fs::remove_dir(dir).unwrap();
    }

    #[test]
    fn a_file_that_cannot_be_opened_is_the_cause() {
        let path = Path::new("/none/a.fastq");
        let error = ClusterToFastqWriter::makeWriter(path, 5).err().unwrap();
        let text = "Error opening file: file:///none/a.fastq";
        let cause = "java.nio.file.NoSuchFileException: /none/a.fastq";
        let expected =
            format!("htsjdk.samtools.util.RuntimeIOException: {text}\nCaused by: {cause}");
        assert_eq!(crate::helpers::uncaught::describe(&error), expected);
    }

    /// Fails at the cluster with this number, or when it is closed.
    struct Failing(i32, i32);
    impl Writer<ClusterData> for Failing {
        fn write(&mut self, _: ClusterData) -> Result<(), WriterError> {
            self.1 += 1;
            if self.1 == self.0 {
                return Err(WriterError::new("java.io.IOException", "full"));
            }
            Ok(())
        }
        fn close(&mut self) -> Result<(), WriterError> {
            Err(WriterError::new("java.io.IOException", "still open"))
        }
    }

    impl ConvertedClusterDataWriter<ClusterData> for Failing {
        fn files(&self) -> &[PathBuf] {
            &[]
        }
    }

    #[test]
    fn a_failure_shows_after_half_of_the_queue_or_at_the_end() {
        for (failing, shown) in [(1, 11), (10, 11), (11, 21), (20, 21)] {
            let mut writer = PooledWriter::new(Failing(failing, 0), 10);
            for _ in 1..shown {
                Writer::write(&mut writer, ClusterData::from_reads(Vec::new())).unwrap();
            }
            let error = Writer::write(&mut writer, ClusterData::from_reads(Vec::new()));
            let error = error.unwrap_err();
            assert_eq!(error.getCause().unwrap().getMessage(), Some("full"));
            let error = error.qualifiedMessage();
            assert_eq!(
                error,
                "java.lang.RuntimeException: Exception while writing records asynchronously"
            );
            // Nothing is written after the failure.
            assert_eq!(writer.writer().1, failing);
        }
        for (failing, cause) in [(3, "full"), (30, "still open")] {
            let mut writer = PooledWriter::new(Failing(failing, 0), 10);
            for _ in 0..9 {
                Writer::write(&mut writer, ClusterData::from_reads(Vec::new())).unwrap();
            }
            let error = Writer::close(&mut writer).unwrap_err();
            assert_eq!(
                error.className(),
                "java.util.concurrent.CompletionException"
            );
            let inner = error.getCause().unwrap().getCause().unwrap();
            let inner = inner.getCause().unwrap_or(inner);
            assert_eq!(inner.getMessage(), Some(cause));
        }
    }

    #[test]
    fn failed_trim_after_a_writer_task_surfaces_at_close() {
        let mut writer = ClusterToFastqWriter::new(
            Vec::new(),
            [1, 0, 0],
            Arc::new(IlluminaReadNameEncoder::new(Some("r"))),
            5,
            (Some(5), None),
            None,
        )
        .unwrap();
        writer
            .output
            .push(Box::new(BufferedOutput::new(BufWriter::new(io::sink()))));
        let mut pool = PooledWriter::new(writer, 10);
        let mut read = ReadData::with_type(Some(ReadType::T));
        read.set_bases(Some(vec![b'C']));
        read.set_qualities(Some(vec![30]));
        let cluster = ClusterData::from_reads(vec![read]);
        pool.writer().minimum = Some(1);
        for _ in 0..16 {
            Writer::write(&mut pool, cluster.clone()).unwrap();
        }
        pool.writer().minimum = None;
        for _ in 16..27 {
            Writer::write(&mut pool, cluster.clone()).unwrap();
        }
        let error = Writer::close(&mut pool).unwrap_err();
        assert_eq!(
            error.qualifiedMessage(),
            "java.util.concurrent.CompletionException: java.lang.RuntimeException: Caught exception while closing PooledWriter."
        );
        let write = error.getCause().unwrap().getCause().unwrap();
        assert_eq!(
            write.getMessage(),
            Some("Exception while writing records asynchronously")
        );
        assert_eq!(
            write.getCause().unwrap().className(),
            "java.lang.NullPointerException"
        );
    }

    #[test]
    fn a_failed_command_loses_the_clusters_of_the_queue() {
        struct Lines(File, Vec<PathBuf>, i32);
        impl ConvertedClusterDataWriter<ClusterData> for Lines {
            fn files(&self) -> &[PathBuf] {
                &self.1
            }
        }
        impl Writer<ClusterData> for Lines {
            fn write(&mut self, cluster: ClusterData) -> Result<(), WriterError> {
                if cluster.get_x() == self.2 {
                    return Err(null());
                }
                writeln!(self.0, "{}", cluster.get_x()).map_err(write_error)
            }
            fn close(&mut self) -> Result<(), WriterError> {
                Ok(())
            }
        }
        let path = std::env::temp_dir().join(format!("pooled-{}", std::process::id()));
        // The number of clusters, the one that fails, whether the writer is closed, and the
        // number of lines that remain.
        for (clusters, fails, close, left) in [
            (2, -1, false, 0),
            (3, -1, false, 3),
            (8, -1, false, 6),
            (8, -1, true, 8),
            (5, 4, false, 3),
            (5, 4, true, 4),
            (6, 4, false, 4),
        ] {
            let lines = Lines(File::create(&path).unwrap(), vec![path.clone()], fails);
            let mut writer = PooledWriter::new(lines, 3);
            for x in 0..clusters {
                let mut cluster = ClusterData::from_reads(Vec::new());
                cluster.set_x(x);
                Writer::write(&mut writer, cluster).unwrap();
            }
            if close {
                assert_eq!(Writer::close(&mut writer).is_err(), fails >= 0);
            }
            drop(writer);
            let text = std::fs::read_to_string(&path).unwrap();
            assert_eq!(
                text,
                (0..left).map(|x| format!("{x}\n")).collect::<String>()
            );
        }
        std::fs::remove_file(&path).unwrap();
    }

    #[test]
    fn clusters_are_in_the_order_of_their_names() {
        let encoder = IlluminaReadNameEncoder::new(Some("RUN"));
        let values = [
            0,
            1,
            9,
            10,
            11,
            19,
            100,
            101,
            999,
            1000,
            12345,
            i32::MAX,
            -1,
            -9,
            -10,
            -100,
            i32::MIN,
        ];
        let mut clusters = Vec::new();
        for (tile, x, y) in values
            .iter()
            .flat_map(|&a| values.iter().map(move |&b| (1101, a, b)))
            .chain(values.iter().map(|&tile| (tile, 5, 5)))
        {
            let mut cluster = ClusterData::from_reads(Vec::new());
            cluster.set_lane(1);
            cluster.set_tile(tile);
            cluster.set_x(x);
            cluster.set_y(y);
            let name = encoder.generate_short_name(Some(&cluster)).unwrap();
            clusters.push((cluster, name));
        }
        let comparator = ClusterDataQueryNameComparator::new();
        for (a, name_a) in &clusters {
            for (b, name_b) in &clusters {
                let order = comparator.compare(a, b);
                assert_eq!(order, name_a.cmp(name_b) as i32, "{name_a} {name_b}");
            }
        }
    }
}
