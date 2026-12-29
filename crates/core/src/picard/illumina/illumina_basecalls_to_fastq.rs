//! Port of picard/illumina/IlluminaBasecallsToFastq.java.
#![allow(non_snake_case, non_camel_case_types)]
use super::{
    basecalls_converter::{
        ClusterDataConverter, ConvertedClusterDataWriter, SharedPool, SharedWriter, TileProcessor,
        WriterMap,
    },
    basecalls_converter_builder::{BasecallsConverterBuilder, BuiltBasecallsConverter},
    custom_adapter_pair::CustomAdapterPair,
    extract_barcodes_program::{ExtractBarcodesProgram, sheet_error},
    parser::{
        cluster_data::ClusterData,
        read_data::{ReadData, SharedBytes},
        read_structure::ReadStructure,
        read_type::ReadType,
    },
    sorted_basecalls_converter::CodecPrototype,
};
use crate::picard::{
    cmdline::command_line_program::NativeResult,
    fastq::{
        casava18_read_name_encoder::Casava18ReadNameEncoder,
        illumina_read_name_encoder::IlluminaReadNameEncoder, read_name_encoder::ReadNameEncoder,
    },
    util::{
        adapter_marker::AdapterMarker, clipping_utility::AdapterRef,
        tabbed_text_file_with_header_parser::TabbedTextFileWithHeaderParser as Sheet,
    },
};
use ruhtsjdk::htsjdk::{
    io::{AsyncWriterPool, PooledWriter, Writer, WriterError, WriterQueue},
    samtools::{
        Defaults, SAMUtils,
        util::{BlockCompressedOutputStream, IOUtil, Md5CalculatingOutputStream, TrimmingUtil},
    },
};
use rupicard_jdk::java::lang::{
    j_str::JStr,
    throwable::{JResult, JavaException},
};
use std::{
    cell::RefCell,
    collections::{HashMap, HashSet},
    fs::File,
    io::{self, BufWriter, Write},
    path::{Path, PathBuf},
    rc::Rc,
    sync::mpsc,
};
type Record = Rc<ClusterData>;
#[derive(Copy, Clone, Default, PartialEq, Eq)]
pub enum ReadNameFormat {
    #[default]
    CASAVA_1_8,
    ILLUMINA,
}
pub struct IlluminaBasecallsToFastq {
    pub args: ExtractBarcodesProgram,
    pub BARCODES_DIR: Option<PathBuf>,
    pub OUTPUT_PREFIX: Option<PathBuf>,
    pub RUN_BARCODE: Option<String>,
    pub MACHINE_NAME: Option<String>,
    pub FLOWCELL_BARCODE: Option<String>,
    pub MULTIPLEX_PARAMS: Option<String>,
    pub ADAPTERS_TO_CHECK: Option<Vec<Option<AdapterRef>>>,
    pub FIVE_PRIME_ADAPTER: Option<String>,
    pub THREE_PRIME_ADAPTER: Option<String>,
    pub NUM_PROCESSORS: i32,
    pub FIRST_TILE: Option<i32>,
    pub TILE_LIMIT: Option<i32>,
    pub APPLY_EAMSS_FILTER: bool,
    pub FORCE_GC: bool,
    pub SORT: bool,
    pub MAX_READS_IN_RAM_PER_TILE: i32,
    pub INCLUDE_NON_PF_READS: bool,
    pub IGNORE_UNEXPECTED_BARCODES: bool,
    pub READ_NAME_FORMAT: ReadNameFormat,
    pub MATCH_BARCODES_INLINE: bool,
    pub TRIMMING_QUALITY: Option<i32>,
    pub MIN_TRIMMED_LENGTH: i32,
    pub TMP_DIR: Vec<PathBuf>,
    pub CREATE_MD5_FILE: bool,
    pub MAX_RECORDS_IN_RAM: i32,
    pub COMPRESSION_LEVEL: i32,
    // A supplied null is different from a default. Keep the public value
    // fields stable and defer the error until Java would unbox the argument.
    null_processors: bool,
    null_format: bool,
    null_inline: bool,
    null_sort: bool,
    null_minimum: bool,
    null_max_records: bool,
    writers: WriterMap<Record>,
    converter: Option<BuiltBasecallsConverter<Record>>,
    encoder: Option<Rc<dyn ReadNameEncoder>>,
    pool: Option<SharedPool>,
    adapters: Vec<Option<AdapterRef>>,
    streams: Option<mpsc::SyncSender<OutputAction>>,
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
            ADAPTERS_TO_CHECK: None,
            FIVE_PRIME_ADAPTER: None,
            THREE_PRIME_ADAPTER: None,
            NUM_PROCESSORS: 0,
            FIRST_TILE: None,
            TILE_LIMIT: None,
            APPLY_EAMSS_FILTER: true,
            FORCE_GC: true,
            SORT: true,
            MAX_READS_IN_RAM_PER_TILE: -1,
            INCLUDE_NON_PF_READS: true,
            IGNORE_UNEXPECTED_BARCODES: false,
            READ_NAME_FORMAT: ReadNameFormat::CASAVA_1_8,
            MATCH_BARCODES_INLINE: false,
            TRIMMING_QUALITY: None,
            MIN_TRIMMED_LENGTH: 20,
            TMP_DIR: vec![],
            CREATE_MD5_FILE: false,
            MAX_RECORDS_IN_RAM: 500000,
            COMPRESSION_LEVEL: 5,
            null_processors: false,
            null_format: false,
            null_inline: false,
            null_sort: false,
            null_minimum: false,
            null_max_records: false,
            writers: Default::default(),
            converter: None,
            encoder: None,
            pool: None,
            adapters: Vec::new(),
            streams: None,
        }
    }
}
/// Keep the original error type on the command line. The low-level
/// writer and file APIs display just the message when called directly.
pub fn command_error(error: Box<dyn std::error::Error>) -> Box<dyn std::error::Error> {
    if let Some(e) = error.downcast_ref::<WriterError>() {
        return e.qualifiedMessage().into();
    }
    if let Some(e) = error.downcast_ref::<ruhtsjdk::htsjdk::samtools::util::IOUtilError>() {
        return format!("{}: {}", e.className(), e.getMessage()).into();
    }
    error
}
// Java takes the parent of the absolute File and the last name of the
// original File. A final "." or ".." is a literal prefix for the suffix.
fn output_prefix_parts(prefix: &Path) -> io::Result<(Option<PathBuf>, String)> {
    let file = super::parser::readers::m_map_backed_iterator_factory::file_path(prefix);
    let Some(text) = file.to_str() else {
        // Preserve native non-Unicode parent paths supplied by Rust callers.
        let full = std::path::absolute(&file)?;
        let name = file.file_name().unwrap_or_default().to_string_lossy();
        return Ok((full.parent().map(Path::to_owned), name.into_owned()));
    };
    match text {
        "/" => Ok((None, String::new())),
        "" => Ok((
            std::env::current_dir()?.parent().map(Path::to_owned),
            String::new(),
        )),
        _ => {
            let (parent, name) = match text.rsplit_once('/') {
                None => (std::env::current_dir()?, text),
                Some(("", name)) => (PathBuf::from("/"), name),
                Some((dir, name)) if file.is_absolute() => (PathBuf::from(dir), name),
                Some((dir, name)) => (std::env::current_dir()?.join(dir), name),
            };
            Ok((Some(parent), name.to_owned()))
        }
    }
}
impl IlluminaBasecallsToFastq {
    #[doc(hidden)]
    pub fn set_null_arguments(&mut self, is_null: impl Fn(&str) -> bool) {
        self.null_processors = is_null("NUM_PROCESSORS");
        self.null_format = is_null("READ_NAME_FORMAT");
        self.null_inline = is_null("MATCH_BARCODES_INLINE");
        self.null_sort = is_null("SORT");
        self.null_minimum = is_null("MIN_TRIMMED_LENGTH");
        self.null_max_records = is_null("MAX_RECORDS_IN_RAM");
    }

    fn max_records(&self) -> NativeResult<i32> {
        if self.null_max_records {
            return Err(r#"java.lang.NullPointerException: Cannot invoke "java.lang.Integer.intValue()" because "this.MAX_RECORDS_IN_RAM" is null"#.into());
        }
        Ok(self.MAX_RECORDS_IN_RAM)
    }
    fn output_failure(&self, failed_close: bool) {
        if let Some(sender) = &self.streams {
            // Java skips close on initialization and read failures. The pool may have
            // an active drain, but a queue below its initial threshold
            // must not start writing just because the pool is dropped.
            let (tx, rx) = mpsc::sync_channel(1);
            let end = if failed_close {
                OutputAction::FailedClose(tx)
            } else {
                OutputAction::Abandon(tx)
            };
            if sender.send(end).is_ok() {
                let _ = rx.recv();
            }
        }
    }
    pub fn doWork(&mut self) -> NativeResult<i32> {
        if let Err(e) = self.initialize() {
            // Earlier rows may already have opened compressed destinations.
            // Pool cleanup must not add an EOF block to an unclosed stream.
            self.output_failure(false);
            return Err(e);
        }
        let keys: Vec<_> = self.writers.borrow().iter().map(|x| x.0.clone()).collect();
        if let Err(e) = self
            .converter
            .as_mut()
            .unwrap()
            .processTilesAndWritePerSampleOutputs(Some(&keys))
        {
            self.output_failure(e.class == "java.util.concurrent.CompletionException");
            if e.class == "java.io.IOException" {
                return Err(format!(
                    "picard.PicardException: Error converting basecalls to Fastq.\nCaused by: {e}"
                )
                .into());
            }
            return Err(e.into());
        }
        if self.args.METRICS_FILE.is_some() && self.MATCH_BARCODES_INLINE {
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
        )?;
        if let Some(p) = &self.BARCODES_DIR {
            IOUtil::assertDirectoryIsReadable(p)?;
        }
        if self.null_processors {
            return Err(r#"java.lang.NullPointerException: Cannot invoke "java.lang.Integer.intValue()" because "this.NUM_PROCESSORS" is null"#.into());
        }
        if self.NUM_PROCESSORS <= 0 {
            self.NUM_PROCESSORS = self
                .NUM_PROCESSORS
                .wrapping_add(std::thread::available_parallelism().map_or(1, |n| n.get() as i32));
        }
        self.pool = Some(Rc::new(RefCell::new(AsyncWriterPool::withThreads(
            self.NUM_PROCESSORS,
        )?)));
        if self.MAX_READS_IN_RAM_PER_TILE != -1 {
            // The deprecated option replaces even an explicitly null limit
            // before Java unboxes the value for the first writer.
            self.null_max_records = false;
            self.MAX_RECORDS_IN_RAM = self
                .MAX_READS_IN_RAM_PER_TILE
                .wrapping_mul(self.NUM_PROCESSORS);
        }
        if !self.null_format && self.READ_NAME_FORMAT == ReadNameFormat::CASAVA_1_8 {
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
    // The Java map survives repeated runs on the same command. HashMap.put
    // replaces an existing writer, including the one under the null key.
    // Only old entries need indexing. A second key within this run's sheet
    // is rejected before the writer is opened.
    fn previous_writer_slots(&self) -> HashMap<Option<String>, usize> {
        self.writers
            .borrow()
            .iter()
            .enumerate()
            .map(|(index, (key, _))| (key.clone(), index))
            .collect()
    }
    fn put_writer(
        &self,
        previous: &HashMap<Option<String>, usize>,
        key: Option<String>,
        writer: SharedWriter<Record>,
    ) {
        let mut entries = self.writers.borrow_mut();
        if let Some(&index) = previous.get(&key) {
            entries[index].1 = Some(writer);
        } else {
            entries.push((key, Some(writer)));
        }
    }
    fn initialize(&mut self) -> NativeResult<()> {
        self.adapters=self.ADAPTERS_TO_CHECK.clone().ok_or(r#"java.lang.NullPointerException: Cannot invoke "java.util.Collection.toArray()" because "c" is null"#)?;
        if let (Some(a), Some(b)) = (&self.FIVE_PRIME_ADAPTER, &self.THREE_PRIME_ADAPTER) {
            let custom =
                CustomAdapterPair::new(Some(JStr::from(a.as_str())), Some(JStr::from(b.as_str())))?;
            self.adapters
                .push(Some(AdapterRef::Other(Rc::new(RefCell::new(custom)))));
        }
        if self.null_format {
            return Err(r#"java.lang.NullPointerException: Cannot invoke "picard.illumina.IlluminaBasecallsToFastq$ReadNameFormat.ordinal()" because "this.READ_NAME_FORMAT" is null"#.into());
        }
        let encoder: Rc<dyn ReadNameEncoder> = match self.READ_NAME_FORMAT {
            ReadNameFormat::CASAVA_1_8 => Rc::new(Casava18ReadNameEncoder::new(
                self.MACHINE_NAME.as_deref(),
                self.RUN_BARCODE.as_deref(),
                self.FLOWCELL_BARCODE.as_deref(),
            )),
            ReadNameFormat::ILLUMINA => {
                Rc::new(IlluminaReadNameEncoder::new(self.RUN_BARCODE.as_deref()))
            }
        };
        self.encoder = Some(encoder.clone());
        self.args.inputReadStructure =
            Some(ReadStructure::parse(self.args.READ_STRUCTURE.as_deref())?);
        if let Some(p) = &self.MULTIPLEX_PARAMS {
            IOUtil::assertFileIsReadable(p)?;
        }
        self.streams = Some(output_channel()?);
        let demux = self.OUTPUT_PREFIX.is_none();
        if let Some(prefix) = &self.OUTPUT_PREFIX {
            let writer = self.buildWriter(prefix, 1)?;
            self.put_writer(&self.previous_writer_slots(), None, writer);
        } else {
            self.populateWritersFromMultiplexParams()?;
        }
        let mut builder = BasecallsConverterBuilder::new(
            self.args.BASECALLS_DIR.as_deref().map(Path::new),
            Some(self.args.lanes_for_stream()?),
            self.args.inputReadStructure.as_ref(),
            Some(self.writers.clone()),
        );
        builder
            .withBarcodesDir(self.BARCODES_DIR.as_deref())
            .withDemultiplex(demux)
            .numProcessors(self.NUM_PROCESSORS)
            .firstTile(self.FIRST_TILE)
            .tileLimit(self.TILE_LIMIT)
            .withMaxRecordsInRam(self.max_records()?)?
            .withApplyEamssFiltering(self.APPLY_EAMSS_FILTER)
            .withIncludeNonPfReads(self.INCLUDE_NON_PF_READS)
            .withIgnoreUnexpectedBarcodes(self.IGNORE_UNEXPECTED_BARCODES)
            .withBclQualityEvaluationStrategy(Some(self.args.bclQualityEvaluationStrategy.clone()))
            .withAsyncWriterPool(self.pool.clone());
        if self.null_inline {
            return Err(r#"java.lang.NullPointerException: Cannot invoke "java.lang.Boolean.booleanValue()" because "this.MATCH_BARCODES_INLINE" is null"#.into());
        }
        if self.MATCH_BARCODES_INLINE && demux {
            builder
                .withBarcodeExtractor(Some(Rc::new(self.args.createBarcodeExtractor()?)))
                .withBarcodesDir(None);
        } else {
            builder.withBarcodesDir(
                self.BARCODES_DIR
                    .as_deref()
                    .or_else(|| self.args.BASECALLS_DIR.as_deref().map(Path::new)),
            );
        }
        if self.null_sort {
            return Err(r#"java.lang.NullPointerException: Cannot invoke "java.lang.Boolean.booleanValue()" because "this.SORT" is null"#.into());
        }
        if self.SORT {
            let cmp = ClusterDataQueryNameComparator::new(encoder);
            builder.withSorting(
                Some(Rc::new(move |a, b| cmp.compare(a, b))),
                Some(CodecPrototype::new(ClusterDataCodec::default())),
                Some("picard.illumina.parser.ClusterData"),
                Some(self.TMP_DIR.clone()),
            )?;
        }
        let mut converter = builder.build()?;
        converter.setConverter(Some(Rc::new(RefCell::new(NoOpClusterConverter))));
        self.converter = Some(converter);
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
            let file = super::parser::readers::m_map_backed_iterator_factory::file_path(Path::new(
                self.MULTIPLEX_PARAMS.as_ref().unwrap(),
            ));
            let p = super::parser::readers::m_map_backed_iterator_factory::absolute_path(&file);
            return Err(format!("picard.PicardException: MULTIPLEX_PARAMS file {} is missing the following columns: {}.",p.display(),absent.join(", ")).into());
        }
        Ok(())
    }
    fn populateWritersFromMultiplexParams(&self) -> NativeResult<()> {
        let file = self
            .MULTIPLEX_PARAMS
            .as_deref()
            .ok_or(r#"java.lang.NullPointerException: Cannot invoke "java.nio.file.Path.getFileName()" because "path" is null"#)?;
        let p = Sheet::file(file).map_err(sheet_error)?;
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
        let iter = p.iterator().map_err(sheet_error)?;
        while iter.hasNext().map_err(sheet_error)? {
            rows.push(iter.next().map_err(sheet_error)?);
        }
        let previous = self.previous_writer_slots();
        let mut seen = HashSet::new();
        for row in &rows {
            let parts = expected[1..]
                .iter()
                .map(|s| row.getField(s.as_str()))
                .collect::<Result<Vec<_>, _>>()
                .map_err(sheet_error)?;
            let key = if parts.is_empty() || parts.contains(&Some("N")) {
                None
            } else {
                // StringUtil.join calls toString only after the special N
                // check. Fail before opening the current row's destination.
                Some(parts.into_iter().collect::<Option<String>>().ok_or(
                    r#"java.lang.NullPointerException: Cannot invoke "Object.toString()" because "obj" is null"#,
                )?)
            };
            if !seen.insert(key.clone()) {
                return Err(format!("picard.PicardException: Row for barcode {} appears more than once in MULTIPLEX_PARAMS file {file}",key.as_deref().unwrap_or("null")).into());
            }
            let prefix = row
                .getField("OUTPUT_PREFIX")
                .map_err(sheet_error)?
                .ok_or("java.lang.NullPointerException")?;
            let w = self.buildWriter(Path::new(prefix), rows.len() as i32)?;
            self.put_writer(&previous, key, w);
        }
        if seen.is_empty() {
            return Err(format!(
                "picard.PicardException: MULTIPLEX_PARAMS file {file} does have any data rows."
            )
            .into());
        }
        p.close();
        Ok(())
    }
    fn buildWriter(&self, prefix: &Path, samples: i32) -> NativeResult<SharedWriter<Record>> {
        let (directory, name) = output_prefix_parts(prefix)?;
        let dir = directory.as_deref();
        IOUtil::assertDirectoryIsWritableNullable(dir)?;
        let dir = dir.ok_or("java.lang.NullPointerException")?;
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
        let capacity = (self.max_records()? / 2)
            .checked_div(samples)
            .ok_or("java.lang.ArithmeticException: / by zero")?;
        let w = ClusterToFastqWriter::new(self, paths, lengths, capacity)?;
        Ok(Rc::new(RefCell::new(w)))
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
impl ClusterDataConverter<Record> for NoOpClusterConverter {
    fn convertClusterToOutputRecord(&mut self, cluster: &mut ClusterData) -> JResult<Record> {
        // At each call the upstream processor owns this cluster until transfer.
        Ok(Rc::new(std::mem::replace(
            cluster,
            ClusterData::from_reads(None),
        )))
    }
}
// Preserve write boundaries even when a name or a base contains a newline.
type Packet = Vec<(usize, Vec<u8>, usize, usize)>;
// Java invokes the FASTQ writer inside AsyncWriterPool. Queue a failed
// record in sequence so the pool can distinguish a write from a close error.
// Only the exceptional path allocates space for both the prefix and cause.
type QueuedPacket = Result<Packet, Box<(Packet, WriterError)>>;
type Reply = mpsc::SyncSender<Result<usize, WriterError>>;
enum OutputAction {
    Open(Vec<PathBuf>, i32, Reply),
    Start(usize),
    Boundary(usize, usize),
    FailedClose(mpsc::SyncSender<()>),
    Emit(usize, Packet),
    Abandon(mpsc::SyncSender<()>),
    Finish(usize, Reply),
}
struct FileGroup {
    started: bool,
    submitted: usize,
    boundary: Option<usize>,
    pending: Vec<Packet>,
    output: Vec<Box<dyn FastqOutput>>,
    error: Option<WriterError>,
}
impl FileGroup {
    fn emit(&mut self, records: Packet) {
        if self.error.is_none() {
            for (i, data, name, bases) in records {
                if let Err(e) = self.output[i].emit(&data, name, bases) {
                    self.error = Some(WriterError::new(
                        "htsjdk.samtools.util.RuntimeIOException",
                        e.to_string(),
                    ));
                    break;
                }
            }
        }
    }
    fn release(&mut self) {
        self.boundary = None;
        self.started = true;
        for packet in std::mem::take(&mut self.pending) {
            self.emit(packet);
        }
    }
    fn waiting(&self) -> bool {
        self.boundary.is_some_and(|limit| self.submitted >= limit)
    }
}
// Java writes the marker, name, newline, bases, three separator bytes,
// scores and final newline separately. A missing score array after an
// empty read can stop the record immediately after the separator.
fn emit_parts(
    out: &mut (impl Write + ?Sized),
    data: &[u8],
    name: usize,
    bases: usize,
) -> io::Result<()> {
    let n = 1 + name;
    let b = n + 1 + bases;
    let mut start = 0;
    for end in [
        1,
        n,
        n + 1,
        b,
        b + 1,
        b + 2,
        b + 3,
        data.len() - 1,
        data.len(),
    ] {
        if end > start {
            out.write_all(&data[start..end])?;
            start = end;
        }
    }
    Ok(())
}
trait FastqOutput: Write {
    fn emit(&mut self, data: &[u8], name: usize, bases: usize) -> io::Result<()> {
        emit_parts(self, data, name, bases)
    }
    fn finish(&mut self) -> io::Result<()>;
}
// A failed Java async write leaves its OutputStream unclosed. BufWriter
// would otherwise flush the final partial record on drop, even after the
// command returned. Only explicit flush and close may commit the tail.
struct FastqBuffer<W: Write>(Option<BufWriter<W>>);

impl<W: Write> FastqBuffer<W> {
    fn new(capacity: usize, writer: W) -> Self {
        Self(Some(BufWriter::with_capacity(capacity, writer)))
    }
}

impl<W: Write> Write for FastqBuffer<W> {
    fn write(&mut self, bytes: &[u8]) -> io::Result<usize> {
        self.0.as_mut().expect("live buffer").write(bytes)
    }

    fn flush(&mut self) -> io::Result<()> {
        self.0.as_mut().expect("live buffer").flush()
    }
}

impl<W: Write> Drop for FastqBuffer<W> {
    fn drop(&mut self) {
        if let Some(buffer) = self.0.take() {
            let _ = buffer.into_parts();
        }
    }
}

impl<W: Write> FastqOutput for FastqBuffer<W> {
    fn emit(&mut self, data: &[u8], name: usize, bases: usize) -> io::Result<()> {
        let buf = self.0.as_mut().expect("live buffer");
        // Coalesce a whole record only if doing so cannot trigger a flush
        // or bypass an empty buffer. These decisions affect failed commands.
        if data.len() < buf.capacity() && data.len() <= buf.capacity() - buf.buffer().len() {
            buf.write_all(data)
        } else {
            emit_parts(buf, data, name, bases)
        }
    }
    fn finish(&mut self) -> io::Result<()> {
        self.flush()
    }
}
impl FastqOutput for BlockCompressedOutputStream<'static> {
    fn emit(&mut self, data: &[u8], _name: usize, _bases: usize) -> io::Result<()> {
        self.write_all(data)
    }
    fn finish(&mut self) -> io::Result<()> {
        self.close()
    }
}
impl FastqOutput for Md5CalculatingOutputStream<Box<dyn FastqOutput>> {
    fn finish(&mut self) -> io::Result<()> {
        self.close()
    }
}
// BlockCompressedOutputStream and cluster objects both have thread-local state.
// Only owned FASTQ packets cross into the pool. Keep all output handles on one
// worker and acknowledge open and close synchronously to retain exceptions.
fn output_channel() -> io::Result<mpsc::SyncSender<OutputAction>> {
    let (tx, rx) = mpsc::sync_channel(128);
    std::thread::Builder::new()
        .name("fastq-output".into())
        .spawn(move || {
            let mut writers: Vec<Option<FileGroup>> = Vec::new();
            let mut abandoned = false;
            for cmd in rx {
                match cmd {
                    OutputAction::Open(paths, level, reply) => {
                        let group = paths
                            .iter()
                            .map(|path| ClusterToFastqWriter::makeWriter(path, level))
                            .collect::<Result<Vec<_>, _>>();
                        let _ = reply.send(group.map(|output| {
                            let id = writers.len();
                            writers.push(Some(FileGroup {
                                output,
                                started: false,
                                submitted: 0,
                                boundary: None,
                                pending: Vec::new(),
                                error: None,
                            }));
                            id
                        }));
                    }
                    OutputAction::Start(id) => {
                        if let Some(group) = &mut writers[id] {
                            group.release();
                        }
                    }
                    OutputAction::Boundary(id, submitted) => {
                        // A prior drain can still have messages in flight. The
                        // next tile starts a new queue after those messages.
                        if let Some(group) = &mut writers[id] {
                            group.boundary = Some(submitted);
                        }
                    }
                    OutputAction::Emit(id, records) => {
                        let Some(s) = writers[id].as_mut() else {
                            continue;
                        };
                        if s.waiting() {
                            if !abandoned {
                                s.pending.push(records);
                            }
                        } else {
                            s.emit(records);
                        }
                        s.submitted += 1;
                    }
                    OutputAction::FailedClose(reply) => {
                        // A failed close ran the queued records up to its error.
                        for group in writers.iter_mut().flatten() {
                            group.release();
                        }
                        writers.fill_with(|| None);
                        let _ = reply.send(());
                    }
                    OutputAction::Abandon(reply) => {
                        // Late messages keep their slot id. Let an activated
                        // queue finish its records, without flushing a tail.
                        abandoned = true;
                        for slot in &mut writers {
                            if slot
                                .as_ref()
                                .is_some_and(|group| !group.started || group.waiting())
                            {
                                *slot = None;
                            }
                        }
                        let _ = reply.send(());
                    }
                    OutputAction::Finish(id, reply) => {
                        let res = (|| -> Result<usize, WriterError> {
                            if let Some(mut group) = writers[id].take() {
                                if !abandoned {
                                    group.release();
                                }
                                if let Some(e) = group.error {
                                    return Err(e);
                                }
                                if !abandoned {
                                    for w in &mut group.output {
                                        w.finish()?;
                                    }
                                }
                            }
                            Ok(id)
                        })();
                        let _ = reply.send(res);
                    }
                }
            }
        })?;
    Ok(tx)
}
fn disconnected<T>(_: T) -> WriterError {
    WriterError::new("java.io.IOException", "FASTQ output closed")
}
struct FileQueue {
    sender: mpsc::SyncSender<OutputAction>,
    id: usize,
}
impl Writer<QueuedPacket> for FileQueue {
    fn write(&mut self, item: QueuedPacket) -> Result<(), WriterError> {
        let (bytes, result) = match item {
            Ok(bytes) => (bytes, Ok(())),
            Err(failure) => {
                let (prefix, error) = *failure;
                (prefix, Err(error))
            }
        };
        if !bytes.is_empty() {
            self.sender
                .send(OutputAction::Emit(self.id, bytes))
                .map_err(disconnected)?;
        }
        result
    }
    fn close(&mut self) -> Result<(), WriterError> {
        let (tx, rx) = mpsc::sync_channel(1);
        self.sender
            .send(OutputAction::Finish(self.id, tx))
            .map_err(disconnected)?;
        rx.recv().map_err(disconnected)??;
        Ok(())
    }
}
// Count from the most recent active batch. Several short tiles can
// accumulate before the next drain. A writer that has not reached its
// threshold must carry that count into the next tile.
struct QueueProgress {
    sender: mpsc::SyncSender<OutputAction>,
    id: usize,
    threshold: i32,
    remaining: i32,
    last: Option<(i32, i32)>,
    submitted: usize,
}
impl QueueProgress {
    fn begin(&mut self, lane: i32, tile: i32) -> Result<(), WriterError> {
        let key = (lane, tile);
        if self.remaining == 0 && self.last != Some(key) {
            self.sender
                .send(OutputAction::Boundary(self.id, self.submitted))
                .map_err(disconnected)?;
            self.remaining = self.threshold;
        }
        self.last = Some(key);
        Ok(())
    }
    fn submitted(&mut self) -> Result<(), WriterError> {
        self.submitted += 1;
        if self.remaining > 0 {
            self.remaining -= 1;
            if self.remaining == 0 {
                self.sender
                    .send(OutputAction::Start(self.id))
                    .map_err(disconnected)?;
            }
        }
        Ok(())
    }
}
struct ClusterToFastqWriter {
    encoder: Rc<dyn ReadNameEncoder>,
    limits: [i32; 3],
    sink: PooledWriter<QueuedPacket>,
    progress: QueueProgress,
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
impl ClusterToFastqWriter {
    fn new(
        program: &IlluminaBasecallsToFastq,
        paths: Vec<PathBuf>,
        limits: [i32; 3],
        capacity: i32,
    ) -> NativeResult<Self> {
        let sender = program
            .streams
            .clone()
            .ok_or("java.lang.NullPointerException")?;
        let (tx, rx) = mpsc::sync_channel(1);
        sender
            .send(OutputAction::Open(paths, program.COMPRESSION_LEVEL, tx))
            .map_err(disconnected)?;
        let id = rx.recv().map_err(disconnected)??;
        let marker = if program.adapters.is_empty() {
            None
        } else {
            Some(AdapterMarker::new(Some(&program.adapters))?)
        };
        let threshold = capacity / 2;
        let progress = QueueProgress {
            sender: sender.clone(),
            id,
            threshold: threshold.max(1),
            remaining: threshold.max(1),
            last: None,
            submitted: 0,
        };
        let sink = program
            .pool
            .as_ref()
            .ok_or("java.lang.NullPointerException")?
            .borrow_mut()
            .pool(
                FileQueue { sender, id },
                WriterQueue::bounded(capacity)?,
                threshold,
            )?;
        Ok(Self {
            encoder: program.encoder.clone().unwrap(),
            limits,
            sink,
            progress,
            trimmingQuality: program.TRIMMING_QUALITY,
            minimum: (!program.null_minimum).then_some(program.MIN_TRIMMED_LENGTH),
            marker,
        })
    }
    fn makeWriter(path: &Path, level: i32) -> Result<Box<dyn FastqOutput>, WriterError> {
        let fail = |e: io::Error| {
            use ruhtsjdk::htsjdk::io::{HtsPath, IOPath};
            let uri = HtsPath::new(&path.to_string_lossy()).map_or_else(
                |_| format!("file://{}", path.display()),
                |p| p.getURI().to_owned(),
            );
            WriterError::withCause(
                "htsjdk.samtools.util.RuntimeIOException",
                format!("Error opening file: {uri}"),
                e.into(),
            )
        };
        let f = File::create(path).map_err(fail)?;
        let out: Box<dyn FastqOutput> = if IOUtil::hasGzipFileExtension(path) {
            Box::new(
                BlockCompressedOutputStream::withCompressionLevel(f, None, level).map_err(fail)?,
            )
        } else {
            Box::new(FastqBuffer::new(Defaults::BUFFER_SIZE as usize, f))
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
        let mut bases = read.get_bases();
        let mut quals = read.get_qualities();
        let copy = |v: &Option<SharedBytes>, index: i32| -> Result<_, WriterError> {
            let minimum = self.minimum.ok_or_else(|| WriterError::new(
                "java.lang.NullPointerException",
                r#"Cannot invoke "java.lang.Integer.intValue()" because "this.this$0.MIN_TRIMMED_LENGTH" is null"#,
            ))?;
            let source = v.as_ref().ok_or_else(|| {
                WriterError::new(
                    "java.lang.NullPointerException",
                    r#"Cannot read the array length because "original" is null"#,
                )
            })?;
            let mut data = source.borrow().to_vec();
            data.resize(index.max(minimum) as usize, 0);
            Ok(Some(SharedBytes::new(data)))
        };
        if let Some(q) = self.trimmingQuality {
            let scores = quals.as_ref().ok_or_else(|| {
                WriterError::new(
                    "java.lang.NullPointerException",
                    r#"Cannot read the array length because "quals" is null"#,
                )
            })?;
            let index = TrimmingUtil::findQualityTrimPoint(scores.borrow(), q);
            quals = copy(&quals, index)?;
            bases = copy(&bases, index)?;
        }
        if let Some(marker) = &self.marker {
            let pair = marker
                .findAdapterPairAndIndexForSingleRead(
                    bases.as_ref().map(SharedBytes::borrow),
                    template,
                )
                .map_err(as_writer)?;
            if let Some(hit) = pair {
                quals = copy(&quals, hit.b)?;
                bases = copy(&bases, hit.b)?;
            }
        }
        read.set_bases(bases);
        read.set_qualities(quals);
        Ok(())
    }
    fn writeSingle(name: &str, read: &ReadData, v: &mut Vec<u8>) -> Result<usize, WriterError> {
        let bases = read.get_bases().ok_or_else(|| {
            WriterError::new(
                "java.lang.NullPointerException",
                r#"Cannot read the array length because "bases" is null"#,
            )
        })?;
        let mut quals = read.get_qualities();
        let len = bases.borrow().len();
        // An empty sequence skips the conversion loop. In that case Java
        // first dereferences the quality array after writing the separator.
        if len != 0 {
            let mut q = quals
                .as_mut()
                .ok_or_else(|| {
                    WriterError::new(
                        "java.lang.NullPointerException",
                        r#"Cannot load from byte/boolean array because "quals" is null"#,
                    )
                })?
                .borrow_mut();
            let width = q.len();
            for i in 0..len {
                let raw = q.get_mut(i).ok_or_else(|| {
                    WriterError::new(
                        "java.lang.ArrayIndexOutOfBoundsException",
                        format!("Index {i} out of bounds for length {width}"),
                    )
                })?;
                *raw = SAMUtils::phredToFastqScore(i32::from(*raw as i8)).map_err(|e| {
                    WriterError::new("java.lang.IllegalArgumentException", e.to_string())
                })? as u8;
            }
        }
        let scores = quals.as_ref().map(SharedBytes::borrow);
        v.reserve_exact(name.len() + len + scores.map_or(0, <[u8]>::len) + 6);
        v.push(b'@');
        v.extend_from_slice(name.as_bytes());
        v.push(b'\n');
        v.extend_from_slice(bases.borrow());
        v.extend_from_slice(b"\n+\n");
        v.extend_from_slice(scores.ok_or_else(|| {
            WriterError::new(
                "java.lang.NullPointerException",
                r#"Cannot read the array length because "b" is null"#,
            )
        })?);
        v.push(b'\n');
        Ok(len)
    }
}
impl Writer<Record> for ClusterToFastqWriter {
    fn write(&mut self, record: Record) -> Result<(), WriterError> {
        let mut indices = [0i32; 3];
        let total = self.limits.iter().sum::<i32>();
        let mut packet = Vec::with_capacity(total as usize);
        let result = (|| {
            for i in 0..total {
                let read = record.get_read(i).map_err(as_writer)?.ok_or_else(null)?;
                let kind = match read.borrow().get_read_type().ok_or_else(null)? {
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
                if kind == 0 {
                    self.trimRead(&mut read.borrow_mut(), index + 1)?;
                }
                let pos = self.limits[..kind].iter().sum::<i32>() + index;
                let mut bytes = Vec::new();
                let result = Self::writeSingle(&name, &read.borrow(), &mut bytes);
                if !bytes.is_empty() {
                    packet.push((
                        pos as usize,
                        bytes,
                        name.len(),
                        result.as_ref().copied().unwrap_or(0),
                    ));
                }
                result?;
            }
            Ok(())
        })();
        // The pool reports the first failed record in its original position.
        self.progress.begin(record.get_lane(), record.get_tile())?;
        self.sink.write(match result {
            Ok(()) => Ok(packet),
            Err(error) => Err(Box::new((packet, error))),
        })?;
        self.progress.submitted()
    }
    fn close(&mut self) -> Result<(), WriterError> {
        self.sink.close()
    }
}
impl ConvertedClusterDataWriter<Record> for ClusterToFastqWriter {}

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
struct ClusterDataCodec {}

impl Clone for ClusterDataCodec {
    fn clone(&self) -> Self {
        Self::default()
    }
}

impl SortingCollectionCodec<Rc<ClusterData>> for ClusterDataCodec {
    // SortingCollection passes the active borrowed stream again on every
    // encode/decode call. A clone retains no borrow from the previous run.
    fn setOutputStream(&mut self, _stream: &mut dyn Write) -> io::Result<()> {
        Ok(())
    }

    fn setInputStream(&mut self, _stream: &mut dyn Read) -> io::Result<()> {
        Ok(())
    }

    fn encode(&mut self, data: &Rc<ClusterData>, stream: &mut dyn Write) -> io::Result<()> {
        let mut binary = BinaryCodec::fromOutputStream(stream);
        let count = data.get_num_reads().map_err(io::Error::other)?;
        binary.writeInt(count)?;
        binary.writeInt(data.get_lane())?;
        binary.writeInt(data.get_tile())?;
        binary.writeInt(data.get_x())?;
        binary.writeInt(data.get_y())?;
        binary.writeBoolean(data.is_pf().ok_or_else(|| {
                codec_null(r#"Cannot invoke "java.lang.Boolean.booleanValue()" because the return value of "picard.illumina.parser.ClusterData.isPf()" is null"#)
            })?)?;
        binary.writeString(data.get_matched_barcode().unwrap_or(""), true, true)?;
        for i in 0..count {
            let read = data.get_read(i).map_err(io::Error::other)?.ok_or_else(|| {
                    codec_null(r#"Cannot invoke "picard.illumina.parser.ReadData.getBases()" because "read" is null"#)
                })?;
            let read = read.borrow();
            let bases = read.get_bases();
            let quals = read.get_qualities();
            let bases = bases.ok_or_else(|| {
                codec_null(r#"Cannot read the array length because "bases" is null"#)
            })?;
            let bases = bases.borrow();
            binary.writeInt(bases.len() as i32)?;
            let ty = read.get_read_type().ok_or_else(|| {
                    codec_null(r#"Cannot invoke "picard.illumina.parser.ReadType.name()" because the return value of "picard.illumina.parser.ReadData.getReadType()" is null"#)
                })?;
            binary.writeString(ty.name(), false, false)?;
            // The base is already on the stream when a missing or short
            // qualities array fails. Empty reads never index that array.
            let quals = quals.as_ref().map(|q| q.borrow());
            for (j, &base) in bases.iter().enumerate() {
                binary.writeByte(base)?;
                let q = quals.as_ref().ok_or_else(|| {
                    codec_null(r#"Cannot load from byte/boolean array because "quals" is null"#)
                })?;
                let value = q.get(j).ok_or_else(|| {
                    failure(
                        "java.lang.ArrayIndexOutOfBoundsException",
                        format!("Index {j} out of bounds for length {}", q.len()),
                    )
                })?;
                binary.writeByte(*value)?;
            }
        }
        Ok(())
    }

    fn decode(&mut self, stream: &mut dyn Read) -> io::Result<Option<Rc<ClusterData>>> {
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
        let reads = Rc::new(RefCell::new(Vec::with_capacity(n)));
        let mut cluster = ClusterData::from_reads(Some(Rc::clone(&reads)));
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
            let mut bases = Vec::with_capacity(length);
            let mut quals = Vec::with_capacity(length);
            for _ in 0..length {
                bases.push(binary.readByte()? as u8);
                quals.push(binary.readByte()? as u8);
            }
            read.set_bases(Some(SharedBytes::new(bases)));
            read.set_qualities(Some(SharedBytes::new(quals)));
            reads.borrow_mut().push(Some(Rc::new(RefCell::new(read))));
        }
        Ok(Some(Rc::new(cluster)))
    }
}

struct ClusterDataQueryNameComparator {
    encoder: Rc<dyn ReadNameEncoder>,
}

impl ClusterDataQueryNameComparator {
    fn new(encoder: Rc<dyn ReadNameEncoder>) -> Self {
        Self { encoder }
    }

    fn compare_names(&self, a: &ClusterData, b: &ClusterData) -> JResult<i32> {
        let left = self.encoder.generate_short_name(Some(a))?;
        let right = self.encoder.generate_short_name(Some(b))?;
        // String.compareTo returns the actual UTF-16 unit difference,
        // or the length difference for a common prefix.
        for (x, y) in left.encode_utf16().zip(right.encode_utf16()) {
            if x != y {
                return Ok(i32::from(x) - i32::from(y));
            }
        }
        Ok(left.encode_utf16().count() as i32 - right.encode_utf16().count() as i32)
    }

    fn compare(&self, a: &ClusterData, b: &ClusterData) -> i32 {
        // Both Picard encoders can reject only a null cluster here.
        match self.compare_names(a, b) {
            Ok(order) => order,
            Err(e) => std::panic::panic_any(e),
        }
    }
}

#[test]
fn pooled_writer_reports_first_error_after_prior_bytes() {
    for prefix in [vec![], vec![(1, b"@partial\n".to_vec(), 7, 0)]] {
        let (sender, receiver) = mpsc::sync_channel(4);
        let mut pool = AsyncWriterPool::withThreads(1).unwrap();
        let mut writer = pool
            .pool(
                FileQueue { sender, id: 7 },
                WriterQueue::bounded(16).unwrap(),
                8,
            )
            .unwrap();
        let first = vec![(0, b"@r\nC\n+\n!\n".to_vec(), 1, 1)];
        let cause = WriterError::new("java.lang.NullPointerException", "trim");
        writer.write(Ok(first.clone())).unwrap();
        writer
            .write(Err(Box::new((prefix.clone(), cause.clone()))))
            .unwrap();
        writer
            .write(Ok(vec![(0, b"discarded".to_vec(), 0, 0)]))
            .unwrap();
        let err = pool.close().unwrap_err();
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
        assert_eq!(write.getCause(), Some(&cause));
        for expected in [first, prefix].into_iter().filter(|v| !v.is_empty()) {
            assert!(matches!(receiver.try_recv(),Ok(OutputAction::Emit(7, v)) if v == expected));
        }
        assert!(receiver.try_recv().is_err());
    }
}

#[test]
fn fastq_drop_only_discards_an_uncommitted_tail() {
    for closed in [false, true] {
        let mut bytes = Vec::new();
        {
            let mut writer = FastqBuffer::new(8, &mut bytes);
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
        read.set_bases(bases.map(SharedBytes::new));
        let mut bytes = Vec::new();
        let err = ClusterToFastqWriter::writeSingle("r", &read, &mut bytes).unwrap_err();
        assert_eq!(err.className(), "java.lang.NullPointerException");
        assert_eq!(err.getMessage(), Some(message));
        assert_eq!(bytes, prefix);
    }
}

#[test]
fn single_read_quality_failure_keeps_only_completed_edits() {
    let row = SharedBytes::new(vec![7, 255, 3]);
    let mut read = ReadData::new();
    read.set_bases(Some(row.clone()));
    read.set_qualities(Some(row.clone()));
    let mut bytes = Vec::new();
    let err = ClusterToFastqWriter::writeSingle("r", &read, &mut bytes).unwrap_err();
    assert_eq!(err.className(), "java.lang.IllegalArgumentException");
    assert_eq!(row.borrow(), &[40, 255, 3]);
    assert!(bytes.is_empty());
}
