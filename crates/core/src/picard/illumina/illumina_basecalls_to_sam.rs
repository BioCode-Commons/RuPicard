//! Port of picard/illumina/IlluminaBasecallsToSam.java.
#![allow(non_snake_case)]
use super::{
    basecalls_converter::{
        ConvertedClusterDataWriter, OpenWriter, TileProcessor, WriterMap, WriterThreads, thrown,
        writer_error, writer_threads,
    },
    basecalls_converter_builder::{BasecallsConverterBuilder, BuiltBasecallsConverter},
    cluster_data_to_sam_converter::{ClusterDataToSamConverter, LaneToReadGroup, PopulateBarcode},
    custom_adapter_pair::CustomAdapterPair,
    extract_barcodes_program::ExtractBarcodesProgram,
    extract_illumina_barcodes::{missing_params, unboxed},
    parser::{
        read_structure::ReadStructure,
        readers::bcl_quality_evaluation_strategy::BclQualityEvaluationStrategy,
    },
    sorted_basecalls_converter::CodecPrototype,
};
use crate::helpers::paths::absolute_path;
use crate::helpers::{
    exceptions::{self, error, picard_error},
    lifecycle,
    written_reads::WrittenReads,
};
use crate::picard::{
    cmdline::command_line_program::NativeResult as Result,
    util::{
        adapter_marker::MarkerRead,
        clipping_utility::AdapterRef,
        graph_utils::map_order,
        illumina_util::{IlluminaAdapterId, IlluminaUtil},
        tabbed_text_file_with_header_parser::TabbedTextFileWithHeaderParser,
    },
};
use ruhtsjdk::htsjdk::samtools::util::{Iso8601Date, parallelism::java_processors};
use ruhtsjdk::htsjdk::{
    io::{Writer, WriterError},
    samtools::{
        BAMRecordCodec, SAMFileHeader, SAMFileWriter, SAMFileWriterFactory, SAMFileWriterImpl,
        SAMReadGroupRecord, SAMRecord, SAMRecordComparator, SAMRecordQueryNameComparator,
        SAMWriterError, SortOrder,
        util::{IOUtil, SortingCollectionCodec},
    },
};
use rupicard_jdk::java::{
    lang::{
        j_str::JStr,
        throwable::{JResult, JavaException},
    },
    util::{date, hash_map::JavaHashMap},
};
use std::{
    cell::RefCell,
    io::{self, Read, Write},
    ops::{Deref, DerefMut},
    path::{Path, PathBuf},
    rc::Rc,
    sync::{Arc, Mutex},
};

fn npe() -> JavaException {
    exceptions::without_message("java.lang.NullPointerException")
}
fn no_record() -> JavaException {
    error(
        "java.lang.ArrayIndexOutOfBoundsException",
        "Index 0 out of bounds for length 0",
    )
}
pub fn marker(r: SAMRecord) -> MarkerRead {
    Arc::new(Mutex::new(RefCell::new(r)))
}

#[derive(Clone)]
pub struct SAMRecordsForCluster {
    pub records: Vec<Option<MarkerRead>>,
    /// The name of the first record, for a comparison without its lock.
    name: Box<str>,
    ascii: bool,
}
impl SAMRecordsForCluster {
    pub fn new(numRecords: i32) -> JResult<Self> {
        if numRecords < 0 {
            return Err(error(
                "java.lang.NegativeArraySizeException",
                numRecords.to_string(),
            ));
        }
        Ok(Self {
            records: vec![None; numRecords as usize],
            name: "".into(),
            ascii: true,
        })
    }
    /// Set the first record, which the order of the clusters depends on.
    pub fn set_first(&mut self, record: SAMRecord) -> JResult<()> {
        let slot = self.records.first_mut().ok_or_else(no_record)?;
        self.name = record
            .tryGetReadName()
            .map_err(exceptions::record_error)?
            .unwrap_or_default()
            .into();
        self.ascii = self.name.is_ascii();
        *slot = Some(marker(record));
        Ok(())
    }
}
pub struct SAMFileWriterWrapper {
    pub writer: Box<dyn SAMFileWriter>,
    file: PathBuf,
    written: WrittenReads,
}
impl SAMFileWriterWrapper {
    pub fn new(writer: Box<dyn SAMFileWriter>, file: PathBuf) -> Self {
        Self {
            writer,
            file,
            written: WrittenReads::default(),
        }
    }
}
fn sam_error(e: SAMWriterError) -> WriterError {
    writer_error(&exceptions::of(&e))
}
impl Writer<SAMRecordsForCluster> for SAMFileWriterWrapper {
    // Equivalence: EQP-HELD-MARKS
    fn write(&mut self, records: SAMRecordsForCluster) -> std::result::Result<(), WriterError> {
        for read in records.records {
            let read = read.ok_or_else(|| {
                let text = r#"Cannot invoke "htsjdk.samtools.SAMRecord.setHeaderStrict(htsjdk.samtools.SAMFileHeader)" because "alignment" is null"#;
                WriterError::new("java.lang.NullPointerException", text)
            })?;
            let written = self.written.write(read, &mut *self.writer);
            written.map_err(sam_error)?;
        }
        Ok(())
    }
    // Equivalence: EQP-HELD-MARKS
    fn close(&mut self) -> std::result::Result<(), WriterError> {
        self.written.update();
        self.writer.close().map_err(sam_error)
    }
}
impl ConvertedClusterDataWriter<SAMRecordsForCluster> for SAMFileWriterWrapper {
    fn files(&self) -> &[PathBuf] {
        std::slice::from_ref(&self.file)
    }
    fn settle(&mut self) -> std::result::Result<(), WriterError> {
        self.writer.settle().map_err(sam_error)
    }
    // Equivalence: EQP-ADAPTER-ORDER
    fn can_change(&mut self) -> bool {
        self.written.can_change()
    }
    // Equivalence: EQP-ADAPTER-ORDER
    fn freeze(&mut self, frozen: bool) {
        self.written.frozen = frozen;
    }
}
pub struct QueryNameComparator;
impl QueryNameComparator {
    pub fn compare(&self, a: &SAMRecordsForCluster, b: &SAMRecordsForCluster) -> JResult<i32> {
        fn first(s: &SAMRecordsForCluster) -> JResult<&MarkerRead> {
            s.records
                .first()
                .ok_or_else(no_record)?
                .as_ref()
                .ok_or_else(npe)
        }
        let left = first(a)?;
        let right = first(b)?;
        // The sorting only needs the sign of Java's difference. For ASCII names it is
        // that of the first two bytes that differ, or else of the lengths.
        let order = if a.ascii && b.ascii {
            a.name.as_bytes().cmp(b.name.as_bytes()) as i32
        } else {
            SAMRecordQueryNameComparator::compareReadNames(&a.name, &b.name)
        };
        if order != 0 {
            return Ok(order);
        }
        // AdapterMarker locks two distinct reads in address order. Always
        // pass the original operand order to HTSJDK, including aliased reads.
        let cmp = SAMRecordQueryNameComparator;
        let result = if Arc::ptr_eq(left, right) {
            let guard = left.lock().unwrap_or_else(|e| e.into_inner());
            let record = guard.borrow();
            cmp.compare(&record, &record)
        } else {
            let reverse = Arc::as_ptr(left) > Arc::as_ptr(right);
            let (x, y) = if reverse {
                (right, left)
            } else {
                (left, right)
            };
            let x = x.lock().unwrap_or_else(|e| e.into_inner());
            let y = y.lock().unwrap_or_else(|e| e.into_inner());
            let (x, y) = (x.borrow(), y.borrow());
            if reverse {
                cmp.compare(&y, &x)
            } else {
                cmp.compare(&x, &y)
            }
        };
        result.map_err(|e| JavaException {
            class: e.className(),
            message: e.getMessageOrNull().map(JStr::from),
        })
    }
}
pub struct Codec<'a> {
    bamCodec: BAMRecordCodec<'a>,
    numRecords: i32,
}
impl<'a> Codec<'a> {
    pub fn withCodec(numRecords: i32, bamCodec: BAMRecordCodec<'a>) -> Self {
        Self {
            numRecords,
            bamCodec,
        }
    }
    pub fn new(numRecords: i32) -> Self {
        Self::withCodec(numRecords, BAMRecordCodec::new(None))
    }
    pub fn setOutputStream(&mut self, os: impl Write + 'a) {
        self.bamCodec.setOutputStream(os)
    }
    pub fn setInputStream(&mut self, is: impl Read + 'a) {
        self.bamCodec.setInputStream(is)
    }
    fn check(&self, val: &SAMRecordsForCluster) -> JResult<()> {
        if val.records.len() as i32 != self.numRecords {
            return Err(error(
                "java.lang.IllegalStateException",
                format!(
                    "Expected number of clusters {} != actual {}",
                    self.numRecords,
                    val.records.len()
                ),
            ));
        }
        Ok(())
    }
    pub fn encode(&mut self, val: &SAMRecordsForCluster) -> Result<()> {
        self.check(val)?;
        for r in &val.records {
            let guard = r
                .as_ref()
                .ok_or_else(npe)?
                .lock()
                .unwrap_or_else(|e| e.into_inner());
            self.bamCodec.encode(&mut guard.borrow_mut())?;
        }
        Ok(())
    }
    fn group(
        n: i32,
        mut read: impl FnMut() -> Result<Option<SAMRecord>>,
    ) -> Result<Option<SAMRecordsForCluster>> {
        let Some(first) = read()? else {
            return Ok(None);
        };
        let mut ret = SAMRecordsForCluster::new(n)?;
        ret.set_first(first)?;
        for i in 1..n {
            let r = read()?.ok_or_else(|| {
                error(
                    "java.lang.IllegalStateException",
                    format!("Expected to read {n} records but read only {i}"),
                )
            })?;
            ret.records[i as usize] = Some(marker(r));
        }
        Ok(Some(ret))
    }
    pub fn decode(&mut self) -> Result<Option<SAMRecordsForCluster>> {
        Self::group(self.numRecords, || {
            Ok(self
                .bamCodec
                .decode()?
                .map(|r| r.intoSAMRecord())
                .transpose()?)
        })
    }
}
impl Clone for Codec<'_> {
    fn clone(&self) -> Self {
        Self::withCodec(self.numRecords, self.bamCodec.clone())
    }
}
/// The codec of the temporary files. The sorting API passes the stream of each
/// record, and a BAM codec cannot change threads, so this makes a new one.
#[derive(Clone)]
struct SpillCodec {
    numRecords: i32,
}
impl SortingCollectionCodec<SAMRecordsForCluster> for SpillCodec {
    fn encode(&mut self, v: &SAMRecordsForCluster, s: &mut dyn Write) -> io::Result<()> {
        let mut codec = Codec::new(self.numRecords);
        codec.check(v).map_err(io::Error::other)?;
        for r in &v.records {
            let guard = r
                .as_ref()
                .ok_or_else(npe)
                .map_err(io::Error::other)?
                .lock()
                .unwrap_or_else(|e| e.into_inner());
            SortingCollectionCodec::encode(&mut codec.bamCodec, &*guard.borrow(), s)?;
        }
        Ok(())
    }
    fn decode(&mut self, s: &mut dyn Read) -> io::Result<Option<SAMRecordsForCluster>> {
        let mut codec = Codec::new(self.numRecords);
        Codec::group(self.numRecords, || {
            Ok(SortingCollectionCodec::decode(&mut codec.bamCodec, s)?)
        })
        .map_err(|e| io::Error::other(e.to_string()))
    }
}
type Header = Vec<(String, Option<String>)>;
const CLASS: &str = "IlluminaBasecallsToSam";

type Writers = WriterMap<SAMRecordsForCluster>;
pub struct IlluminaBasecallsToSam {
    pub base: ExtractBarcodesProgram,
    pub BARCODES_DIR: Option<PathBuf>,
    pub OUTPUT: Option<PathBuf>,
    pub RUN_BARCODE: Option<String>,
    pub SAMPLE_ALIAS: Option<String>,
    pub READ_GROUP_ID: Option<String>,
    pub LIBRARY_NAME: Option<String>,
    pub SEQUENCING_CENTER: Option<String>,
    pub RUN_START_DATE: Option<i64>,
    pub PLATFORM: Option<String>,
    pub INCLUDE_BC_IN_RG_TAG: bool,
    pub BARCODE_PARAMS: Option<String>,
    pub LIBRARY_PARAMS: Option<String>,
    pub ADAPTERS_TO_CHECK: Vec<IlluminaAdapterId>,
    pub FIVE_PRIME_ADAPTER: Option<String>,
    pub THREE_PRIME_ADAPTER: Option<String>,
    pub NUM_PROCESSORS: Option<i32>,
    pub FIRST_TILE: Option<i32>,
    pub TILE_LIMIT: Option<i32>,
    pub PROCESS_SINGLE_TILE: Option<i32>,
    pub APPLY_EAMSS_FILTER: bool,
    pub MAX_READS_IN_RAM_PER_TILE: i32,
    pub INCLUDE_NON_PF_READS: bool,
    pub IGNORE_UNEXPECTED_BARCODES: bool,
    pub MOLECULAR_INDEX_TAG: Option<String>,
    pub MOLECULAR_INDEX_BASE_QUALITY_TAG: Option<String>,
    pub TAG_PER_MOLECULAR_INDEX: Vec<String>,
    pub BARCODE_POPULATION_STRATEGY: Option<PopulateBarcode>,
    pub INCLUDE_BARCODE_QUALITY: bool,
    pub SORT: Option<bool>,
    pub MATCH_BARCODES_INLINE: Option<bool>,
    pub MAX_RECORDS_IN_RAM: Option<i32>,
    pub TMP_DIR: Vec<PathBuf>,
    pub REFERENCE_SEQUENCE: Option<PathBuf>,
    readStructure: Option<ReadStructure>,
    basecallsConverter: Option<BuiltBasecallsConverter<SAMRecordsForCluster>>,
    bclQualityEvaluationStrategy: Arc<BclQualityEvaluationStrategy>,
    laneToReadGroupId: LaneToReadGroup,
}
impl Deref for IlluminaBasecallsToSam {
    type Target = ExtractBarcodesProgram;
    fn deref(&self) -> &Self::Target {
        &self.base
    }
}
impl DerefMut for IlluminaBasecallsToSam {
    fn deref_mut(&mut self) -> &mut Self::Target {
        &mut self.base
    }
}
impl Default for IlluminaBasecallsToSam {
    fn default() -> Self {
        use IlluminaAdapterId::*;
        let base = ExtractBarcodesProgram::default();
        Self {
            bclQualityEvaluationStrategy: Arc::new(BclQualityEvaluationStrategy::new(
                base.MINIMUM_QUALITY,
            )),
            base,
            BARCODES_DIR: None,
            OUTPUT: None,
            RUN_BARCODE: None,
            SAMPLE_ALIAS: None,
            READ_GROUP_ID: None,
            LIBRARY_NAME: None,
            SEQUENCING_CENTER: None,
            RUN_START_DATE: None,
            PLATFORM: Some("ILLUMINA".into()),
            INCLUDE_BC_IN_RG_TAG: false,
            BARCODE_PARAMS: None,
            LIBRARY_PARAMS: None,
            ADAPTERS_TO_CHECK: vec![INDEXED, DUAL_INDEXED, NEXTERA_V2, FLUIDIGM],
            FIVE_PRIME_ADAPTER: None,
            THREE_PRIME_ADAPTER: None,
            NUM_PROCESSORS: Some(0),
            FIRST_TILE: None,
            TILE_LIMIT: None,
            PROCESS_SINGLE_TILE: None,
            APPLY_EAMSS_FILTER: true,
            MAX_READS_IN_RAM_PER_TILE: -1,
            INCLUDE_NON_PF_READS: true,
            IGNORE_UNEXPECTED_BARCODES: false,
            MOLECULAR_INDEX_TAG: Some("RX".into()),
            MOLECULAR_INDEX_BASE_QUALITY_TAG: Some("QX".into()),
            TAG_PER_MOLECULAR_INDEX: Default::default(),
            BARCODE_POPULATION_STRATEGY: Some(PopulateBarcode::ORPHANS_ONLY),
            INCLUDE_BARCODE_QUALITY: false,
            SORT: Some(true),
            MATCH_BARCODES_INLINE: Some(false),
            MAX_RECORDS_IN_RAM: Some(SAMFileWriterImpl::getDefaultMaxRecordsInRam()),
            TMP_DIR: vec![std::env::temp_dir()],
            REFERENCE_SEQUENCE: None,
            readStructure: None,
            basecallsConverter: None,
            laneToReadGroupId: Default::default(),
        }
    }
}
impl IlluminaBasecallsToSam {
    fn sorting(&self) -> JResult<bool> {
        self.SORT.ok_or_else(|| unboxed("SORT"))
    }
    /// `new java.util.Date(text)`, the way RUN_START_DATE is parsed.
    pub fn parseRunStartDate(text: &str) -> Option<i64> {
        date::parse(text)
    }
    pub fn customCommandLineValidation(&mut self) -> Result<Option<Vec<String>>> {
        let mut processors = self
            .NUM_PROCESSORS
            .ok_or_else(|| unboxed("NUM_PROCESSORS"))?;
        if processors <= 0 {
            processors = processors.wrapping_add(java_processors() as i32);
            self.NUM_PROCESSORS = Some(processors);
        }
        if self.BARCODE_PARAMS.is_some() {
            self.LIBRARY_PARAMS = self.BARCODE_PARAMS.clone()
        }
        self.base.INPUT_PARAMS_FILE = self.LIBRARY_PARAMS.clone();
        if self.MAX_READS_IN_RAM_PER_TILE != -1 {
            let log = lifecycle::log(CLASS);
            log.warn(["Setting deprecated parameter `MAX_READS_IN_RAM_PER_TILE` use ` MAX_RECORDS_IN_RAM` instead"]);
            self.MAX_RECORDS_IN_RAM = Some(self.MAX_READS_IN_RAM_PER_TILE.wrapping_mul(processors))
        }
        let mut m = Vec::<String>::new();
        self.readStructure = Some(ReadStructure::parse(self.base.READ_STRUCTURE.as_deref())?);
        let s = self.readStructure.as_ref().unwrap();
        if s.has_sample_barcode() && self.LIBRARY_PARAMS.is_none() {
            m.push("BARCODE_PARAMS or LIBRARY_PARAMS is missing.  If READ_STRUCTURE contains a B (barcode) then either LIBRARY_PARAMS or BARCODE_PARAMS(deprecated) must be provided!".into());
        }
        if self.READ_GROUP_ID.is_none() {
            let run = self.RUN_BARCODE.as_deref().ok_or_else(|| {
                exceptions::null(
                    r#"Cannot invoke "String.length()" because "this.RUN_BARCODE" is null"#,
                )
            })?;
            self.READ_GROUP_ID = Some(String::from_utf16_lossy(
                &run.encode_utf16().take(5).collect::<Vec<_>>(),
            ));
        }
        for &lane in self.base.lanes_for_iteration()? {
            self.laneToReadGroupId.insert(
                lane,
                format!("{}.{lane}", self.READ_GROUP_ID.as_deref().unwrap()),
            );
        }
        let tags = self.TAG_PER_MOLECULAR_INDEX.len();
        if tags != 0 && tags != s.molecular_barcode.length() as usize {
            m.push("The number of tags given in TAG_PER_MOLECULAR_INDEX does not match the number of molecular indexes in READ_STRUCTURE".into())
        }
        if self.FIVE_PRIME_ADAPTER.is_some() != self.THREE_PRIME_ADAPTER.is_some() {
            m.push("THREE_PRIME_ADAPTER and FIVE_PRIME_ADAPTER must either both be null or both be set.".into())
        }
        if self.PROCESS_SINGLE_TILE.is_some() {
            self.TILE_LIMIT = Some(1);
            self.FIRST_TILE = self.PROCESS_SINGLE_TILE
        }
        let errors = self.base.customCommandLineValidation()?;
        Ok(self.base.collectErrorMessages(&mut m, Some(&errors)))
    }
    pub fn buildSamHeaderParameters(&self, barcodes: Option<&[Option<String>]>) -> Result<Header> {
        let mut params = Vec::new();
        let mut unit = format!(
            "{}.{}",
            self.RUN_BARCODE.as_deref().unwrap_or("null"),
            self.base
                .lanes_for_stream()?
                .iter()
                .map(i32::to_string)
                .collect::<Vec<_>>()
                .join(",")
        );
        if let Some(b) = barcodes {
            let v = b
                .iter()
                .map(|s| s.as_deref().map(JStr::from))
                .collect::<Vec<_>>();
            let barcode = IlluminaUtil::barcodeSeqsToStringList(Some(&v))?.to_string_lossy();
            unit.push('.');
            unit.push_str(&barcode);
            if self.INCLUDE_BC_IN_RG_TAG {
                params.push(("BC".into(), Some(barcode)))
            }
        }
        if self.PLATFORM.is_some() {
            params.push(("PL".into(), self.PLATFORM.clone()))
        }
        params.push(("PU".into(), Some(unit)));
        if self.SEQUENCING_CENTER.is_some() {
            params.push(("CN".into(), self.SEQUENCING_CENTER.clone()))
        }
        params.push((
            "DT".into(),
            self.RUN_START_DATE
                .map(|t| Iso8601Date::fromDate(t).toString()),
        ));
        Ok(params)
    }
    // Equivalence: EQP-TILE-WRITERS
    pub fn buildSamFileWriter(
        &self,
        output: &Path,
        sampleAlias: Option<&str>,
        libraryName: Option<&str>,
        params: &Header,
        presorted: bool,
    ) -> Result<OpenWriter<SAMRecordsForCluster>> {
        IOUtil::assertFileIsWritable(output).map_err(|e| error(e.className(), e.getMessage()))?;
        let mut h = SAMFileHeader::new();
        h.setSortOrder(if presorted {
            SortOrder::queryname
        } else {
            SortOrder::unsorted
        });
        for lane in self.base.lanes_for_stream()? {
            let mut rg = SAMReadGroupRecord::new(format!(
                "{}.{lane}",
                self.READ_GROUP_ID.as_deref().unwrap_or("null")
            ));
            rg.setSample(sampleAlias);
            if libraryName.is_some() {
                rg.setLibrary(libraryName)
            }
            for (key, value) in params {
                if value.is_some() {
                    rg.setAttribute(key, value.as_deref())
                }
            }
            h.addReadGroup(rg)
                .map_err(|e| error("java.lang.IllegalArgumentException", e))?;
        }
        let output = output.to_owned();
        let reference = self.REFERENCE_SEQUENCE.clone();
        Ok(OpenWriter::new(vec![output.clone()], move || {
            let w = SAMFileWriterFactory::new()
                .makeWriter(h, presorted, output.clone(), reference.as_deref())
                .map_err(sam_error)?;
            Ok(Box::new(SAMFileWriterWrapper::new(Box::new(w), output)))
        }))
    }
    fn libraryPath(&self) -> Result<String> {
        Ok(
            absolute_path(self.LIBRARY_PARAMS.as_ref().ok_or_else(npe)?.as_ref())
                .display()
                .to_string(),
        )
    }
    pub fn findAndFilterExpectedColumns(
        &self,
        actual: &[String],
        expected: &[String],
    ) -> Result<Vec<String>> {
        let diff = |a: &[String], b: &[String]| {
            map_order(a)
                .into_iter()
                .filter(|&i| !b.contains(&a[i]))
                .map(|i| a[i].clone())
                .collect::<Vec<_>>()
        };
        let expected_set = map_order(expected)
            .into_iter()
            .map(|i| expected[i].clone())
            .collect::<Vec<_>>();
        let missing = diff(&expected_set, actual);
        if !missing.is_empty() {
            return Err(picard_error(format!(
                "LIBRARY_PARAMS file {} is missing the following columns: {}.",
                self.libraryPath()?,
                missing.join(", ")
            ))
            .into());
        }
        Ok(diff(actual, expected))
    }
    pub fn checkRgTagColumns(&self, columns: &[String]) -> Result<()> {
        let forbidden = self
            .buildSamHeaderParameters(None)?
            .into_iter()
            .map(|(k, _)| k)
            .filter(|s| columns.contains(s))
            .collect::<Vec<_>>();
        if !forbidden.is_empty() {
            return Err(picard_error(format!("Illegal ReadGroup tags in library params(barcode params) file({}) Offending headers = {}",self.libraryPath()?,forbidden.join(", "))).into());
        }
        for c in columns {
            if c.encode_utf16().count() > 2 {
                return Err(picard_error(format!("Column label ({c}) unrecognized.  Library params(barcode params) can only contain the columns (OUTPUT, LIBRARY_NAME, SAMPLE_ALIAS, BARCODE, BARCODE_<X> where X is a positive integer) OR two letter RG tags!")).into());
            }
        }
        Ok(())
    }
    // Equivalence: EQP-FAILED-CONVERSIONS
    pub fn populateWritersFromLibraryParams(
        &self,
        threads: &mut WriterThreads<SAMRecordsForCluster>,
    ) -> Result<Writers> {
        let path = self.LIBRARY_PARAMS.as_deref().ok_or_else(missing_params)?;
        let p = TabbedTextFileWithHeaderParser::file(path)?;
        let n = self
            .readStructure
            .as_ref()
            .ok_or_else(npe)?
            .sample_barcodes
            .length();
        let cols = if n == 1 {
            vec![if p.hasColumn("BARCODE") {
                "BARCODE".to_owned()
            } else if p.hasColumn("BARCODE_1") {
                "BARCODE_1".to_owned()
            } else {
                return Err(picard_error(format!("LIBRARY_PARAMS(BARCODE_PARAMS) file {path} does not have column BARCODE or BARCODE_1.")).into());
            }]
        } else {
            (1..=n).map(|i| format!("BARCODE_{i}")).collect()
        };
        let mut expected = vec![
            "OUTPUT".into(),
            "SAMPLE_ALIAS".into(),
            "LIBRARY_NAME".into(),
        ];
        expected.extend(cols.iter().cloned());
        let actual = p
            .columnLabels()
            .into_iter()
            .collect::<Option<Vec<_>>>()
            .ok_or_else(npe)?;
        let tags = self.findAndFilterExpectedColumns(&actual, &expected)?;
        self.checkRgTagColumns(&tags)?;
        let mut rows = Vec::new();
        let it = p.iterator()?;
        while it.hasNext()? {
            rows.push(it.next()?)
        }
        let mut writers =
            JavaHashMap::with_initial_capacity_and_load_factor(rows.len() as i32, 1.0)
                .expect("the arguments are not negative");
        for row in rows {
            let values = cols
                .iter()
                .map(|c| row.getField(c.as_str()).map(|s| s.map(str::to_owned)))
                .collect::<std::result::Result<Vec<_>, _>>()?;
            let key = if values.is_empty() || values.iter().any(|s| s.as_deref() == Some("N")) {
                None
            } else {
                Some(
                    values
                        .iter()
                        .map(|s| s.as_deref().unwrap_or("null"))
                        .collect::<String>(),
                )
            };
            if writers.contains_key(&key) {
                return Err(picard_error(format!("Row for barcode {} appears more than once in LIBRARY_PARAMS or BARCODE_PARAMS file {path}",key.as_deref().unwrap_or("null"))).into());
            }
            let mut params =
                self.buildSamHeaderParameters((!values.is_empty()).then_some(&values))?;
            for t in &tags {
                let value = row.getField(t.as_str())?.map(str::to_owned);
                if let Some((_, existing)) = params.iter_mut().find(|(k, _)| k == t) {
                    *existing = value
                } else {
                    params.push((t.clone(), value))
                }
            }
            let mut out = PathBuf::from(row.getField("OUTPUT")?.ok_or_else(npe)?);
            if let Some(tile) = self.PROCESS_SINGLE_TILE {
                out.set_file_name(format!(
                    "{tile}.{}",
                    out.file_name().unwrap_or_default().to_string_lossy()
                ))
            }
            let open = self.buildSamFileWriter(
                &out,
                row.getField("SAMPLE_ALIAS")?,
                row.getField("LIBRARY_NAME")?,
                &params,
                self.sorting()?,
            )?;
            writers.put(key, threads.open(open).map_err(thrown)?);
        }
        if writers.is_empty() {
            return Err(picard_error(format!(
                "LIBRARY_PARAMS(BARCODE_PARAMS) file {path} does have any data rows."
            ))
            .into());
        }
        p.close();
        // Picard writes and closes the outputs in the order of its map.
        let mut ordered = Writers::default();
        for (key, writer) in writers {
            ordered.push(key, writer);
        }
        Ok(ordered)
    }
    pub fn initialize(&mut self) -> Result<()> {
        let dir = self.base.BASECALLS_DIR.as_deref().map(PathBuf::from);
        IOUtil::assertDirectoryIsReadableNullable(dir.as_deref())
            .map_err(|e| error(e.className(), e.getMessage()))?;
        if let Some(p) = &self.BARCODES_DIR {
            IOUtil::assertDirectoryIsReadable(p)
                .map_err(|e| error(e.className(), e.getMessage()))?
        }
        if let Some(p) = &self.OUTPUT {
            IOUtil::assertFileIsWritable(p).map_err(|e| error(e.className(), e.getMessage()))?
        }
        if let Some(p) = &self.LIBRARY_PARAMS {
            IOUtil::assertFileIsReadable(p).map_err(|e| error(e.className(), e.getMessage()))?
        }
        let processors = self
            .NUM_PROCESSORS
            .ok_or_else(|| unboxed("NUM_PROCESSORS"))?;
        let mut threads = WriterThreads::new(writer_threads(processors, self.SORT == Some(true)));
        let writers = if let Some(path) = &self.OUTPUT {
            let open = self.buildSamFileWriter(
                path,
                self.SAMPLE_ALIAS.as_deref(),
                self.LIBRARY_NAME.as_deref(),
                &self.buildSamHeaderParameters(None)?,
                self.sorting()?,
            )?;
            let mut writers = Writers::default();
            writers.push(None, threads.open(open).map_err(thrown)?);
            writers
        } else {
            self.populateWritersFromLibraryParams(&mut threads)?
        };
        let structure = self.readStructure.as_ref().ok_or_else(npe)?;
        let count = structure.templates.length();
        let mut adapters = self
            .ADAPTERS_TO_CHECK
            .iter()
            .map(|a| Some(AdapterRef::Illumina(*a)))
            .collect::<Vec<_>>();
        if let (Some(f), Some(t)) = (&self.FIVE_PRIME_ADAPTER, &self.THREE_PRIME_ADAPTER) {
            adapters.push(Some(AdapterRef::Other(Rc::new(RefCell::new(
                CustomAdapterPair::new(Some(f.as_str().into()), Some(t.as_str().into()))?,
            )))));
        }
        let demux = structure.has_sample_barcode();
        let mut b = BasecallsConverterBuilder::new(
            dir.as_deref(),
            Some(self.base.lanes_for_stream()?),
            Some(structure),
            writers,
        );
        b.withBarcodesDir(self.BARCODES_DIR.as_deref())
            .withDemultiplex(demux)
            .numProcessors(processors)
            .firstTile(self.FIRST_TILE)
            .tileLimit(self.TILE_LIMIT)
            .withApplyEamssFiltering(self.APPLY_EAMSS_FILTER)
            .withIncludeNonPfReads(self.INCLUDE_NON_PF_READS)
            .withIgnoreUnexpectedBarcodes(self.IGNORE_UNEXPECTED_BARCODES)
            .withBclQualityEvaluationStrategy(Some(self.bclQualityEvaluationStrategy.clone()))
            .withWriterThreads(threads)
            .withMaxRecordsInRam(
                self.MAX_RECORDS_IN_RAM
                    .ok_or_else(|| unboxed("MAX_RECORDS_IN_RAM"))?,
            )?;
        let inline = self
            .MATCH_BARCODES_INLINE
            .ok_or_else(|| unboxed("MATCH_BARCODES_INLINE"))?;
        if inline && demux {
            b.withBarcodeExtractor(Some(Arc::new(self.base.createBarcodeExtractor()?)))
                .withBarcodesDir(None);
        } else {
            b.withBarcodesDir(self.BARCODES_DIR.as_deref().or(dir.as_deref()));
        }
        if self.sorting()? {
            b.withSorting(
                Arc::new(|a, b| {
                    let order = QueryNameComparator.compare(a, b);
                    order.expect("Every cluster has a first record with a name")
                }),
                CodecPrototype::new(SpillCodec { numRecords: count }),
                self.TMP_DIR.clone(),
            );
        }
        self.basecallsConverter = Some(b.build()?);
        let built = self.basecallsConverter.as_mut().unwrap();
        let output = built
            .getLaneFactories()
            .first()
            .ok_or_else(|| {
                error(
                    "java.lang.ArrayIndexOutOfBoundsException",
                    "Index 0 out of bounds for length 0",
                )
            })?
            .getOutputReadStructure();
        let mut convert = ClusterDataToSamConverter::new(
            self.RUN_BARCODE.as_deref(),
            self.laneToReadGroupId.clone(),
            Some(output),
            Some(&adapters),
            self.BARCODE_POPULATION_STRATEGY,
            self.INCLUDE_BARCODE_QUALITY,
        )?;
        convert
            .withMolecularIndexTag(self.MOLECULAR_INDEX_TAG.as_deref())?
            .withMolecularIndexQualityTag(self.MOLECULAR_INDEX_BASE_QUALITY_TAG.as_deref())?
            .withTagPerMolecularIndex(self.TAG_PER_MOLECULAR_INDEX.clone());
        built.setConverter(Some(Arc::new(convert)));
        let structure = structure.to_string_java()?;
        lifecycle::log(CLASS).info([format!("DONE_READING STRUCTURE IS {structure}")]);
        Ok(())
    }
    pub fn doWork(&mut self) -> Result<i32> {
        self.initialize()?;
        let converter = self.basecallsConverter.as_mut().unwrap();
        converter
            .processTilesAndWritePerSampleOutputs()
            .map_err(|e| {
                if exceptions::is_subclass(e.class(), "java.io.IOException") {
                    exceptions::caused(picard_error("Error converting basecalls to SAM."), e)
                } else {
                    e
                }
            })?;
        if self.base.METRICS_FILE.is_some() && self.MATCH_BARCODES_INLINE == Some(true) {
            ExtractBarcodesProgram::finalizeMetrics(
                &self.base.barcodeToMetrics,
                self.base.noMatchMetric.as_ref().ok_or_else(npe)?,
            );
            self.base.outputMetrics()?;
        }
        Ok(0)
    }
}

#[cfg(test)]
mod tests {
    use super::{super::basecalls_converter::cut_files, *};

    #[test]
    fn null_sort_is_checked_at_the_first_writer() {
        let mut cmd = IlluminaBasecallsToSam {
            SORT: None,
            NUM_PROCESSORS: Some(1),
            ..Default::default()
        };
        cmd.base.BASECALLS_DIR = Some(".".into());
        cmd.base.READ_STRUCTURE = Some("1T".into());
        cmd.base.LANE = Some(vec![1]);
        let err = cmd.customCommandLineValidation().unwrap_err();
        assert_eq!(
            err.to_string(),
            r#"java.lang.NullPointerException: Cannot invoke "String.length()" because "this.RUN_BARCODE" is null"#
        );
        cmd.RUN_BARCODE = Some("FLOW1".into());
        cmd.customCommandLineValidation().unwrap();
        let err = cmd.initialize().unwrap_err();
        assert_eq!(
            err.to_string(),
            r#"java.lang.NullPointerException: Cannot invoke "java.nio.file.Path.getFileName()" because "path" is null"#
        );
        cmd.OUTPUT = Some(std::env::temp_dir().join("null-sort.sam"));
        let err = cmd.initialize().unwrap_err();
        assert_eq!(
            err.to_string(),
            r#"java.lang.NullPointerException: Cannot invoke "java.lang.Boolean.booleanValue()" because "this.SORT" is null"#
        );
    }

    #[test]
    fn clusters_have_the_order_of_their_read_names() {
        let names = [
            "R:1:1101:5:7",
            "R:1:1101:5:70",
            "R:1:1101:50:7",
            "R:1:1101:-5:7",
            "R:1:110:9:9",
            "R",
            "S:1:1:1:1",
            "\u{e4}:1:1",
            "\u{ffff}:1",
            "\u{10000}:1",
        ];
        let cluster = |name: &str| {
            let mut record = SAMRecord::new(None);
            record.setReadName(Some(name));
            let mut cluster = SAMRecordsForCluster::new(1).unwrap();
            cluster.set_first(record).unwrap();
            cluster
        };
        for a in names {
            for b in names {
                let order = QueryNameComparator.compare(&cluster(a), &cluster(b));
                let java = SAMRecordQueryNameComparator::compareReadNames(a, b);
                assert_eq!(order.unwrap().signum(), java.signum(), "{a} {b}");
            }
        }
    }
    #[test]
    fn a_mark_can_go_until_the_file_is_closed() {
        use crate::helpers::written_reads::tests::{Slices, Tags, adapters, read};
        for (count, expected) in [(4, Some(21)), (5, None)] {
            let tags = Tags::default();
            let slices = Slices {
                size: 10,
                pending: Vec::new(),
                tags: tags.clone(),
            };
            let mut writer = SAMFileWriterWrapper::new(Box::new(slices), PathBuf::new());
            let marker = adapters();
            let mut cluster = SAMRecordsForCluster::new(1).unwrap();
            cluster.records[0] = Some(read(0));
            let first = cluster.records[0].as_ref();
            marker.adapterTrimIlluminaSingleRead(first).unwrap();
            Writer::write(&mut writer, cluster).unwrap();
            // They belong to other files. The sixth adapter in all leads to the choice.
            for _ in 0..count {
                let other = read(1);
                marker.adapterTrimIlluminaSingleRead(Some(&other)).unwrap();
            }
            Writer::close(&mut writer).unwrap();
            assert_eq!(*tags.lock().unwrap(), [expected]);
        }
    }
    /// The pool of the library compresses the blocks of a long BAM file, and they
    /// reach the file later. `settle` waits for them.
    #[test]
    fn a_bam_file_can_be_cut_to_what_a_shorter_run_leaves() {
        let path = std::env::temp_dir().join(format!("settle-{}.bam", std::process::id()));
        let open = || {
            let mut header = SAMFileHeader::new();
            header.setSortOrder(SortOrder::unsorted);
            let writer = SAMFileWriterFactory::new().makeWriter(header, true, path.clone(), None);
            SAMFileWriterWrapper::new(Box::new(writer.unwrap()), path.clone())
        };
        // About 40 records fill a block, and their qualities hardly shrink.
        let write = |writer: &mut SAMFileWriterWrapper, records: std::ops::Range<u32>| {
            for i in records {
                let mut state = i;
                let mut random = || {
                    state = state.wrapping_mul(1_103_515_245).wrapping_add(12_345);
                    (state >> 16) as u8
                };
                let mut record = SAMRecord::new(None);
                record.setReadName(Some(format!("R:{i}").as_str()));
                record.setFlags(4);
                record.setReadBases(
                    (0..1000)
                        .map(|_| b"ACGT"[random() as usize % 4])
                        .collect::<Vec<_>>(),
                );
                record.setBaseQualities((0..1000).map(|_| random() % 90).collect::<Vec<_>>());
                let mut cluster = SAMRecordsForCluster::new(1).unwrap();
                cluster.set_first(record).unwrap();
                Writer::write(writer, cluster).unwrap();
            }
        };
        for end in (600..1800).step_by(100) {
            let mut writer = open();
            write(&mut writer, 0..end);
            drop(writer);
            let expected = std::fs::read(&path).unwrap();
            let mut writer = open();
            write(&mut writer, 0..end);
            writer.settle().unwrap();
            let lengths = writer.lengths();
            assert_eq!(lengths, [expected.len() as u64]);
            write(&mut writer, end..end + 400);
            writer.settle().unwrap();
            cut_files(writer.files(), &lengths);
            drop(writer);
            assert!(std::fs::read(&path).unwrap() == expected, "{end} records");
        }
        std::fs::remove_file(&path).unwrap();
    }
}
