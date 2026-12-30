//! Port of picard/illumina/IlluminaBasecallsToSam.java.
#![allow(non_snake_case)]
use super::{
    basecalls_converter::{
        ClusterDataConverter, ConvertedClusterDataWriter, SharedWriter, TileProcessor, WriterMap,
    },
    basecalls_converter_builder::{BasecallsConverterBuilder, BuiltBasecallsConverter},
    cluster_data_to_sam_converter::{
        ClusterDataToSamConverter, LaneToReadGroup, MolecularTags, PopulateBarcode,
    },
    custom_adapter_pair::CustomAdapterPair,
    extract_barcodes_program::{ExtractBarcodesProgram, sheet_error},
    parser::{
        cluster_data::ClusterData, read_structure::ReadStructure,
        readers::bcl_quality_evaluation_strategy::BclQualityEvaluationStrategy,
    },
    sorted_basecalls_converter::CodecPrototype,
};
use crate::picard::{
    cmdline::command_line_program::NativeResult as Result,
    util::{
        adapter_marker::MarkerRead,
        clipping_utility::AdapterRef,
        graph_utils::{GraphKey, map_order},
        illumina_util::{IlluminaAdapterId, IlluminaUtil},
        tabbed_text_file_with_header_parser::TabbedTextFileWithHeaderParser,
    },
};
use ruhtsjdk::htsjdk::{
    io::{Writer, WriterError},
    samtools::{
        BAMRecordCodec, SAMFileHeader, SAMFileWriter, SAMFileWriterFactory, SAMFileWriterImpl,
        SAMReadGroupRecord, SAMRecord, SAMRecordComparator, SAMRecordQueryNameComparator,
        SAMWriterError, SortOrder,
        util::{IOUtil, Iso8601Date, SortingCollectionCodec},
    },
};
use rupicard_jdk::java::lang::{
    j_str::JStr,
    throwable::{JResult, JavaException},
};
use std::{
    cell::RefCell,
    io::{self, Read, Write},
    ops::{Deref, DerefMut},
    path::{Path, PathBuf},
    rc::Rc,
    sync::{Arc, Mutex},
};

fn fail(class: &'static str, message: impl Into<JStr>) -> JavaException {
    JavaException {
        class,
        message: Some(message.into()),
    }
}
fn picard(message: impl Into<JStr>) -> JavaException {
    fail("picard.PicardException", message)
}
fn npe() -> JavaException {
    JavaException {
        class: "java.lang.NullPointerException",
        message: None,
    }
}
// The OUTPUT column is a java.io.File. File.getName() retains literal
// "." and ".." names that Path::file_name() discards.
fn library_output(raw: &str, tile: Option<i32>) -> PathBuf {
    let file = super::parser::readers::m_map_backed_iterator_factory::file_path(Path::new(raw));
    let Some(tile) = tile else {
        return file;
    };
    let path = file.to_string_lossy();
    if path == "/" {
        // The root has no parent and its File.getName() is empty.
        return PathBuf::from(format!("{tile}."));
    }
    let (parent, name) = path.split_at(path.rfind('/').map_or(0, |i| i + 1));
    PathBuf::from(format!("{parent}{tile}.{name}"))
}
fn marker(r: SAMRecord) -> MarkerRead {
    Arc::new(Mutex::new(RefCell::new(r)))
}
fn record(slot: &mut Option<MarkerRead>) -> JResult<SAMRecord> {
    // A writer consumes the cluster. The unique case can transfer the
    // record directly. Keep every shared owner in its slot through the
    // entire write, including records with only weak external observers.
    let r = slot.as_mut().ok_or_else(npe)?;
    if Arc::get_mut(r).is_some() {
        let owned = slot.take().ok_or_else(npe)?;
        match Arc::try_unwrap(owned) {
            Ok(cell) => {
                return Ok(cell
                    .into_inner()
                    .unwrap_or_else(|e| e.into_inner())
                    .into_inner());
            }
            Err(shared) => *slot = Some(shared),
        }
    }
    let r = slot.as_ref().ok_or_else(npe)?;
    let guard = r.lock().unwrap_or_else(|e| e.into_inner());
    Ok(guard.borrow().clone())
}

#[derive(Clone)]
pub struct SAMRecordsForCluster {
    pub records: Vec<Option<MarkerRead>>,
}
impl SAMRecordsForCluster {
    pub fn new(numRecords: i32) -> JResult<Self> {
        if numRecords < 0 {
            return Err(fail(
                "java.lang.NegativeArraySizeException",
                numRecords.to_string(),
            ));
        }
        Ok(Self {
            records: vec![None; numRecords as usize],
        })
    }
}
impl ClusterDataConverter<SAMRecordsForCluster> for ClusterDataToSamConverter {
    fn convertClusterToOutputRecord(
        &mut self,
        c: &mut ClusterData,
    ) -> JResult<SAMRecordsForCluster> {
        ClusterDataToSamConverter::convertClusterToOutputRecord(self, Some(c))
    }
}
pub struct SAMFileWriterWrapper {
    pub writer: Box<dyn SAMFileWriter>,
}
impl SAMFileWriterWrapper {
    pub fn new(writer: Box<dyn SAMFileWriter>) -> Self {
        Self { writer }
    }
}
fn writer_error(e: SAMWriterError) -> WriterError {
    match e.getMessage() {
        Some(m) => WriterError::new(e.className(), m),
        None => WriterError::withoutMessage(e.className()),
    }
}
impl Writer<SAMRecordsForCluster> for SAMFileWriterWrapper {
    fn write(&mut self, mut records: SAMRecordsForCluster) -> std::result::Result<(), WriterError> {
        for rec in &mut records.records {
            self.writer
                .addAlignment(record(rec).map_err(|e| WriterError::withoutMessage(e.class))?)
                .map_err(writer_error)?;
        }
        Ok(())
    }
    fn close(&mut self) -> std::result::Result<(), WriterError> {
        self.writer.close().map_err(writer_error)
    }
}
impl ConvertedClusterDataWriter<SAMRecordsForCluster> for SAMFileWriterWrapper {}
pub struct QueryNameComparator;
impl QueryNameComparator {
    // Only the stock command owns both the converter and the sorter. Its
    // query names are immutable while a run is sorted. No locks or borrows
    // survive a call, including when the full comparator is needed.
    fn append_sort_key(row: &SAMRecordsForCluster, bytes: &mut Vec<u8>) -> bool {
        let Some(Some(first)) = row.records.first() else {
            return false;
        };
        let Ok(guard) = first.try_lock() else {
            return false;
        };
        let Ok(record) = guard.try_borrow() else {
            return false;
        };
        SAMRecordQueryNameComparator::appendSortKey(&record, bytes)
    }
    pub fn compare(&self, a: &SAMRecordsForCluster, b: &SAMRecordsForCluster) -> JResult<i32> {
        fn first(s: &SAMRecordsForCluster) -> JResult<Option<&MarkerRead>> {
            s.records.first().map(Option::as_ref).ok_or_else(|| {
                fail(
                    "java.lang.ArrayIndexOutOfBoundsException",
                    "Index 0 out of bounds for length 0",
                )
            })
        }
        // Java evaluates both array accesses before the HTSJDK comparator
        // dereferences either SAMRecord. An empty right array can fail first.
        let left = first(a)?;
        let right = first(b)?;
        let left = left.ok_or_else(|| {
            fail(
                "java.lang.NullPointerException",
                r#"Cannot invoke "htsjdk.samtools.SAMRecord.getReadName()" because "samRecord1" is null"#,
            )
        })?;
        let right = right.ok_or_else(|| {
            fail(
                "java.lang.NullPointerException",
                r#"Cannot invoke "htsjdk.samtools.SAMRecord.getReadName()" because "samRecord2" is null"#,
            )
        })?;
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
            return Err(fail(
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
    fn missing_alignment() -> JavaException {
        fail(
            "java.lang.NullPointerException",
            r#"Cannot invoke "htsjdk.samtools.SAMRecord.getReadLength()" because "alignment" is null"#,
        )
    }
    pub fn encode(&mut self, val: &SAMRecordsForCluster) -> Result<()> {
        self.check(val)?;
        for r in &val.records {
            let guard = r
                .as_ref()
                .ok_or_else(Codec::missing_alignment)?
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
        *ret.records.first_mut().ok_or_else(|| {
            fail(
                "java.lang.ArrayIndexOutOfBoundsException",
                "Index 0 out of bounds for length 0",
            )
        })? = Some(marker(first));
        for i in 1..n {
            let r = read()?.ok_or_else(|| {
                fail(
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
// The sorting API passes borrowed streams on each operation. Use the BAM
// codec's stream-taking overloads to avoid retaining those borrows.
#[derive(Clone)]
struct SpillCodec(Codec<'static>);
impl SortingCollectionCodec<SAMRecordsForCluster> for SpillCodec {
    fn encode(&mut self, v: &SAMRecordsForCluster, s: &mut dyn Write) -> io::Result<()> {
        self.0.check(v).map_err(io::Error::other)?;
        for r in &v.records {
            let guard = r
                .as_ref()
                .ok_or_else(Codec::missing_alignment)
                .map_err(io::Error::other)?
                .lock()
                .unwrap_or_else(|e| e.into_inner());
            SortingCollectionCodec::encode(&mut self.0.bamCodec, &*guard.borrow(), s)?;
        }
        Ok(())
    }
    fn decode(&mut self, s: &mut dyn Read) -> io::Result<Option<SAMRecordsForCluster>> {
        Codec::group(self.0.numRecords, || {
            Ok(SortingCollectionCodec::decode(&mut self.0.bamCodec, s)?)
        })
        .map_err(|e| io::Error::other(e.to_string()))
    }
}
type Header = Vec<(String, Option<String>)>;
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
    pub NUM_PROCESSORS: i32,
    pub FIRST_TILE: Option<i32>,
    pub TILE_LIMIT: Option<i32>,
    pub PROCESS_SINGLE_TILE: Option<i32>,
    pub APPLY_EAMSS_FILTER: bool,
    pub MAX_READS_IN_RAM_PER_TILE: i32,
    pub INCLUDE_NON_PF_READS: bool,
    pub IGNORE_UNEXPECTED_BARCODES: bool,
    pub MOLECULAR_INDEX_TAG: Option<String>,
    pub MOLECULAR_INDEX_BASE_QUALITY_TAG: Option<String>,
    pub TAG_PER_MOLECULAR_INDEX: MolecularTags,
    pub BARCODE_POPULATION_STRATEGY: Option<PopulateBarcode>,
    pub INCLUDE_BARCODE_QUALITY: bool,
    pub SORT: bool,
    pub MATCH_BARCODES_INLINE: bool,
    pub MAX_RECORDS_IN_RAM: i32,
    pub TMP_DIR: Vec<PathBuf>,
    pub REFERENCE_SEQUENCE: Option<PathBuf>,
    null_processors: bool,
    null_sort: bool,
    null_inline: bool,
    barcodeSamWriterMap: Writers,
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
            NUM_PROCESSORS: 0,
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
            SORT: true,
            MATCH_BARCODES_INLINE: false,
            MAX_RECORDS_IN_RAM: SAMFileWriterImpl::getDefaultMaxRecordsInRam(),
            TMP_DIR: vec![std::env::temp_dir()],
            REFERENCE_SEQUENCE: None,
            null_processors: false,
            null_sort: false,
            null_inline: false,
            barcodeSamWriterMap: Default::default(),
            readStructure: None,
            basecallsConverter: None,
            laneToReadGroupId: Default::default(),
        }
    }
}
impl IlluminaBasecallsToSam {
    // Delay each boxed argument's null failure until Java unboxes it. In
    // particular, MATCH_BARCODES_INLINE is read after opening the writers.
    #[doc(hidden)]
    pub fn set_null_arguments(&mut self, processors: bool, sort: bool, inline: bool) {
        self.null_processors = processors;
        self.null_sort = sort;
        self.null_inline = inline;
    }

    fn checked_sort(&self) -> JResult<bool> {
        if self.null_sort {
            return Err(fail(
                "java.lang.NullPointerException",
                "Cannot invoke \"java.lang.Boolean.booleanValue()\" because \"this.SORT\" is null",
            ));
        }
        Ok(self.SORT)
    }

    fn run_offset(millis: i64) -> i32 {
        rupicard_jdk::java::util::date::local_offset_seconds(millis.div_euclid(1000))
    }

    #[doc(hidden)]
    pub fn local_run_date(millis: i64) -> i64 {
        // For a repeated wall time choose the later occurrence. For a gap
        // apply the preceding offset, letting the time roll forward.
        let offset = |t| i64::from(Self::run_offset(t)) * 1000;
        let later = millis - offset(millis + 86_400_000);
        if later + offset(later) == millis {
            later
        } else {
            millis - offset(millis - 86_400_000)
        }
    }

    pub fn customCommandLineValidation(&mut self) -> Result<Option<Vec<String>>> {
        if self.null_processors {
            return Err(fail("java.lang.NullPointerException",
                "Cannot invoke \"java.lang.Integer.intValue()\" because \"this.NUM_PROCESSORS\" is null").into());
        }
        if self.NUM_PROCESSORS <= 0 {
            self.NUM_PROCESSORS = self
                .NUM_PROCESSORS
                .wrapping_add(std::thread::available_parallelism().map_or(1, |n| n.get() as i32))
        }
        if self.BARCODE_PARAMS.is_some() {
            self.LIBRARY_PARAMS = self.BARCODE_PARAMS.clone()
        }
        self.base.INPUT_PARAMS_FILE = self.LIBRARY_PARAMS.clone();
        if self.MAX_READS_IN_RAM_PER_TILE != -1 {
            self.MAX_RECORDS_IN_RAM = self
                .MAX_READS_IN_RAM_PER_TILE
                .wrapping_mul(self.NUM_PROCESSORS)
        }
        let mut m = Vec::<String>::new();
        self.readStructure = Some(ReadStructure::parse(self.base.READ_STRUCTURE.as_deref())?);
        let s = self.readStructure.as_ref().unwrap();
        if s.has_sample_barcode() && self.LIBRARY_PARAMS.is_none() {
            m.push("BARCODE_PARAMS or LIBRARY_PARAMS is missing.  If READ_STRUCTURE contains a B (barcode) then either LIBRARY_PARAMS or BARCODE_PARAMS(deprecated) must be provided!".into());
        }
        if self.READ_GROUP_ID.is_none() {
            let run = self.RUN_BARCODE.as_deref().ok_or_else(|| {
                fail(
                    "java.lang.NullPointerException",
                    "Cannot invoke \"String.length()\" because \"this.RUN_BARCODE\" is null",
                )
            })?;
            self.READ_GROUP_ID = Some(String::from_utf16_lossy(
                &run.encode_utf16().take(5).collect::<Vec<_>>(),
            ));
        }
        for &lane in self.base.lanes_for_iteration()? {
            self.laneToReadGroupId.borrow_mut().insert(
                lane,
                format!("{}.{lane}", self.READ_GROUP_ID.as_deref().unwrap()),
            );
        }
        let tags = self.TAG_PER_MOLECULAR_INDEX.borrow().len();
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
            self.RUN_START_DATE.map(|t| {
                // Java shows the full local wall time, but the numeric suffix
                // omits any offset seconds used by historical time zones.
                let offset = Self::run_offset(t);
                let mut date = Iso8601Date::fromDate(t).withTimezoneOffset(offset / 60);
                if offset % 60 != 0 {
                    date.setTime(date.getTime().wrapping_add(i64::from(offset % 60) * 1000));
                }
                date.toString()
            }),
        ));
        Ok(params)
    }
    pub fn buildSamFileWriter(
        &self,
        output: &Path,
        sampleAlias: Option<&str>,
        libraryName: Option<&str>,
        params: &Header,
        presorted: bool,
    ) -> Result<SAMFileWriterWrapper> {
        IOUtil::assertFileIsWritable(output).map_err(|e| fail(e.className(), e.getMessage()))?;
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
                .map_err(|e| fail("java.lang.IllegalArgumentException", e))?;
        }
        let w = SAMFileWriterFactory::new()
            .makeWriter(h, presorted, output, self.REFERENCE_SEQUENCE.as_deref())
            .map_err(writer_error)?;
        Ok(SAMFileWriterWrapper::new(Box::new(w)))
    }
    fn libraryPath(&self) -> Result<String> {
        use super::parser::readers::m_map_backed_iterator_factory::{absolute_path, file_path};
        let file = file_path(Path::new(self.LIBRARY_PARAMS.as_deref().ok_or_else(npe)?));
        Ok(absolute_path(&file).display().to_string())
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
            return Err(picard(format!(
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
            return Err(picard(format!("Illegal ReadGroup tags in library params(barcode params) file({}) Offending headers = {}",self.libraryPath()?,forbidden.join(", "))).into());
        }
        for c in columns {
            if c.encode_utf16().count() > 2 {
                return Err(picard(format!("Column label ({c}) unrecognized.  Library params(barcode params) can only contain the columns (OUTPUT, LIBRARY_NAME, SAMPLE_ALIAS, BARCODE, BARCODE_<X> where X is a positive integer) OR two letter RG tags!")).into());
            }
        }
        Ok(())
    }
    pub fn populateWritersFromLibraryParams(&mut self) -> Result<()> {
        let path = self.LIBRARY_PARAMS.as_deref().ok_or_else(|| {
            fail(
                "java.lang.NullPointerException",
                "Cannot invoke \"java.nio.file.Path.getFileName()\" because \"path\" is null",
            )
        })?;
        let p = TabbedTextFileWithHeaderParser::file(path).map_err(sheet_error)?;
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
                return Err(picard(format!("LIBRARY_PARAMS(BARCODE_PARAMS) file {path} does not have column BARCODE or BARCODE_1.")).into());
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
        let it = p.iterator().map_err(sheet_error)?;
        while it.hasNext().map_err(sheet_error)? {
            rows.push(it.next().map_err(sheet_error)?)
        }
        let mut capacity = rows.len().max(1).next_power_of_two();
        self.barcodeSamWriterMap = Default::default();
        for row in rows {
            let values = cols
                .iter()
                .map(|c| row.getField(c.as_str()).map(|s| s.map(str::to_owned)))
                .collect::<std::result::Result<Vec<_>, _>>()?;
            let key = if values.is_empty() || values.iter().any(|s| s.as_deref() == Some("N")) {
                None
            } else {
                // A table can change between validation and writer setup.
                // StringUtil.join rejects a missing value before opening this row.
                Some(
                    values
                        .iter()
                        .map(Option::as_deref)
                        .collect::<Option<String>>()
                        .ok_or_else(|| {
                            fail(
                                "java.lang.NullPointerException",
                                r#"Cannot invoke "Object.toString()" because "obj" is null"#,
                            )
                        })?,
                )
            };
            if self
                .barcodeSamWriterMap
                .borrow()
                .iter()
                .any(|(k, _)| k == &key)
            {
                return Err(picard(format!("Row for barcode {} appears more than once in LIBRARY_PARAMS or BARCODE_PARAMS file {path}",key.as_deref().unwrap_or("null"))).into());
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
            let out = library_output(
                row.getField("OUTPUT")?.ok_or_else(npe)?,
                self.PROCESS_SINGLE_TILE,
            );
            let w = self.buildSamFileWriter(
                &out,
                row.getField("SAMPLE_ALIAS")?,
                row.getField("LIBRARY_NAME")?,
                &params,
                self.checked_sort()?,
            )?;
            let mut map = self.barcodeSamWriterMap.borrow_mut();
            let bucket = |key: &Option<String>, size: usize| {
                let h = key.graph_hash() as u32;
                (h ^ (h >> 16)) as usize & (size - 1)
            };
            if capacity < 64
                && map
                    .iter()
                    .filter(|(k, _)| bucket(k, capacity) == bucket(&key, capacity))
                    .count()
                    >= 8
            {
                capacity *= 2
            }
            map.push((key, Some(Rc::new(RefCell::new(w)))));
        }
        if self.barcodeSamWriterMap.borrow().is_empty() {
            return Err(picard(format!(
                "LIBRARY_PARAMS(BARCODE_PARAMS) file {path} does have any data rows."
            ))
            .into());
        }
        // The writer map is constructed with load factor 1, so the usual
        // three-quarter resize threshold does not apply here.
        self.barcodeSamWriterMap.borrow_mut().sort_by_key(|(k, _)| {
            let h = k.graph_hash() as u32;
            (h ^ (h >> 16)) as usize & (capacity - 1)
        });
        p.close();
        Ok(())
    }
    pub fn initialize(&mut self) -> Result<()> {
        let dir = self.base.BASECALLS_DIR.as_deref().map(PathBuf::from);
        IOUtil::assertDirectoryIsReadableNullable(dir.as_deref())
            .map_err(|e| fail(e.className(), e.getMessage()))?;
        if let Some(p) = &self.BARCODES_DIR {
            IOUtil::assertDirectoryIsReadable(p).map_err(|e| fail(e.className(), e.getMessage()))?
        }
        if let Some(p) = &self.OUTPUT {
            IOUtil::assertFileIsWritable(p).map_err(|e| fail(e.className(), e.getMessage()))?
        }
        if let Some(p) = &self.LIBRARY_PARAMS {
            IOUtil::assertFileIsReadable(p).map_err(|e| fail(e.className(), e.getMessage()))?
        }
        if let Some(path) = &self.OUTPUT {
            self.barcodeSamWriterMap = Default::default();
            let w = self.buildSamFileWriter(
                path,
                self.SAMPLE_ALIAS.as_deref(),
                self.LIBRARY_NAME.as_deref(),
                &self.buildSamHeaderParameters(None)?,
                self.checked_sort()?,
            )?;
            let shared: SharedWriter<_> = Rc::new(RefCell::new(w));
            self.barcodeSamWriterMap
                .borrow_mut()
                .push((None, Some(shared)));
        } else {
            self.populateWritersFromLibraryParams()?
        }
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
            Some(self.barcodeSamWriterMap.clone()),
        );
        b.withBarcodesDir(self.BARCODES_DIR.as_deref())
            .withDemultiplex(demux)
            .numProcessors(self.NUM_PROCESSORS)
            .firstTile(self.FIRST_TILE)
            .tileLimit(self.TILE_LIMIT)
            .withApplyEamssFiltering(self.APPLY_EAMSS_FILTER)
            .withIncludeNonPfReads(self.INCLUDE_NON_PF_READS)
            .withIgnoreUnexpectedBarcodes(self.IGNORE_UNEXPECTED_BARCODES)
            .withBclQualityEvaluationStrategy(Some(self.bclQualityEvaluationStrategy.clone()))
            .withMaxRecordsInRam(self.MAX_RECORDS_IN_RAM)?;
        if self.null_inline {
            return Err(fail("java.lang.NullPointerException",
                "Cannot invoke \"java.lang.Boolean.booleanValue()\" because \"this.MATCH_BARCODES_INLINE\" is null").into());
        }
        if self.MATCH_BARCODES_INLINE && demux {
            b.withBarcodeExtractor(Some(Rc::new(self.base.createBarcodeExtractor()?)))
                .withBarcodesDir(None);
        } else {
            b.withBarcodesDir(self.BARCODES_DIR.as_deref().or(dir.as_deref()));
        }
        if self.SORT {
            b.withSorting(
                Some(Rc::new(|a, b| {
                    QueryNameComparator
                        .compare(a, b)
                        .unwrap_or_else(|e| std::panic::panic_any(e))
                })),
                Some(CodecPrototype::new(SpillCodec(Codec::new(count)))),
                Some("picard.illumina.IlluminaBasecallsToSam$SAMRecordsForCluster"),
                Some(self.TMP_DIR.clone()),
            )?;
        }
        self.basecallsConverter = Some(b.build()?);
        let built = self.basecallsConverter.as_mut().unwrap();
        if let BuiltBasecallsConverter::Sorted(sorted) = &mut *built {
            sorted.sort_key = Some(QueryNameComparator::append_sort_key);
        }
        let output = built
            .getLaneFactories()
            .first()
            .ok_or_else(|| {
                fail(
                    "java.lang.ArrayIndexOutOfBoundsException",
                    "Index 0 out of bounds for length 0",
                )
            })?
            .getOutputReadStructure();
        let mut convert = ClusterDataToSamConverter::new(
            self.RUN_BARCODE.as_deref(),
            Some(self.laneToReadGroupId.clone()),
            Some(output),
            Some(&adapters),
            self.BARCODE_POPULATION_STRATEGY,
            self.INCLUDE_BARCODE_QUALITY,
        )?;
        convert
            .withMolecularIndexTag(self.MOLECULAR_INDEX_TAG.as_deref())?
            .withMolecularIndexQualityTag(self.MOLECULAR_INDEX_BASE_QUALITY_TAG.as_deref())?
            .withTagPerMolecularIndex(Some(self.TAG_PER_MOLECULAR_INDEX.clone()))?;
        built.setConverter(Some(Rc::new(RefCell::new(convert))));
        Ok(())
    }
    pub fn doWork(&mut self) -> Result<i32> {
        self.initialize()?;
        let keys = self
            .barcodeSamWriterMap
            .borrow()
            .iter()
            .map(|(k, _)| k.clone())
            .collect::<Vec<_>>();
        // The sorting comparator is infallible in the converter ABI. Preserve a
        // comparator JavaException without replacing it with an ordering result.
        let convert = self.basecallsConverter.as_mut().unwrap();
        let result = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
            convert.processTilesAndWritePerSampleOutputs(Some(&keys))
        }));
        let res = match result {
            Ok(r) => r,
            Err(p) => match p.downcast::<JavaException>() {
                Ok(e) => Err(*e),
                Err(p) => std::panic::resume_unwind(p),
            },
        };
        res.map_err(|e| {
            if e.class == "java.io.IOException" {
                picard("Error converting basecalls to SAM.")
            } else {
                e
            }
        })?;
        if self.base.METRICS_FILE.is_some() && self.MATCH_BARCODES_INLINE {
            ExtractBarcodesProgram::finalizeMetrics(
                &self.base.barcodeToMetrics,
                self.base.noMatchMetric.as_ref().ok_or_else(npe)?,
            );
            self.base.outputMetrics()?;
        }
        Ok(0)
    }
}
