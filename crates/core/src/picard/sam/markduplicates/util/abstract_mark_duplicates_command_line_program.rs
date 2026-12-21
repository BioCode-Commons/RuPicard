//! Port of `picard/sam/markduplicates/util/AbstractMarkDuplicatesCommandLineProgram.java` (owner: T15).

use super::optical_duplicate_finder::{BASE, Finder};
use crate::helpers::hts_records as hts;
use crate::picard::cmdline::command_line_program::{Clp, CommonArguments};
use crate::picard::sam::markduplicates::mark_duplicates::CLASS;
use ruhtsjdk::htsjdk::samtools::{
    PgIdGenerator, SAMFileHeader, SAMProgramRecord, ScoringStrategy, SortOrder,
};
use rupicard_boundary::batch::{self, Caps};
use rupicard_boundary::channel::{Fault, Transport};
use rupicard_boundary::value::Value;
use rupicard_boundary::wire::JavaString;
use rupicard_spi::{
    arguments::{self, Target},
    runtime,
};
use std::collections::BTreeMap;

const PARENT: &str = "picard.sam.markduplicates.util.AbstractMarkDuplicatesCommandLineProgram";

pub(crate) struct Options {
    pub common: CommonArguments,
    pub inputs: Vec<String>,
    pub output: String,
    pub metrics: String,
    pub tmp: Vec<String>,
    pub ratio: f64,
    pub assume: Option<SortOrder>,
    pub scoring: ScoringStrategy,
    pub remove: bool,
    pub remove_optical: bool,
    pub tagging: String,
    pub clear_dt: bool,
    pub tag_members: bool,
    pub add_pg: bool,
    pub finder: Finder,
    pub barcodes: [Option<String>; 3],
    pub duplex: bool,
}

fn text(v: Value) -> Result<Option<String>, Fault> {
    match v {
        Value::Null => Ok(None),
        Value::Str(s) | Value::Enum { name: s, .. } => Ok(Some(s.to_string_lossy())),
        _ => Err(Fault::Internal(format!(
            "expected string or enum, got {v:?}"
        ))),
    }
}

fn boolean(v: Value) -> Result<bool, Fault> {
    if let Value::Bool(b) = v {
        Ok(b)
    } else {
        Err(Fault::Internal(format!("expected boolean, got {v:?}")))
    }
}

impl Options {
    pub fn read<T: Transport>(clp: &mut Clp<'_, T>) -> Result<Self, Fault> {
        let Value::List(inputs) = hts::field(clp, PARENT, "INPUT")? else {
            return Err(Fault::Internal("missing INPUT".into()));
        };
        let inputs = inputs
            .into_iter()
            .map(|input| match input {
                Value::Str(s) => s
                    .to_string_exact()
                    .ok_or_else(|| Fault::Internal("invalid INPUT".into())),
                _ => Err(Fault::Internal("non-string INPUT".into())),
            })
            .collect::<Result<Vec<_>, _>>()?;
        let Value::Double(ratio) = hts::field(clp, CLASS, "SORTING_COLLECTION_SIZE_RATIO")? else {
            return Err(Fault::Internal("missing ratio".into()));
        };
        let Value::Int(distance) = hts::field(clp, BASE, "OPTICAL_DUPLICATE_PIXEL_DISTANCE")?
        else {
            return Err(Fault::Internal("missing optical distance".into()));
        };
        let Value::Long(max_set) = hts::field(clp, BASE, "MAX_OPTICAL_DUPLICATE_SET_SIZE")? else {
            return Err(Fault::Internal("missing max set size".into()));
        };
        let assume = text(hts::field(clp, PARENT, "ASSUME_SORT_ORDER")?)?
            .as_deref()
            .map(SortOrder::valueOf)
            .transpose()
            .map_err(Fault::Internal)?;
        let assume = if boolean(hts::field(clp, PARENT, "ASSUME_SORTED")?)? {
            Some(SortOrder::coordinate)
        } else {
            assume
        };
        let scoring = ScoringStrategy::valueOf(
            &text(hts::field(clp, PARENT, "DUPLICATE_SCORING_STRATEGY")?)?.unwrap_or_default(),
        )
        .map_err(Fault::Internal)?;
        let Value::Object { handle, .. } = hts::field(clp, PARENT, "pgTagArgumentCollection")?
        else {
            return Err(Fault::Internal("missing PG options".into()));
        };
        let add_pg = boolean(arguments::field_get(
            clp.ch,
            Target::Object(arguments::Handle(handle)),
            "picard.sam.util.PGTagArgumentCollection",
            "ADD_PG_TAG_TO_READS",
        )?)?;
        runtime::release(clp.ch, handle)?;
        Ok(Self {
            common: hts::common(clp)?,
            inputs,
            output: hts::file(clp, PARENT, "OUTPUT")?,
            metrics: hts::file(clp, PARENT, "METRICS_FILE")?,
            tmp: clp
                .tmp_dir
                .iter()
                .map(JavaString::to_string_lossy)
                .collect(),
            ratio: f64::from_bits(ratio),
            assume,
            scoring,
            add_pg,
            remove: boolean(hts::field(clp, PARENT, "REMOVE_DUPLICATES")?)?,
            remove_optical: boolean(hts::field(clp, CLASS, "REMOVE_SEQUENCING_DUPLICATES")?)?,
            tagging: text(hts::field(clp, CLASS, "TAGGING_POLICY")?)?
                .ok_or_else(|| Fault::Internal("missing tagging policy".into()))?,
            clear_dt: boolean(hts::field(clp, CLASS, "CLEAR_DT")?)?,
            tag_members: boolean(hts::field(clp, CLASS, "TAG_DUPLICATE_SET_MEMBERS")?)?,
            finder: Finder { distance, max_set },
            barcodes: [
                text(hts::field(clp, CLASS, "BARCODE_TAG")?)?,
                text(hts::field(clp, CLASS, "READ_ONE_BARCODE_TAG")?)?,
                text(hts::field(clp, CLASS, "READ_TWO_BARCODE_TAG")?)?,
            ],
            duplex: boolean(hts::field(clp, CLASS, "DUPLEX_UMI")?)?,
        })
    }

    pub fn use_barcodes(&self) -> bool {
        self.barcodes.iter().any(Option::is_some)
    }
}

pub(crate) fn caps(max: i64) -> Result<Caps, Fault> {
    let var = std::env::var_os(batch::ENV);
    let requested = batch::requested(&var.as_deref().into_iter().collect::<Vec<_>>())
        .map_err(Fault::Internal)?;
    Ok(batch::caps(requested, max as u64))
}

#[derive(Default)]
pub(crate) struct Programs {
    ids: Vec<Option<String>>,
    by_id: BTreeMap<Option<String>, usize>,
    chained: Vec<String>,
}

impl Programs {
    pub fn see(&mut self, id: Option<&str>) {
        // PG cardinality is normally tiny. Avoid a per-record allocation.
        if self.ids.last().is_some_and(|v| v.as_deref() == id) {
            return;
        }
        let key = id.map(str::to_owned);
        if !self.by_id.contains_key(&key) {
            self.by_id.insert(key.clone(), self.ids.len());
            self.ids.push(key);
        }
    }

    pub fn chain<T: Transport>(
        &mut self,
        clp: &mut Clp<'_, T>,
        _caps: &Caps,
        header: &mut SAMFileHeader,
    ) -> Result<(), Fault> {
        let mut state = AbstractMarkDuplicatesCommandLineProgram {
            version: clp.version()?.map(|s| s.to_string_lossy()),
            command_line: clp.command_line().map(JavaString::to_string_lossy),
            pg_ids_seen: self.ids.clone(),
            ..Default::default()
        };
        let mapped = state
            .getChainedPgIds(header)
            .map_err(|e| {
                hts::exception(
                    clp.ch,
                    e.class,
                    e.message
                        .as_ref()
                        .map(|s| String::from_utf16_lossy(s.as_units())),
                )
            })?
            .expect("enabled program records");
        self.chained = self.ids.iter().map(|k| mapped[k].clone()).collect();
        Ok(())
    }

    pub fn get(&self, id: Option<&str>) -> Option<String> {
        self.by_id
            .get(&id.map(str::to_owned))
            .map(|&i| self.chained[i].clone())
    }
}

// Shared native operations for collecting metrics from already marked reads.
use super::library_id_generator::LibraryIdGenerator;
use crate::picard::{
    cmdline::command_line_program::NativeResult, sam::duplication_metrics_factory::Metrics,
};
use ruhtsjdk::htsjdk::samtools::{
    SAMRecord,
    metrics::{MetricBase, MetricField, MetricHeader, MetricsFile, StringHeader},
    util::FormatValue,
};

use super::{optical_duplicate_finder::OpticalDuplicateFinder, read_ends::ReadEnds};
use crate::picard::{sam::util::physical_location::PhysicalLocation, util::graph_utils::map_order};
use ruhtsjdk::htsjdk::samtools::{
    FactorySamReader, MergingSamRecordIterator, SAMException, SamFileHeaderMerger,
    SamInputResource, SamMergeError, SamReadIterator, SamReader, SamReaderError, SamReaderFactory,
    SamReaderFactoryOption, ValidationStringency,
    util::{CloseableIterator, Histogram},
};
use rupicard_jdk::java::lang::throwable::{JResult, JavaException};
use std::{cell::RefCell, rc::Rc, sync::Arc};

pub struct SamHeaderAndIterator<'a> {
    pub header: Arc<SAMFileHeader>,
    pub iterator: SamReadIterator<'a>,
}
impl<'a> SamHeaderAndIterator<'a> {
    pub fn new(header: Arc<SAMFileHeader>, iterator: SamReadIterator<'a>) -> Self {
        Self { header, iterator }
    }
}

// A reader's iterator borrows both the reader and the merge translation
// tables. Retain those owners until the iterator is closed or dropped.
#[derive(Default)]
pub struct InputReaders {
    readers: Vec<FactorySamReader<'static>>,
    merger: Option<SamFileHeaderMerger>,
}

struct Merged<'a>(MergingSamRecordIterator<'a>);
impl Iterator for Merged<'_> {
    type Item = Result<SAMRecord, SamReaderError>;
    fn next(&mut self) -> Option<Self::Item> {
        self.0.next().map(|r| {
            r.map_err(|e| match e {
                SamMergeError::Reader(inner) => *inner,
                SamMergeError::Record(record) => SamReaderError::Record(record),
                other => SamReaderError::Indexing(SAMException::withMessage(other.to_string())),
            })
        })
    }
}
impl CloseableIterator for Merged<'_> {
    fn hasNext(&mut self) -> bool {
        self.0.hasNext()
    }
    fn close(&mut self) {
        self.0.close();
    }
}

// SAMFileHeader is shared through Arc in RuHTSJDK. An order override
// must be visible both through the returned header and the record header.
struct Overridden<'a> {
    records: SamReadIterator<'a>,
    header: Arc<SAMFileHeader>,
}
impl Iterator for Overridden<'_> {
    type Item = Result<SAMRecord, SamReaderError>;
    fn next(&mut self) -> Option<Self::Item> {
        self.records.next().map(|r| {
            let mut record = r?;
            record
                .setHeader(self.header.clone())
                .map_err(SamReaderError::Record)?;
            Ok(record)
        })
    }
}
impl CloseableIterator for Overridden<'_> {
    fn hasNext(&mut self) -> bool {
        self.records.hasNext()
    }
    fn close(&mut self) {
        self.records.close();
    }
}

pub struct AbstractMarkDuplicatesCommandLineProgram {
    pub inputs: Vec<String>,
    pub reference: Option<std::path::PathBuf>,
    pub stringency: ValidationStringency,
    pub assume_sort_order: Option<SortOrder>,
    pub assume_sorted: bool,
    pub program_record_id: Option<String>,
    pub program_group_name: Option<String>,
    pub program_group_version: Option<String>,
    pub program_group_command_line: Option<String>,
    pub version: Option<String>,
    pub command_line: Option<String>,
    // Insertion order of the parent's pgIdsSeen HashSet.
    pub pg_ids_seen: Vec<Option<String>>,
}
impl Default for AbstractMarkDuplicatesCommandLineProgram {
    fn default() -> Self {
        Self {
            inputs: Vec::new(),
            reference: None,
            stringency: ValidationStringency::STRICT,
            assume_sort_order: None,
            assume_sorted: false,
            program_record_id: Some("MarkDuplicates".into()),
            program_group_name: Some("MarkDuplicates".into()),
            program_group_version: None,
            program_group_command_line: None,
            version: None,
            command_line: None,
            pg_ids_seen: Vec::new(),
        }
    }
}

#[allow(non_snake_case)]
impl AbstractMarkDuplicatesCommandLineProgram {
    pub fn getChainedPgIds(
        &mut self,
        header: &mut SAMFileHeader,
    ) -> JResult<Option<BTreeMap<Option<String>, String>>> {
        let Some(program) = self.program_record_id.as_deref() else {
            return Ok(None);
        };
        let mut generator = PgIdGenerator::new(header);
        if self.program_group_version.is_none() {
            self.program_group_version = self.version.clone();
        }
        if self.program_group_command_line.is_none() {
            self.program_group_command_line = self.command_line.clone();
        }
        let mut seen = std::collections::HashSet::new();
        let keys: Vec<_> = self
            .pg_ids_seen
            .iter()
            .filter(|k| seen.insert(*k))
            .collect();
        let mut lookup = BTreeMap::new();
        for place in map_order(&keys) {
            let previous = keys[place];
            let id = generator.getNonCollidingId(program);
            let mut pg = SAMProgramRecord::new(&id);
            pg.setProgramVersion(self.program_group_version.as_deref());
            pg.setCommandLine(self.program_group_command_line.as_deref());
            pg.setProgramName(self.program_group_name.as_deref());
            pg.setPreviousProgramGroupId(previous.as_deref());
            header.addProgramRecord(pg).map_err(|e| JavaException {
                class: "java.lang.IllegalArgumentException",
                message: Some(e.into()),
            })?;
            lookup.insert(previous.clone(), id);
        }
        Ok(Some(lookup))
    }

    pub fn openInputs<'a>(
        &mut self,
        eagerlyDecode: bool,
        owners: &'a mut InputReaders,
    ) -> NativeResult<SamHeaderAndIterator<'a>> {
        owners.readers.clear();
        owners.merger = None;
        let mut headers = Vec::with_capacity(self.inputs.len());
        for input in &self.inputs {
            let mut factory = SamReaderFactory::makeDefault();
            factory.setValidationStringency(self.stringency);
            if eagerlyDecode {
                factory.enable([SamReaderFactoryOption::EAGERLY_DECODE]);
            }
            factory.referenceSequenceNullable(self.reference.as_deref())?;
            let reader = factory.openResource(SamInputResource::of(input))?;
            headers.push(reader.getSharedFileHeader().ok_or("Missing SAM header")?);
            owners.readers.push(reader);
        }
        if self.assume_sort_order.is_none() && self.assume_sorted {
            self.assume_sort_order = Some(SortOrder::coordinate);
            self.assume_sorted = false;
        }
        let Some(first) = headers.first() else {
            return Err(Box::new(JavaException {
                class: "java.lang.IndexOutOfBoundsException",
                message: Some("Index 0 out of bounds for length 0".into()),
            }));
        };
        let order = self
            .assume_sort_order
            .unwrap_or_else(|| first.getSortOrder());
        if headers.len() == 1 {
            let iterator = owners.readers[0].iterator()?;
            if self.assume_sort_order.is_none() {
                return Ok(SamHeaderAndIterator::new(first.clone(), iterator));
            }
            let mut h = first.tryClone()?;
            h.setSortOrder(order);
            let header = Arc::new(h);
            let records = SamReadIterator::new(Overridden {
                records: iterator,
                header: header.clone(),
            });
            return Ok(SamHeaderAndIterator::new(header, records));
        }
        let merger = owners
            .merger
            .insert(SamFileHeaderMerger::new(order, headers, false)?);
        let iterator = MergingSamRecordIterator::fromReaders(
            merger,
            &mut owners.readers,
            self.assume_sort_order.is_some(),
        )?;
        Ok(SamHeaderAndIterator::new(
            merger.sharedHeader(),
            SamReadIterator::new(Merged(iterator)),
        ))
    }

    pub fn trackOpticalDuplicates(
        ends: &mut [ReadEnds],
        keeper: Option<usize>,
        finder: &OpticalDuplicateFinder,
        libs: &mut LibraryIdGenerator,
    ) -> JResult<()> {
        let have = |orientation| {
            ends.iter()
                .any(|e| e.orientation_for_optical_duplicates == orientation)
        };
        let hist = libs.getOpticalDuplicatesByLibraryIdMap();
        let count = if have(ReadEnds::FR) && have(ReadEnds::RF) {
            let (mut forward, mut reverse) = (Vec::new(), Vec::new());
            for (i, end) in ends.iter().enumerate() {
                match end.orientation_for_optical_duplicates {
                    ReadEnds::FR => forward.push(i),
                    ReadEnds::RF => reverse.push(i),
                    _ => {
                        return Err(JavaException {
                            class: "picard.PicardException",
                            message: Some(
                                format!("Found an unexpected orientation: {}", end.orientation)
                                    .into(),
                            ),
                        });
                    }
                }
            }
            let a = Self::trackOpticalDuplicatesInList(ends, &forward, keeper, finder, hist)?;
            let b = Self::trackOpticalDuplicatesInList(ends, &reverse, keeper, finder, hist)?;
            a.wrapping_add(b)
        } else {
            let all: Vec<_> = (0..ends.len()).collect();
            Self::trackOpticalDuplicatesInList(ends, &all, keeper, finder, hist)?
        };
        Self::trackDuplicateCounts(ends.len() as i32, count, libs);
        Ok(())
    }

    fn trackOpticalDuplicatesInList(
        ends: &mut [ReadEnds],
        indices: &[usize],
        keeper: Option<usize>,
        finder: &OpticalDuplicateFinder,
        hist: &mut Histogram<i16>,
    ) -> JResult<i32> {
        let list: Vec<&dyn PhysicalLocation> = indices
            .iter()
            .map(|&i| &ends[i] as &dyn PhysicalLocation)
            .collect();
        let keeper = keeper.map(|i| &ends[i] as &dyn PhysicalLocation);
        let flags = finder.findOpticalDuplicates(&list, keeper)?;
        let mut count = 0i32;
        for (&i, flag) in indices.iter().zip(flags) {
            if flag {
                count = count.wrapping_add(1);
                ends[i].is_optical_duplicate = true;
            }
        }
        if count > 0 {
            hist.incrementBy(ends[indices[0]].library_id, f64::from(count));
        }
        Ok(count)
    }
}

#[allow(non_snake_case)]
impl AbstractMarkDuplicatesCommandLineProgram {
    pub fn addReadToLibraryMetrics<'a>(
        rec: &SAMRecord,
        header: &SAMFileHeader,
        libs: &'a mut LibraryIdGenerator,
        flow: bool,
    ) -> NativeResult<std::cell::RefMut<'a, Metrics>> {
        let name = LibraryIdGenerator::getLibraryName(header, rec)?;
        let mut m = libs.row(name, flow);
        m.addReadToLibraryMetrics(rec)?;
        Ok(m)
    }
    pub fn addSingletonToCount(libs: &mut LibraryIdGenerator) {
        libs.getDuplicateCountHist().increment(1.);
        libs.getNonOpticalDuplicateCountHist().increment(1.);
    }
    pub(crate) fn trackDuplicateCounts(size: i32, optical: i32, libs: &mut LibraryIdGenerator) {
        libs.getDuplicateCountHist().increment(f64::from(size));
        let other = size.wrapping_sub(optical);
        if other > 0 {
            libs.getNonOpticalDuplicateCountHist()
                .increment(f64::from(other));
        }
        if optical > 0 {
            libs.getOpticalDuplicateCountHist()
                .increment(f64::from(optical) + 1.);
        }
    }
    pub fn finalizeAndWriteMetrics(
        libs: &mut LibraryIdGenerator,
        file: &mut DuplicationMetricsFile,
        path: &str,
    ) -> NativeResult<()> {
        for (key, shared) in &libs.metrics {
            let mut value = shared.borrow_mut();
            let m = value.base_mut();
            m.read_pairs_examined /= 2;
            m.read_pair_duplicates /= 2;
            if let Some(bin) = libs.ids.get(&key.0).and_then(|id| libs.optical.get(id)) {
                m.read_pair_optical_duplicates = bin.getValue() as i64;
            }
            value.calculateDerivedFields()?;
            file.rows.push(MetricRow::Library(shared.clone()));
        }
        if libs.metrics.len() == 1
            && let Some(m) = libs.metrics.values_mut().next()
        {
            file.setHistogram(m.borrow_mut().calculateRoiHistogram());
        }
        for h in [&libs.sets, &libs.optical_sets, &libs.non_optical_sets] {
            file.histograms.push(Some(h.clone()));
        }
        file.writeFile(path)
    }
    fn bean(value: &Metrics) -> MetricBase {
        let m = value.base();
        let mut fields = vec![
            MetricField::new(
                "LIBRARY",
                m.library
                    .clone()
                    .map_or(FormatValue::Null, FormatValue::String),
            ),
            MetricField::new("UNPAIRED_READS_EXAMINED", m.unpaired_reads_examined),
            MetricField::new("READ_PAIRS_EXAMINED", m.read_pairs_examined),
            MetricField::new(
                "SECONDARY_OR_SUPPLEMENTARY_RDS",
                m.secondary_or_supplementary_rds,
            ),
            MetricField::new("UNMAPPED_READS", m.unmapped_reads),
            MetricField::new("UNPAIRED_READ_DUPLICATES", m.unpaired_read_duplicates),
            MetricField::new("READ_PAIR_DUPLICATES", m.read_pair_duplicates),
            MetricField::new(
                "READ_PAIR_OPTICAL_DUPLICATES",
                m.read_pair_optical_duplicates,
            ),
            MetricField::new(
                "PERCENT_DUPLICATION",
                m.percent_duplication
                    .map_or(FormatValue::Null, FormatValue::Double),
            ),
            MetricField::new(
                "ESTIMATED_LIBRARY_SIZE",
                m.estimated_library_size
                    .map_or(FormatValue::Null, FormatValue::Long),
            ),
        ];
        if let Metrics::Flow(f) = value {
            let mut first = vec![
                MetricField::new("UNPAIRED_WITH_TLEN", f.unpaired_with_tlen),
                MetricField::new("UNPAIRED_DUPS_WITHOUT_TLEN", f.unpaired_dups_without_tlen),
                MetricField::new("UNPAIRED_DUPS_WITH_TLEN", f.unpaired_dups_with_tlen),
                MetricField::new(
                    "UNPAIRED_DUP_RATE_WITHOUT_TLEN",
                    f.unpaired_dup_rate_without_tlen
                        .map_or(FormatValue::Null, FormatValue::Double),
                ),
                MetricField::new(
                    "UNPAIRED_DUP_RATE_WITH_TLEN",
                    f.unpaired_dup_rate_with_tlen
                        .map_or(FormatValue::Null, FormatValue::Double),
                ),
            ];
            first.append(&mut fields);
            MetricBase::withFields("picard.sam.FlowBasedDuplicationMetrics", first)
        } else {
            MetricBase::withFields("picard.sam.DuplicationMetrics", fields)
        }
    }
}

// MetricsFile in HTSJDK retains references to rows and histogram slots.
// Materialize them only at the point where the Rust serializer needs values.
enum MetricRow {
    Owned(MetricBase),
    Library(Rc<RefCell<Metrics>>),
}
type SharedHistogram = Rc<RefCell<Histogram<f64>>>;
#[derive(Default)]
pub struct DuplicationMetricsFile {
    headers: Vec<MetricHeader>,
    rows: Vec<MetricRow>,
    histograms: Vec<Option<SharedHistogram>>,
}

#[allow(non_snake_case)]
impl DuplicationMetricsFile {
    pub fn new() -> Self {
        Self::default()
    }
    pub fn addHeader(&mut self, h: impl Into<MetricHeader>) {
        self.headers.push(h.into());
    }
    pub fn getHeaders(&self) -> &[MetricHeader] {
        &self.headers
    }
    pub fn addMetric(&mut self, bean: MetricBase) {
        self.rows.push(MetricRow::Owned(bean));
    }
    pub fn getMetrics(&self) -> Vec<MetricBase> {
        self.rows
            .iter()
            .map(|r| match r {
                MetricRow::Owned(value) => value.clone(),
                MetricRow::Library(value) => {
                    AbstractMarkDuplicatesCommandLineProgram::bean(&value.borrow())
                }
            })
            .collect()
    }
    pub fn setHistogram(&mut self, h: impl Into<Option<Histogram<f64>>>) {
        let h = h.into().map(|v| Rc::new(RefCell::new(v)));
        if let Some(first) = self.histograms.first_mut() {
            *first = h;
        } else if h.is_some() {
            self.histograms.push(h);
        }
    }
    pub fn addHistogram(&mut self, h: impl Into<Option<Histogram<f64>>>) {
        self.histograms
            .push(h.into().map(|v| Rc::new(RefCell::new(v))));
    }
    pub fn getHistogram(&self) -> Option<std::cell::Ref<'_, Histogram<f64>>> {
        self.histograms.first()?.as_ref().map(|v| v.borrow())
    }
    pub fn getHistogramMut(&self) -> Option<std::cell::RefMut<'_, Histogram<f64>>> {
        self.histograms.first()?.as_ref().map(|v| v.borrow_mut())
    }
    pub fn getNumHistograms(&self) -> i32 {
        self.histograms.len() as i32
    }
    pub fn getAllHistograms(&self) -> Vec<Option<Histogram<f64>>> {
        self.histograms
            .iter()
            .map(|v| v.as_ref().map(|h| h.borrow().clone()))
            .collect()
    }

    pub fn writeFile(&self, path: impl AsRef<std::path::Path>) -> NativeResult<()> {
        let mut file = MetricsFile::<f64>::new();
        for header in &self.headers {
            file.addHeader(header.clone());
        }
        file.addAllMetrics(self.getMetrics());
        for hist in self.getAllHistograms() {
            file.addHistogram(hist);
        }
        let path = path.as_ref();
        let io_error = |e: std::io::Error| -> Box<dyn std::error::Error> {
            format!("Could not write metrics to file: {}: {e}", path.display()).into()
        };
        if file.getAllHistograms().iter().all(Option::is_some) {
            return file.writeFile(path).map_err(io_error);
        }
        // Java flushes the table, then buffers the section separator. A
        // null histogram aborts the write before the next explicit flush.
        // Prevent Rust's BufWriter::drop from making that separator visible.
        let sink = std::fs::File::create(path).map_err(io_error)?;
        let mut output = std::io::BufWriter::with_capacity(8192, sink);
        let result = file.write(&mut output);
        let _ = output.into_parts();
        match result {
            Err(e)
                if e.kind() == std::io::ErrorKind::InvalidData
                    && e.to_string().contains("Histogram.isEmpty()") =>
            {
                Err(Box::new(JavaException {
                    class: "java.lang.NullPointerException",
                    message: Some(e.to_string().into()),
                }))
            }
            other => other.map_err(io_error),
        }
    }
}

impl LibraryIdGenerator {
    pub(crate) fn write<T: Transport>(
        mut self,
        clp: &mut Clp<'_, T>,
        _caps: &Caps,
        path: &str,
    ) -> Result<(), Fault> {
        let mut file = DuplicationMetricsFile::new();
        for h in clp.default_headers() {
            file.addHeader(
                StringHeader::withValue(&h.to_string_lossy())
                    .map_err(|e| Fault::Internal(e.to_string()))?,
            );
        }
        AbstractMarkDuplicatesCommandLineProgram::finalizeAndWriteMetrics(
            &mut self, &mut file, path,
        )
        .map_err(|e| Fault::Internal(e.to_string()))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::picard::sam::duplication_metrics_factory::DuplicationMetricsFactory;

    #[test]
    fn live_rows_survive_map_replacement_and_move() {
        let mut original = LibraryIdGenerator::new(&SAMFileHeader::new());
        original.row("A", false).base_mut().read_pairs_examined = 4;
        let mut file = DuplicationMetricsFile::new();
        file.rows.push(MetricRow::Library(
            original.metrics.values().next().unwrap().clone(),
        ));
        let mut moved = original;
        moved.row("A", false).base_mut().read_pairs_examined += 1;
        moved.addMetricsByLibrary("A", DuplicationMetricsFactory::createMetrics());
        moved.row("A", false).base_mut().read_pairs_examined = 99;
        drop(moved);
        assert!(matches!(
            file.getMetrics()[0].fields()[2].value,
            FormatValue::Long(5)
        ));
    }

    #[test]
    fn prior_histogram_sees_new_bins_and_ignores_replacement() {
        let mut libs = LibraryIdGenerator::new(&SAMFileHeader::new());
        let mut file = DuplicationMetricsFile::new();
        file.histograms.push(Some(libs.sets.clone()));
        AbstractMarkDuplicatesCommandLineProgram::trackDuplicateCounts(8, 3, &mut libs);
        assert_eq!(
            file.getHistogram().unwrap().get(&8.).unwrap().getValue(),
            1.
        );
        assert_eq!(
            libs.getOpticalDuplicateCountHist()
                .get(&4.)
                .unwrap()
                .getValue(),
            1.
        );
        assert_eq!(
            libs.getNonOpticalDuplicateCountHist()
                .get(&5.)
                .unwrap()
                .getValue(),
            1.
        );
        file.setHistogram(None);
        assert_eq!(file.getNumHistograms(), 1);
        assert!(file.getHistogram().is_none());
        assert_eq!(
            libs.getDuplicateCountHist().get(&8.).unwrap().getValue(),
            1.
        );
    }
}
