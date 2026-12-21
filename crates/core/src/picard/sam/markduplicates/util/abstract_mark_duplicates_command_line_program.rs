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
    functions::{self, History, Key},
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
        caps: &Caps,
        header: &mut SAMFileHeader,
    ) -> Result<(), Fault> {
        let mut history = History::new();
        let set = history.set(None);
        for id in &self.ids {
            let value = id
                .as_deref()
                .map_or(Value::Null, |s| Value::Str(JavaString::of(s)));
            let k = history.key(Key::Value(value));
            history.put(set, k);
        }
        history.ask(set);
        let mut ids = PgIdGenerator::new(header);
        let version = clp.version()?.map(|s| s.to_string_lossy());
        let command = clp.command_line().map(JavaString::to_string_lossy);
        self.chained.resize(self.ids.len(), String::new());
        for &place in &functions::orders(clp.ch, caps, &[history])?[0][0] {
            let i = place as usize;
            let id = ids.getNonCollidingId("MarkDuplicates");
            let mut pg = SAMProgramRecord::new(&id);
            pg.setProgramVersion(version.as_deref());
            pg.setCommandLine(command.as_deref());
            pg.setProgramName(Some("MarkDuplicates"));
            pg.setPreviousProgramGroupId(self.ids[i].as_deref());
            header.addProgramRecord(pg).map_err(|e| {
                hts::exception(clp.ch, "java.lang.IllegalArgumentException", Some(e))
            })?;
            self.chained[i] = id;
        }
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
    metrics::{MetricBase, MetricField, MetricsFile, StringHeader},
    util::FormatValue,
};

pub struct AbstractMarkDuplicatesCommandLineProgram;
#[allow(non_snake_case)]
impl AbstractMarkDuplicatesCommandLineProgram {
    pub fn addReadToLibraryMetrics<'a>(
        rec: &SAMRecord,
        header: &SAMFileHeader,
        libs: &'a mut LibraryIdGenerator,
        flow: bool,
    ) -> NativeResult<&'a mut Metrics> {
        let name = LibraryIdGenerator::getLibraryName(header, rec)?;
        let m = libs.row(name, flow);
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
        file: &mut MetricsFile<f64>,
        path: &str,
    ) -> NativeResult<()> {
        for (key, value) in &mut libs.metrics {
            let m = value.base_mut();
            m.read_pairs_examined /= 2;
            m.read_pair_duplicates /= 2;
            if let Some(bin) = libs.ids.get(&key.0).and_then(|id| libs.optical.get(id)) {
                m.read_pair_optical_duplicates = bin.getValue() as i64;
            }
            value.calculateDerivedFields()?;
            file.addMetric(Self::bean(value));
        }
        if libs.metrics.len() == 1
            && let Some(m) = libs.metrics.values_mut().next()
        {
            file.setHistogram(m.calculateRoiHistogram());
        }
        file.addHistogram(libs.sets.clone());
        file.addHistogram(libs.optical_sets.clone());
        file.addHistogram(libs.non_optical_sets.clone());
        file.writeFile(path)
            .map_err(|e| format!("Could not write metrics to file: {path}: {e}"))?;
        Ok(())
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

impl LibraryIdGenerator {
    pub(crate) fn write<T: Transport>(
        mut self,
        clp: &mut Clp<'_, T>,
        _caps: &Caps,
        path: &str,
    ) -> Result<(), Fault> {
        let mut file = MetricsFile::new();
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
