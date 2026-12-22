//! Port of `picard/analysis/artifacts/CollectSequencingArtifactMetrics.java` (owner: T13).

use super::artifact_counter::{Counter, Output};
use crate::helpers::hts_metrics2::{Pass, pair_error};
use crate::helpers::hts_metrics3::{bounds, integer, set_order};
use crate::helpers::hts_records::field;
use crate::picard::analysis::single_pass_sam_program::boolean;
use crate::picard::cmdline::command_line_program::Clp;
use crate::picard::picard_exception::picard_exception;
use crate::picard::sam::markduplicates::util::abstract_mark_duplicates_command_line_program::caps;
use ruhtsjdk::htsjdk::samtools::{SAMFileHeader, SAMRecord};
use rupicard_boundary::channel::{Channel, Fault, Transport};
use rupicard_boundary::value::Value;
use rupicard_boundary::wire::JavaString;
use rupicard_spi::{bytes, functions, runtime};
use std::collections::BTreeMap;

const CLASS: &str = "picard.analysis.artifacts.CollectSequencingArtifactMetrics";
const SUMMARY: &str = concat!(
    "SAMPLE_ALIAS\tLIBRARY\tREF_BASE\tALT_BASE\tTOTAL_QSCORE\tWORST_CXT\tWORST_CXT_QSCORE\t",
    "WORST_PRE_CXT\tWORST_PRE_CXT_QSCORE\tWORST_POST_CXT\tWORST_POST_CXT_QSCORE\tARTIFACT_NAME"
);
const FILES: [(&str, &str, &str); 5] = [
    (
        ".pre_adapter_summary_metrics",
        "SequencingArtifactMetrics$PreAdapterSummaryMetrics",
        SUMMARY,
    ),
    (
        ".pre_adapter_detail_metrics",
        "SequencingArtifactMetrics$PreAdapterDetailMetrics",
        concat!(
            "SAMPLE_ALIAS\tLIBRARY\tREF_BASE\tALT_BASE\tCONTEXT\t",
            "PRO_REF_BASES\tPRO_ALT_BASES\tCON_REF_BASES\tCON_ALT_BASES\tERROR_RATE\tQSCORE"
        ),
    ),
    (
        ".bait_bias_summary_metrics",
        "SequencingArtifactMetrics$BaitBiasSummaryMetrics",
        SUMMARY,
    ),
    (
        ".bait_bias_detail_metrics",
        "SequencingArtifactMetrics$BaitBiasDetailMetrics",
        concat!(
            "SAMPLE_ALIAS\tLIBRARY\tREF_BASE\tALT_BASE\tCONTEXT\t",
            "FWD_CXT_REF_BASES\tFWD_CXT_ALT_BASES\tREV_CXT_REF_BASES\tREV_CXT_ALT_BASES\tFWD_ERROR_RATE\tREV_ERROR_RATE\tERROR_RATE\tQSCORE"
        ),
    ),
    (
        ".error_summary_metrics",
        "ErrorSummaryMetrics",
        "REF_BASE\tALT_BASE\tSUBSTITUTION\tREF_COUNT\tALT_COUNT\tSUBSTITUTION_RATE",
    ),
];

#[derive(Default)]
pub(crate) struct Collector {
    sample: String,
    order: Vec<String>,
    counters: BTreeMap<String, Counter>,
    paths: [JavaString; 5],
    min_q: i32,
    min_mq: i32,
    min_insert: i32,
    max_insert: i32,
    unpaired: bool,
    duplicates: bool,
    failed: bool,
    oq: bool,
    tandem: bool,
    size: usize,
}

impl Pass for Collector {
    const USES_NO_REF_READS: bool = false;
    fn setup<T: Transport>(
        clp: &mut Clp<'_, T>,
        header: &SAMFileHeader,
        _: &JavaString,
        output: &JavaString,
    ) -> Result<Self, Fault> {
        let ext = match field(clp, CLASS, "FILE_EXTENSION")? {
            Value::Str(s) => s.to_string_lossy(),
            _ => String::new(),
        };
        let paths = FILES.map(|(suffix, _, _)| JavaString::of(&format!("{output}{suffix}{ext}")));
        for p in &paths {
            bytes::assert_file_is_writable(clp.ch, p)?;
        }
        let caps = caps(runtime::memory(clp.ch)?.max)?;
        let groups = header.getReadGroups();
        let sample = set_order(
            clp.ch,
            &caps,
            groups
                .iter()
                .map(|g| g.getSample().unwrap_or("UnknownSample").into())
                .collect(),
        )?
        .join(",");
        let libs = set_order(
            clp.ch,
            &caps,
            groups
                .iter()
                .map(|g| g.getLibrary().unwrap_or("UnknownLibrary").into())
                .collect(),
        )?;
        let mut h = functions::History::new();
        let slot = h.map(None);
        for lib in &libs {
            let key = h.key(functions::Key::Value(Value::str(lib)));
            h.put(slot, key);
        }
        h.ask(slot);
        let order = functions::orders(clp.ch, &caps, &[h])?[0][0]
            .iter()
            .map(|&i| libs[i as usize].clone())
            .collect();
        Ok(Self {
            sample,
            order,
            paths,
            counters: libs.into_iter().map(|l| (l, Counter::default())).collect(),
            min_q: integer(clp, CLASS, "MINIMUM_QUALITY_SCORE")?,
            min_mq: integer(clp, CLASS, "MINIMUM_MAPPING_QUALITY")?,
            min_insert: integer(clp, CLASS, "MINIMUM_INSERT_SIZE")?,
            max_insert: integer(clp, CLASS, "MAXIMUM_INSERT_SIZE")?,
            size: integer(clp, CLASS, "CONTEXT_SIZE")? as usize,
            unpaired: boolean(clp, CLASS, "INCLUDE_UNPAIRED")?,
            duplicates: boolean(clp, CLASS, "INCLUDE_DUPLICATES")?,
            failed: boolean(clp, CLASS, "INCLUDE_NON_PF_READS")?,
            tandem: boolean(clp, CLASS, "TANDEM_READS")?,
            oq: boolean(clp, CLASS, "USE_OQ")?,
        })
    }
    fn accept<T: Transport>(
        &mut self,
        ch: &mut Channel<T>,
        r: &SAMRecord,
        reference: Option<&[u8]>,
    ) -> Result<(), Fault> {
        if (!self.failed && r.getReadFailsVendorQualityCheckFlag())
            || r.isSecondaryAlignment()
            || (!self.duplicates && r.getDuplicateReadFlag())
            || r.getReadUnmappedFlag()
            || r.getMappingQuality() < self.min_mq
        {
            return Ok(());
        }
        let size = r.getInferredInsertSize().wrapping_abs();
        if !self.unpaired
            && (!r.getReadPairedFlag()
                || size < self.min_insert
                || (self.max_insert != 0 && size > self.max_insert))
        {
            return Ok(());
        }
        let lib = r
            .getReadGroup()
            .map_err(|e| pair_error(ch, e.into()))?
            .and_then(|g| g.getLibrary())
            .unwrap_or("UnknownLibrary");
        let counter = self.counters.get_mut(lib).ok_or_else(|| {
            picard_exception(
                ch,
                &JavaString::of(&format!(
                    "Record contains library that is missing from header: {lib}"
                )),
            )
        })?;
        let reference =
            reference.ok_or_else(|| Fault::Internal("missing reference bases".into()))?;
        let bases = r.getReadBases().unwrap_or_default();
        let oq = if self.oq {
            r.getOriginalBaseQualities()
                .map_err(|e| pair_error(ch, e.into()))?
        } else {
            None
        };
        let quals = oq
            .as_deref()
            .or_else(|| r.getBaseQualities())
            .unwrap_or_default();
        let second = r.getReadPairedFlag()
            && r.getSecondOfPairFlag()
                .map_err(|e| pair_error(ch, e.into()))?;
        let con = r.getReadNegativeStrandFlag() ^ (second && !self.tandem);
        for b in r
            .getAlignmentBlocks()
            .map_err(|e| pair_error(ch, e.into()))?
        {
            for offset in 0..b.getLength() {
                let i = b.getReadStart().wrapping_add(offset).wrapping_sub(1) as usize;
                let q = *quals.get(i).ok_or_else(|| bounds(ch, i, quals.len()))? as i8;
                if i32::from(q) < self.min_q {
                    continue;
                }
                let base = bases
                    .get(i)
                    .ok_or_else(|| bounds(ch, i, bases.len()))?
                    .to_ascii_uppercase();
                if base == b'N' {
                    continue;
                }
                let pos = b.getReferenceStart().wrapping_add(offset).wrapping_sub(1) as usize;
                if pos < self.size || pos >= reference.len().saturating_sub(self.size) {
                    continue;
                }
                let context = &reference[pos - self.size..=pos + self.size];
                if context.iter().all(u8::is_ascii_alphabetic)
                    && !context.iter().any(|b| b.eq_ignore_ascii_case(&b'N'))
                {
                    counter.count(context, base, con);
                }
            }
        }
        Ok(())
    }
    fn finish<T: Transport>(self, clp: &mut Clp<'_, T>, _: &JavaString) -> Result<(), Fault> {
        let caps = caps(runtime::memory(clp.ch)?.max)?;
        let mut out = Output::default();
        for name in self.order {
            self.counters[&name].finish(clp.ch, &caps, &mut out, &self.sample, &name, self.size)?;
        }
        for i in [1, 0, 3, 2, 4] {
            if i == 4 {
                out.error_summary(clp.ch, &caps)?;
            }
            let (_, bean, columns) = FILES[i];
            std::mem::take(&mut out.files[i]).write(
                clp,
                &self.paths[i],
                &format!("picard.analysis.artifacts.{bean}"),
                columns,
                "",
            )?;
        }
        Ok(())
    }
}

use super::{
    artifact_counter::{ArtifactCounter, MetricList},
    error_summary_metrics::ErrorSummaryMetrics,
    sequencing_artifact_metrics::SequencingArtifactMetrics as Names,
};
use crate::picard::{
    analysis::{
        mergeable_metric_base::MergeableMetricBase, single_pass_sam_program::SinglePassCollector,
    },
    cmdline::command_line_program::NativeResult,
    metrics::multilevel_metrics::{MetricBean, metric_view},
    util::{
        db_snp_bit_set_util::{DbSnpBitSetUtil, VariantTypes},
        graph_utils::map_order,
    },
};
use ruhtsjdk::htsjdk::samtools::{
    filter::{
        AggregateFilter, AlignedFilter, DuplicateReadFilter, FailsVendorReadQualityFilter,
        InsertSizeFilter, MappingQualityFilter, SamRecordFilter, SecondaryAlignmentFilter,
    },
    metrics::MetricsFile,
    reference::ReferenceSequence,
    util::{IOUtil, IntervalList, IntervalListReferenceSequenceMask, SequenceUtil},
};
use std::{
    cell::OnceCell,
    collections::{HashMap, HashSet},
    path::Path,
};

pub struct ArtifactOptions<'a> {
    pub output: &'a str,
    pub intervals: Option<&'a str>,
    pub db_snp: Option<&'a str>,
    pub min_quality: i32,
    pub min_mapping: i32,
    pub min_insert: i32,
    pub max_insert: i32,
    pub unpaired: bool,
    pub duplicates: bool,
    pub include_non_pf: bool,
    pub tandem: bool,
    pub use_oq: bool,
    pub size: i32,
    pub contexts: Vec<String>,
    pub extension: &'a str,
}

#[derive(Default)]
struct ReferenceCache {
    index: Option<i32>,
    sequence: String,
}

pub struct CollectSequencingArtifactMetrics<'a> {
    options: ArtifactOptions<'a>,
    headers: MetricsFile<i32>,
    paths: [String; 5],
    // RuHTSJDK's mask borrows the list header. The caller owns the storage
    // for the full single-pass scan, including setup and finish.
    intervals: &'a OnceCell<IntervalList>,
    interval_mask: Option<IntervalListReferenceSequenceMask<'a>>,
    snps: Option<DbSnpBitSetUtil>,
    filter: AggregateFilter<'static>,
    cache: ReferenceCache,
    counters: HashMap<String, ArtifactCounter>,
    order: Vec<String>,
}

fn ordered_set(values: impl IntoIterator<Item = String>) -> Vec<String> {
    let mut seen = HashSet::new();
    let keys: Vec<_> = values
        .into_iter()
        .filter(|v| seen.insert(v.clone()))
        .collect();
    map_order(&keys)
        .into_iter()
        .map(|i| keys[i].clone())
        .collect()
}

fn add_rows<T: MetricBean>(
    out: &mut MetricsFile<i32>,
    rows: MetricList<T>,
    keep: impl Fn(&T) -> bool,
) {
    for row in rows.borrow().iter().flatten() {
        let row = row.borrow();
        if keep(&row) {
            out.addMetric(metric_view(&row.to_metric_base()).into_owned());
        }
    }
}

#[allow(non_snake_case)]
impl<'a> CollectSequencingArtifactMetrics<'a> {
    pub const fn requiresReference() -> bool {
        true
    }
    pub fn ordered_contexts(values: &[String]) -> Vec<String> {
        ordered_set(values.iter().cloned())
    }
    pub fn new(
        options: ArtifactOptions<'a>,
        headers: MetricsFile<i32>,
        intervals: &'a OnceCell<IntervalList>,
    ) -> Self {
        Self {
            options,
            headers,
            paths: Default::default(),
            intervals,
            interval_mask: None,
            snps: None,
            filter: AggregateFilter::default(),
            cache: ReferenceCache::default(),
            counters: HashMap::new(),
            order: Vec::new(),
        }
    }
    pub fn customCommandLineValidation(&self) -> Option<Vec<String>> {
        let p = &self.options;
        let mut messages = Vec::new();
        let width = p.size.wrapping_mul(2).wrapping_add(1);
        if p.size < 0 {
            messages.push("CONTEXT_SIZE cannot be negative".into());
        }
        for context in &p.contexts {
            if context.encode_utf16().count() as i32 != width {
                messages.push(format!(
                    "Context {context} is not the length implied by CONTEXT_SIZE: {width}"
                ));
            }
        }
        if p.min_insert < 0 {
            messages.push("MINIMUM_INSERT_SIZE cannot be negative".into());
        }
        if p.max_insert < 0 {
            messages.push("MAXIMUM_INSERT_SIZE cannot be negative".into());
        }
        if p.max_insert > 0 && p.max_insert < p.min_insert {
            messages.push(
                "MAXIMUM_INSERT_SIZE cannot be less than MINIMUM_INSERT_SIZE unless set to 0"
                    .into(),
            );
        }
        (!messages.is_empty()).then_some(messages)
    }
    fn getRefContext<'b>(
        cache: &'b mut ReferenceCache,
        reference: &ReferenceSequence,
        start: i32,
        width: i32,
    ) -> NativeResult<&'b str> {
        if cache.index != Some(reference.getContigIndex()) {
            cache.sequence = String::from_utf8_lossy(reference.getBases()).to_uppercase();
            cache.index = Some(reference.getContigIndex());
        }
        let end = start.wrapping_add(width);
        cache.sequence.get(start as usize..end as usize).ok_or_else(||format!("java.lang.StringIndexOutOfBoundsException: begin {start}, end {end}, length {}",cache.sequence.len()).into())
    }
}
#[allow(non_snake_case)]
impl SinglePassCollector for CollectSequencingArtifactMetrics<'_> {
    fn usesNoRefReads(&self) -> bool {
        false
    }
    fn setup(&mut self, header: &SAMFileHeader, _input: &str) -> NativeResult<()> {
        let p = &self.options;
        self.paths = [
            Names::PRE_ADAPTER_SUMMARY_EXT,
            Names::PRE_ADAPTER_DETAILS_EXT,
            Names::BAIT_BIAS_SUMMARY_EXT,
            Names::BAIT_BIAS_DETAILS_EXT,
            Names::ERROR_SUMMARY_EXT,
        ]
        .map(|ext| format!("{}{ext}{}", p.output, p.extension));
        for path in &self.paths {
            IOUtil::assertFileIsWritable(path)?;
        }
        let groups = header.getReadGroups();
        let samples = ordered_set(
            groups
                .iter()
                .map(|g| g.getSample().unwrap_or("UnknownSample").to_owned()),
        );
        let libraries = ordered_set(
            groups
                .iter()
                .map(|g| g.getLibrary().unwrap_or("UnknownLibrary").to_owned()),
        );
        if let Some(path) = p.intervals {
            IOUtil::assertFileIsReadable(path)?;
            let list = IntervalList::fromFile(path)?.uniqued()?;
            let list = self.intervals.get_or_init(|| list);
            self.interval_mask = Some(IntervalListReferenceSequenceMask::new(list)?);
        }
        if let Some(path) = p.db_snp {
            IOUtil::assertFileIsReadable(path)?;
            self.snps = Some(DbSnpBitSetUtil::fromFileWithIntervals(
                Some(Path::new(path)),
                Some(header.getSequenceDictionary()),
                Some(VariantTypes::EnumSet(&[])),
                self.intervals.get(),
            )?);
        }
        let mut filters: Vec<Box<dyn SamRecordFilter>> = vec![];
        if !p.include_non_pf {
            filters.push(Box::new(FailsVendorReadQualityFilter::new()));
        }
        filters.push(Box::new(SecondaryAlignmentFilter::new()));
        if !p.duplicates {
            filters.push(Box::new(DuplicateReadFilter::new()));
        }
        filters.push(Box::new(AlignedFilter::new(true)));
        filters.push(Box::new(MappingQualityFilter::new(p.min_mapping)));
        if !p.unpaired {
            let max = if p.max_insert == 0 {
                i32::MAX
            } else {
                p.max_insert
            };
            filters.push(Box::new(InsertSizeFilter::new(p.min_insert, max)?));
        }
        self.filter = AggregateFilter::new(filters);
        let sample = samples.join(",");
        self.order = map_order(&libraries)
            .into_iter()
            .map(|i| libraries[i].clone())
            .collect();
        for lib in libraries {
            let counter = ArtifactCounter::new(Some(&sample), Some(&lib), p.size, p.tandem)?;
            self.counters.insert(lib, counter);
        }
        Ok(())
    }
    fn acceptRead(
        &mut self,
        rec: &SAMRecord,
        reference: Option<&ReferenceSequence>,
    ) -> NativeResult<()> {
        if self.filter.filterOut(rec)? {
            return Ok(());
        }
        let library = rec
            .getReadGroup()?
            .and_then(|g| g.getLibrary())
            .unwrap_or("UnknownLibrary");
        let counter=self.counters.get_mut(library).ok_or_else(||format!("picard.PicardException: Record contains library that is missing from header: {library}"))?;
        let p = &self.options;
        let width = p.size.wrapping_mul(2).wrapping_add(1);
        let bases = rec.getReadBases().unwrap_or_default();
        let oq = if p.use_oq {
            rec.getOriginalBaseQualities()?
        } else {
            None
        };
        let quals = oq
            .as_deref()
            .or_else(|| rec.getBaseQualities())
            .unwrap_or_default();
        for block in rec.getAlignmentBlocks()? {
            for offset in 0..block.getLength() {
                let index = block.getReadStart().wrapping_add(offset).wrapping_sub(1);
                let pos = block.getReferenceStart().wrapping_add(offset);
                let at = |b: &[u8]| {
                    b.get(index as usize).copied().ok_or_else(||format!("java.lang.ArrayIndexOutOfBoundsException: Index {index} out of bounds for length {}",b.len()))
                };
                if i32::from(at(quals)? as i8) < p.min_quality {
                    continue;
                }
                let base = at(bases)?.to_ascii_uppercase();
                if base == b'N' {
                    continue;
                }
                let r = reference
                    .ok_or("java.lang.NullPointerException: missing reference sequence")?;
                if let Some(mask) = &self.interval_mask
                    && !mask.get(r.getContigIndex(), pos)?
                {
                    continue;
                }
                if let Some(snps) = &self.snps
                    && snps.isDbSnpSite(Some(r.getName()), pos)?
                {
                    continue;
                }
                let start = pos.wrapping_sub(p.size).wrapping_sub(1);
                if start < 0 || start.wrapping_add(width) > r.length() {
                    continue;
                }
                let context = Self::getRefContext(&mut self.cache, r, start, width)?;
                if context.contains('N') || !SequenceUtil::isUpperACGTN(base) {
                    continue;
                }
                counter.countRecord(Some(context), char::from(base), Some(rec))?;
            }
        }
        Ok(())
    }
    fn finish(&mut self) -> NativeResult<()> {
        let mut files: [MetricsFile<i32>; 5] = std::array::from_fn(|_| {
            let mut file = MetricsFile::new();
            for h in self.headers.getHeaders() {
                file.addHeader(h.clone());
            }
            file
        });
        let selected = &self.options.contexts;
        let keep = |v: &Option<String>| {
            selected.is_empty() || v.as_ref().is_some_and(|x| selected.contains(x))
        };
        for library in &self.order {
            let counter = self
                .counters
                .get_mut(library)
                .expect("counter created during setup");
            counter.finish()?;
            add_rows(&mut files[0], counter.getPreAdapterSummaryMetrics(), |_| {
                true
            });
            add_rows(&mut files[2], counter.getBaitBiasSummaryMetrics(), |_| true);
            add_rows(&mut files[1], counter.getPreAdapterDetailMetrics(), |m| {
                keep(&m.CONTEXT)
            });
            add_rows(&mut files[3], counter.getBaitBiasDetailMetrics(), |m| {
                keep(&m.CONTEXT)
            });
        }
        // Only after the four strand-specific reports have been written may
        // the pre-adapter rows be complemented in place for the error table.
        for i in [1, 0, 3, 2] {
            files[i].writeFile(&self.paths[i])?;
        }
        let mut errors = BTreeMap::new();
        for library in &self.order {
            let details = self.counters[library].getPreAdapterDetailMetrics();
            for row in details.borrow().iter().flatten() {
                let mut m = row.borrow_mut();
                if !keep(&m.CONTEXT) {
                    continue;
                }
                if matches!(m.REF_BASE, 'G' | 'T') {
                    m.REF_BASE = char::from(SequenceUtil::complement(m.REF_BASE as u8));
                    m.ALT_BASE = char::from(SequenceUtil::complement(m.ALT_BASE as u8));
                }
                let key = format!("{}>{}", m.REF_BASE, m.ALT_BASE);
                let v = errors
                    .entry(key.clone())
                    .or_insert_with(|| ErrorSummaryMetrics {
                        REF_BASE: m.REF_BASE,
                        ALT_BASE: m.ALT_BASE,
                        SUBSTITUTION: Some(key),
                        ..Default::default()
                    });
                v.REF_COUNT = v
                    .REF_COUNT
                    .wrapping_add(m.PRO_REF_BASES.wrapping_add(m.CON_REF_BASES));
                v.ALT_COUNT = v
                    .ALT_COUNT
                    .wrapping_add(m.PRO_ALT_BASES.wrapping_add(m.CON_ALT_BASES));
            }
        }
        for mut summary in errors.into_values() {
            summary.calculateDerivedFields()?;
            files[4].addMetric(metric_view(&summary.to_metric_base()).into_owned());
        }
        files[4].writeFile(&self.paths[4])?;
        Ok(())
    }
}

impl CollectSequencingArtifactMetrics<'_> {
    /// Retain the Java exception type when RuHTSJDK's Display only supplies
    /// the diagnostic. Picard uses the absolute input path in its sort check.
    pub fn scan(
        &mut self,
        program: &crate::picard::analysis::single_pass_sam_program::SinglePassSamProgram<'_>,
    ) -> NativeResult<()> {
        use ruhtsjdk::htsjdk::samtools::{
            SAMRecordError, SamReaderError, SamReaderFactoryError,
            reference::ReferenceSequenceFileFactory, util::IOUtilError,
        };
        use rupicard_jdk::java::lang::throwable::JavaException;
        program.doWork(self).map_err(|error| {
            let (class, message) = if let Some(e) = error.downcast_ref::<IOUtilError>() {
                (e.className(), Some(e.getMessage().to_owned()))
            } else if let Some(e) = error.downcast_ref::<SamReaderFactoryError>() {
                let message = e.getMessage();
                match program.io.reference.as_deref() {
                    Some(path)
                        if matches!(
                            e,
                            SamReaderFactoryError::Reader(SamReaderError::Indexing(_))
                        ) && ReferenceSequenceFileFactory::getFastaExtension(path).is_err() =>
                    {
                        ("java.lang.IllegalArgumentException", message)
                    }
                    Some(path)
                        if message.as_deref()
                            == Some(&format!("Cannot open file: {}", path.display())) =>
                    {
                        let path = std::path::absolute(path).unwrap_or_else(|_| path.into());
                        (
                            "htsjdk.samtools.SAMException",
                            Some(format!("Error opening file: {}", path.display())),
                        )
                    }
                    _ => (e.className(), message),
                }
            } else if let Some(e) = error.downcast_ref::<SamReaderError>() {
                (e.className(), e.getMessage())
            } else if let Some(e) = error.downcast_ref::<SAMRecordError>() {
                (e.className(), e.getMessageOrNull().map(str::to_owned))
            } else if let Some(msg) = error.to_string().strip_prefix(&format!(
                "File {} should be coordinate sorted",
                program.input
            )) {
                let path =
                    std::path::absolute(program.input).unwrap_or_else(|_| program.input.into());
                (
                    "picard.PicardException",
                    Some(format!(
                        "File {} should be coordinate sorted{msg}",
                        path.display()
                    )),
                )
            } else {
                return error;
            };
            Box::new(JavaException {
                class,
                message: message.map(Into::into),
            })
        })
    }
}
