//! Port of picard/analysis/CollectOxoGMetrics.java (owner: T13).
use crate::{
    helpers::hts_records::AlignmentIo,
    picard::{
        cmdline::command_line_program::NativeResult,
        metrics::multilevel_metrics::metric_view,
        util::{
            db_snp_bit_set_util::DbSnpBitSetUtil, graph_utils::map_order,
            sequence_dictionary_utils::SequenceDictionaryUtils,
        },
    },
};
use ruhtsjdk::htsjdk::samtools::{
    SAMRecordError, SamReader, SamReaderFactoryError,
    filter::{DuplicateReadFilter, InsertSizeFilter, SamRecordFilter, SecondaryAlignmentFilter},
    metrics::MetricsFile,
    reference::ReferenceSequenceFileWalker,
    util::{IOUtil, IOUtilError, IntervalList, LocusInfo, SamLocusIterator, SequenceUtil},
};
use rupicard_jdk::java::lang::throwable::JavaException;
use std::{
    collections::{HashMap, HashSet},
    path::Path,
};
fn exception(class: &'static str, message: impl Into<String>) -> JavaException {
    JavaException {
        class,
        message: Some(message.into().into()),
    }
}
fn io_error(e: IOUtilError) -> JavaException {
    exception(e.className(), e.getMessage())
}
fn record_error(e: SAMRecordError) -> JavaException {
    JavaException {
        class: e.className(),
        message: e.getMessageOrNull().map(Into::into),
    }
}
fn array_error(msg: String) -> JavaException {
    exception(
        if msg.starts_with("Index ") {
            "java.lang.ArrayIndexOutOfBoundsException"
        } else {
            "java.lang.NullPointerException"
        },
        msg,
    )
}
#[derive(Default)]
pub struct Counts {
    control_a: i32,
    oxidated_a: i32,
    control_c: i32,
    oxidated_c: i32,
}
impl Counts {
    pub fn total(&self) -> i32 {
        self.control_c
            .wrapping_add(self.oxidated_c)
            .wrapping_add(self.control_a)
            .wrapping_add(self.oxidated_a)
    }
}
#[derive(Default)]
struct Strand {
    control_a: i64,
    oxidated_a: i64,
    control_c: i64,
    oxidated_c: i64,
}
impl Strand {
    fn accumulate(&mut self, c: &Counts) {
        self.control_a = self.control_a.wrapping_add(i64::from(c.control_a));
        self.oxidated_a = self.oxidated_a.wrapping_add(i64::from(c.oxidated_a));
        self.control_c = self.control_c.wrapping_add(i64::from(c.control_c));
        self.oxidated_c = self.oxidated_c.wrapping_add(i64::from(c.oxidated_c));
    }
}
pub struct Calculator {
    library: String,
    context: String,
    min_q: i32,
    use_oq: bool,
    sites: i32,
    c: Strand,
    g: Strand,
}
#[allow(non_snake_case)]
impl Calculator {
    pub fn new(library: String, context: String, min_q: i32, use_oq: bool) -> Self {
        Self {
            library,
            context,
            min_q,
            use_oq,
            sites: 0,
            c: Strand::default(),
            g: Strand::default(),
        }
    }
    pub fn accept(&mut self, info: &LocusInfo, reference: u8) -> NativeResult<()> {
        let counts = self.computeAlleleFraction(info, reference)?;
        if counts.total() > 0 {
            self.sites = self.sites.wrapping_add(1);
            match reference {
                b'C' => self.c.accumulate(&counts),
                b'G' => self.g.accumulate(&counts),
                _ => {
                    return Err(exception(
                        "java.lang.IllegalStateException",
                        "Reference bases other than G and C not supported.",
                    )
                    .into());
                }
            }
        }
        Ok(())
    }
    pub fn finish(&self) -> CpcgMetrics {
        let c = &self.c;
        let g = &self.g;
        let mut out = CpcgMetrics {
            LIBRARY: Some(self.library.clone()),
            CONTEXT: Some(self.context.clone()),
            TOTAL_SITES: self.sites,
            REF_OXO_BASES: c.oxidated_c.wrapping_add(g.oxidated_c),
            REF_NONOXO_BASES: c.control_c.wrapping_add(g.control_c),
            ALT_NONOXO_BASES: c.control_a.wrapping_add(g.control_a),
            ALT_OXO_BASES: c.oxidated_a.wrapping_add(g.oxidated_a),
            C_REF_REF_BASES: c.control_c.wrapping_add(c.oxidated_c),
            G_REF_REF_BASES: g.control_c.wrapping_add(g.oxidated_c),
            C_REF_ALT_BASES: c.control_a.wrapping_add(c.oxidated_a),
            G_REF_ALT_BASES: g.control_a.wrapping_add(g.oxidated_a),
            ..Default::default()
        };
        out.REF_TOTAL_BASES = out.REF_OXO_BASES.wrapping_add(out.REF_NONOXO_BASES);
        out.TOTAL_BASES = out
            .REF_TOTAL_BASES
            .wrapping_add(out.ALT_NONOXO_BASES)
            .wrapping_add(out.ALT_OXO_BASES);
        out.compute_rates();
        out
    }
    pub fn computeAlleleFraction(&self, info: &LocusInfo, reference: u8) -> NativeResult<Counts> {
        let mut counts = Counts::default();
        let alt = if reference == b'C' { b'A' } else { b'T' };
        for item in info.getRecordAndOffsets() {
            let rec = item.getRecord();
            let orig = if self.use_oq {
                rec.getOriginalBaseQualities().map_err(record_error)?
            } else {
                None
            };
            let qual = if let Some(qs) = orig {
                let off = item.getOffset() as usize;
                *qs.get(off).ok_or_else(|| {
                    array_error(format!("Index {off} out of bounds for length {}", qs.len()))
                })? as i8
            } else {
                item.getBaseQuality().map_err(array_error)?
            };
            if i32::from(qual) < self.min_q {
                continue;
            }
            let group=rec.getReadGroup().map_err(record_error)?.ok_or_else(||exception("java.lang.NullPointerException",r#"Cannot invoke "htsjdk.samtools.SAMReadGroupRecord.getLibrary()" because the return value of "htsjdk.samtools.SAMRecord.getReadGroup()" is null"#))?;
            if self.library != group.getLibrary().unwrap_or("UnknownLibrary") {
                continue;
            }
            let base = item.getReadBase().map_err(array_error)? as u8;
            let raw = if rec.getReadNegativeStrandFlag() {
                SequenceUtil::complement(base)
            } else {
                base
            };
            let second =
                rec.getReadPairedFlag() && rec.getSecondOfPairFlag().map_err(record_error)?;
            let count = if base == reference {
                match (raw, second) {
                    (b'G', false) | (b'C', true) => &mut counts.oxidated_c,
                    (b'G', true) | (b'C', false) => &mut counts.control_c,
                    _ => continue,
                }
            } else if base == alt {
                match (raw, second) {
                    (b'T', false) | (b'A', true) => &mut counts.oxidated_a,
                    (b'T', true) | (b'A', false) => &mut counts.control_a,
                    _ => continue,
                }
            } else {
                continue;
            };
            *count = count.wrapping_add(1);
        }
        Ok(counts)
    }
}
pub struct CollectOxoGMetrics<'a> {
    pub input: &'a str,
    pub output: &'a str,
    pub reference: &'a str,
    pub policy: &'a str,
    pub intervals: Option<&'a str>,
    pub db_snp: Option<&'a str>,
    pub min_q: i32,
    pub min_mq: i32,
    pub min_insert: i32,
    pub max_insert: i32,
    pub include_non_pf: bool,
    pub use_oq: bool,
    pub size: i32,
    pub contexts: Vec<String>,
    pub stop_after: i32,
    pub headers: MetricsFile<i32>,
}
fn ordered(values: impl IntoIterator<Item = String>) -> Vec<String> {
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
#[allow(non_snake_case)]
impl CollectOxoGMetrics<'_> {
    pub const fn requiresReference() -> bool {
        true
    }
    pub fn ordered_contexts(values: &[String]) -> Vec<String> {
        ordered(values.iter().cloned())
    }
    pub fn customCommandLineValidation(&self) -> Option<Vec<String>> {
        let width = self.size.wrapping_mul(2).wrapping_add(1);
        let mut messages = vec![];
        for context in &self.contexts {
            let len = context.encode_utf16().count();
            if len as i32 != width {
                messages.push(format!(
                    "Context {context} is not {width} long as implied by CONTEXT_SIZE={}",
                    self.size
                ));
            } else if context.encode_utf16().nth(len / 2) != Some(u16::from(b'C')) {
                messages.push(format!(
                    "Middle base of context sequence {context} must be C"
                ));
            }
        }
        if self.min_insert < 0 {
            messages.push("MINIMUM_INSERT_SIZE cannot be negative".into());
        }
        if self.max_insert < 0 {
            messages.push("MAXIMUM_INSERT_SIZE cannot be negative".into());
        }
        if self.max_insert < self.min_insert {
            messages.push("MAXIMUM_INSERT_SIZE cannot be less than MINIMUM_INSERT_SIZE".into());
        }
        (!messages.is_empty()).then_some(messages)
    }
    pub fn makeContextStrings(size: i32) -> NativeResult<Vec<String>> {
        let width = size.wrapping_mul(2).wrapping_add(1);
        if width >= 16 {
            return Err(exception(
                "java.lang.OutOfMemoryError",
                if width == i32::MAX {
                    "Requested array size exceeds VM limit"
                } else {
                    "Java heap space"
                },
            )
            .into());
        }
        let words = SequenceUtil::generateAllKmers(width)
            .map_err(|e| exception(e.className(), e.getMessage()))?;
        if size < 0 || size >= width {
            return Err(
                array_error(format!("Index {size} out of bounds for length {width}")).into(),
            );
        }
        Ok(ordered(
            words
                .into_iter()
                .filter(|k| k[size as usize] == b'C')
                .map(|k| String::from_utf8_lossy(&k).into_owned()),
        ))
    }
    pub fn doWork(&mut self) -> NativeResult<i32> {
        IOUtil::assertFileIsReadable(self.input).map_err(io_error)?;
        IOUtil::assertFileIsWritable(self.output).map_err(io_error)?;
        if let Some(p) = self.intervals {
            IOUtil::assertFileIsReadable(p).map_err(io_error)?;
        }
        IOUtil::assertFileIsReadable(self.reference).map_err(io_error)?;
        let mut walker = ReferenceSequenceFileWalker::fromFile(self.reference)?;
        let io = AlignmentIo {
            policy: self.policy.into(),
            reference: Some(self.reference.into()),
            ..Default::default()
        };
        let mut reader = io.reader(self.input).map_err(|e| {
            if let Some(f) = e.downcast_ref::<SamReaderFactoryError>() {
                return Box::new(JavaException {
                    class: f.className(),
                    message: f.getMessage().map(Into::into),
                }) as Box<dyn std::error::Error>;
            }
            e
        })?;
        let header = reader.getFileHeader().ok_or("Missing SAM header")?;
        let dict = header.getSequenceDictionary();
        if !dict.isEmpty() {
            SequenceDictionaryUtils::assertSequenceDictionariesEqual(
                Some(dict),
                &std::path::absolute(self.input)?.to_string_lossy(),
                walker.getSequenceDictionary(),
                &std::path::absolute(self.reference)?.to_string_lossy(),
            )?;
        }
        let groups = header.getReadGroups();
        if groups.is_empty() {
            return Err(exception(
                "picard.PicardException",
                "This analysis requires a read group entry in the alignment file header",
            )
            .into());
        }
        let samples = ordered(
            groups
                .iter()
                .map(|g| g.getSample().unwrap_or("UnknownSample").to_owned()),
        )
        .join(",");
        let libraries = ordered(
            groups
                .iter()
                .map(|g| g.getLibrary().unwrap_or("UnknownLibrary").to_owned()),
        );
        let contexts = if self.contexts.is_empty() {
            Self::makeContextStrings(self.size)?
        } else {
            self.contexts.clone()
        };
        let mut calculators = HashMap::new();
        for ctx in &contexts {
            let list: Vec<_> = libraries
                .iter()
                .map(|lib| Calculator::new(lib.clone(), ctx.clone(), self.min_q, self.use_oq))
                .collect();
            calculators.insert(ctx.as_str(), list);
        }
        let snps = self
            .db_snp
            .map(|p| DbSnpBitSetUtil::fromFile(Some(Path::new(p)), Some(dict)))
            .transpose()?;
        let intervals = self
            .intervals
            .map(|p| -> NativeResult<_> { Ok(IntervalList::fromFile(p)?.uniqued()?) })
            .transpose()?;
        let mut loci = if let Some(list) = &intervals {
            SamLocusIterator::withOptions(&mut reader, Some(list), false)
        } else {
            SamLocusIterator::new(&mut reader)
        }
        .map_err(|e| JavaException {
            class: e.className(),
            message: e.getMessage().map(Into::into),
        })?;
        loci.setEmitUncoveredLoci(false)?;
        loci.setMappingQualityScoreCutoff(self.min_mq);
        loci.setIncludeNonPfReads(self.include_non_pf);
        let mut filters: Vec<Box<dyn SamRecordFilter>> = vec![
            Box::new(SecondaryAlignmentFilter::new()),
            Box::new(DuplicateReadFilter),
        ];
        if self.min_insert > 0 || self.max_insert > 0 {
            filters.push(Box::new(InsertSizeFilter::new(
                self.min_insert,
                self.max_insert,
            )?));
        }
        loci.setSamFilters(Some(filters));
        let mut sites = 0i32;
        let size = self.size as usize;
        let mut buffer = Vec::new();
        while let Some(info) = loci.nextLocus().map_err(|e| JavaException {
            class: e.className(),
            message: e.getMessage().map(Into::into),
        })? {
            let pos = info.getPosition();
            if let Some(db) = &snps
                && db.isDbSnpSite(info.getSequenceName(), pos)?
            {
                continue;
            }
            let bases = walker.get(info.getSequenceIndex())?.getBases();
            let pos = pos as usize;
            if pos <= size || pos > bases.len().saturating_sub(size) {
                continue;
            }
            let base = bases[pos - 1].to_ascii_uppercase();
            if !matches!(base, b'G' | b'C') {
                continue;
            }
            buffer.clear();
            buffer.extend_from_slice(&bases[pos - 1 - size..pos + size]);
            buffer.make_ascii_uppercase();
            if base == b'G' {
                buffer.reverse();
                for b in &mut buffer {
                    *b = SequenceUtil::complement(*b);
                }
            }
            let Some(list) = calculators.get_mut(std::str::from_utf8(&buffer)?) else {
                continue;
            };
            for calc in list {
                calc.accept(&info, base)?;
            }
            sites = sites.wrapping_add(1);
            if sites >= self.stop_after {
                break;
            }
        }
        for i in map_order(&contexts) {
            for calc in &calculators[contexts[i].as_str()] {
                let mut metric = calc.finish();
                metric.SAMPLE_ALIAS = Some(samples.clone());
                self.headers
                    .addMetric(metric_view(&metric.to_metric_base()).into_owned());
            }
        }
        self.headers.writeFile(self.output)?;
        Ok(0)
    }
}
// Shared with ConvertSequencingArtifactToOxoG. The public field order determines
// both the on-disk columns and the values read from another Picard instance.
use crate::picard::metrics::multilevel_metrics::{MetricBean, metric_fields};
#[derive(Clone, Debug, Default)]
#[allow(non_snake_case)]
pub struct CpcgMetrics {
    pub SAMPLE_ALIAS: Option<String>,
    pub LIBRARY: Option<String>,
    pub CONTEXT: Option<String>,
    pub TOTAL_SITES: i32,
    pub TOTAL_BASES: i64,
    pub REF_NONOXO_BASES: i64,
    pub REF_OXO_BASES: i64,
    pub REF_TOTAL_BASES: i64,
    pub ALT_NONOXO_BASES: i64,
    pub ALT_OXO_BASES: i64,
    pub OXIDATION_ERROR_RATE: f64,
    pub OXIDATION_Q: f64,
    pub C_REF_REF_BASES: i64,
    pub G_REF_REF_BASES: i64,
    pub C_REF_ALT_BASES: i64,
    pub G_REF_ALT_BASES: i64,
    pub C_REF_OXO_ERROR_RATE: f64,
    pub C_REF_OXO_Q: f64,
    pub G_REF_OXO_ERROR_RATE: f64,
    pub G_REF_OXO_Q: f64,
}
impl MetricBean for CpcgMetrics {
    const CLASS: &'static str = "picard.analysis.CollectOxoGMetrics$CpcgMetrics";
    metric_fields!(
        SAMPLE_ALIAS,
        LIBRARY,
        CONTEXT,
        TOTAL_SITES,
        TOTAL_BASES,
        REF_NONOXO_BASES,
        REF_OXO_BASES,
        REF_TOTAL_BASES,
        ALT_NONOXO_BASES,
        ALT_OXO_BASES,
        OXIDATION_ERROR_RATE,
        OXIDATION_Q,
        C_REF_REF_BASES,
        G_REF_REF_BASES,
        C_REF_ALT_BASES,
        G_REF_ALT_BASES,
        C_REF_OXO_ERROR_RATE,
        C_REF_OXO_Q,
        G_REF_OXO_ERROR_RATE,
        G_REF_OXO_Q
    );
}
impl CpcgMetrics {
    pub(super) fn compute_rates(&mut self) {
        self.OXIDATION_ERROR_RATE = self
            .ALT_OXO_BASES
            .wrapping_sub(self.ALT_NONOXO_BASES)
            .max(1) as f64
            / self.TOTAL_BASES as f64;
        self.OXIDATION_Q = -10.0 * self.OXIDATION_ERROR_RATE.log10();
        let c = self.C_REF_ALT_BASES as f64
            / self.C_REF_ALT_BASES.wrapping_add(self.C_REF_REF_BASES) as f64;
        let g = self.G_REF_ALT_BASES as f64
            / self.G_REF_ALT_BASES.wrapping_add(self.G_REF_REF_BASES) as f64;
        // Java Math.max propagates a NaN from zero coverage.
        let floor = |x: f64| if x < 1e-10 { 1e-10 } else { x };
        self.C_REF_OXO_ERROR_RATE = floor(c - g);
        self.G_REF_OXO_ERROR_RATE = floor(g - c);
        self.C_REF_OXO_Q = -10.0 * self.C_REF_OXO_ERROR_RATE.log10();
        self.G_REF_OXO_Q = -10.0 * self.G_REF_OXO_ERROR_RATE.log10();
    }
}
