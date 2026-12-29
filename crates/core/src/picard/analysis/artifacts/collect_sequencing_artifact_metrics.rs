//! Port of `picard/analysis/artifacts/CollectSequencingArtifactMetrics.java` (owner: T13).

use super::{
    artifact_counter::{ArtifactCounter, MetricList, WORD_BYTES},
    context_accumulator::{AlignedBases, ContextCounts, ContextTable},
    error_summary_metrics::ErrorSummaryMetrics,
    sequencing_artifact_metrics::SequencingArtifactMetrics as Names,
};
use crate::helpers::exceptions;
use crate::helpers::jvm_heap::reserve_words;
use crate::helpers::strings::{decode_utf8, hash_set_order};
use crate::picard::{
    analysis::{
        mergeable_metric_base::MergeableMetricBase, single_pass_sam_program::SinglePassCollector,
    },
    cmdline::command_line_program::NativeResult,
    metrics::multilevel_metrics::MetricBean,
    util::{db_snp_bit_set_util::DbSnpBitSetUtil, graph_utils::map_order},
};
use ruhtsjdk::htsjdk::samtools::{SAMFileHeader, SAMRecord};
use ruhtsjdk::htsjdk::samtools::{
    filter::{
        AggregateFilter, AlignedFilter, DuplicateReadFilter, FailsVendorReadQualityFilter,
        InsertSizeFilter, MappingQualityFilter, SamRecordFilter, SecondaryAlignmentFilter,
    },
    metrics::MetricsFile,
    reference::ReferenceSequence,
    util::{IOUtil, IntervalList, IntervalListReferenceSequenceMask, SequenceUtil},
};
use std::collections::BTreeMap;
use std::{
    collections::{HashMap, HashSet},
    path::Path,
    sync::{Arc, OnceLock},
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

#[derive(Clone, Default)]
struct ReferenceCache {
    index: Option<i32>,
    /// The text that Picard cuts contexts from, with one byte for each UTF-16 unit. A unit beyond
    /// ASCII is `OTHER`.
    sequence: Arc<String>,
}
impl ReferenceCache {
    /// A letter that is neither N nor in a context that Picard counts, like all units it stands for.
    const OTHER: char = '?';

    // Equivalence: EQP-ARTIFACT-CONTEXTS
    fn load(&mut self, reference: &ReferenceSequence) {
        if self.index != Some(reference.getContigIndex()) {
            let mut text = decode_utf8(reference.getBases()).to_uppercase();
            if !text.is_ascii() {
                let units = text.encode_utf16();
                text = units
                    .map(|unit| match u8::try_from(unit) {
                        Ok(unit) if unit.is_ascii() => char::from(unit),
                        _ => Self::OTHER,
                    })
                    .collect();
            }
            self.sequence = text.into();
            self.index = Some(reference.getContigIndex());
        }
    }
}

pub struct CollectSequencingArtifactMetrics<'a> {
    options: ArtifactOptions<'a>,
    headers: MetricsFile<i32>,
    paths: [String; 5],
    // RuHTSJDK's mask borrows the list header. The caller owns the storage
    // for the full single-pass scan, including setup and finish.
    intervals: &'a OnceLock<IntervalList>,
    interval_mask: Option<IntervalListReferenceSequenceMask<'a>>,
    snps: Option<DbSnpBitSetUtil>,
    filter: AggregateFilter<'static>,
    cache: ReferenceCache,
    counters: HashMap<String, ArtifactCounter>,
    batch: Option<(Arc<HashSet<String>>, Arc<ContextTable>)>,
    order: Vec<String>,
}

/// Picard adds the rows of all libraries to a file and then writes it. With a large CONTEXT_SIZE
/// there are millions of them, so they are converted one at a time while the file is written.
fn write_rows<T: MetricBean>(
    file: &MetricsFile<i32>,
    path: &str,
    libraries: &[MetricList<T>],
    keep: impl Fn(&T) -> bool,
) -> NativeResult<()> {
    let libraries: Vec<_> = libraries.iter().map(|rows| rows.borrow()).collect();
    let rows = libraries
        .iter()
        .flat_map(|rows| rows.iter().flatten())
        .map(|row| row.borrow())
        .filter(|row| keep(row))
        .map(|row| row.to_metric_base());
    file.writeFileWithRows(path, rows)
        .map_err(|e| exceptions::metrics_file(path, e))?;
    Ok(())
}

#[allow(non_snake_case)]
impl<'a> CollectSequencingArtifactMetrics<'a> {
    pub const fn requiresReference() -> bool {
        true
    }
    pub fn ordered_contexts(values: &[String]) -> Vec<String> {
        hash_set_order(values.iter().cloned())
    }
    pub fn new(
        options: ArtifactOptions<'a>,
        headers: MetricsFile<i32>,
        intervals: &'a OnceLock<IntervalList>,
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
            batch: None,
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
        cache.load(reference);
        let end = start.wrapping_add(width);
        cache
            .sequence
            .get(start as usize..end as usize)
            .ok_or_else(|| {
                exceptions::error(
                    "java.lang.StringIndexOutOfBoundsException",
                    format!("begin {start}, end {end}, length {}", cache.sequence.len()),
                )
                .into()
            })
    }
}
#[derive(Clone, Copy)]
struct ReadOptions {
    include_non_pf: bool,
    duplicates: bool,
    min_mapping: i32,
    unpaired: bool,
    max_insert: i32,
    min_insert: i32,
    use_oq: bool,
    size: i32,
    min_quality: i32,
}
impl From<&ArtifactOptions<'_>> for ReadOptions {
    fn from(p: &ArtifactOptions<'_>) -> Self {
        Self {
            include_non_pf: p.include_non_pf,
            duplicates: p.duplicates,
            min_mapping: p.min_mapping,
            unpaired: p.unpaired,
            max_insert: p.max_insert,
            min_insert: p.min_insert,
            use_oq: p.use_oq,
            size: p.size,
            min_quality: p.min_quality,
        }
    }
}
impl ReadOptions {
    fn filters(&self) -> NativeResult<AggregateFilter<'static>> {
        let p = self;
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
        Ok(AggregateFilter::new(filters))
    }
}
trait Counter {
    fn block(&mut self, block: AlignedBases<'_>, rec: &SAMRecord) -> bool;
    fn base(&mut self, context: &str, base: u8, rec: &SAMRecord) -> NativeResult<()>;
}
impl Counter for ArtifactCounter {
    fn block(&mut self, block: AlignedBases<'_>, rec: &SAMRecord) -> bool {
        self.count_block(block, rec)
    }
    fn base(&mut self, context: &str, base: u8, rec: &SAMRecord) -> NativeResult<()> {
        Ok(self.countRecord(Some(context), char::from(base), Some(rec))?)
    }
}
impl Counter for ContextCounts {
    fn block(&mut self, block: AlignedBases<'_>, rec: &SAMRecord) -> bool {
        self.block(block, rec);
        true
    }
    fn base(&mut self, context: &str, base: u8, rec: &SAMRecord) -> NativeResult<()> {
        Ok(self.base(context, base, rec)?)
    }
}
trait Counters {
    type Value: Counter;
    fn counter(&mut self, library: &str) -> Option<&mut Self::Value>;
}
impl Counters for HashMap<String, ArtifactCounter> {
    type Value = ArtifactCounter;
    fn counter(&mut self, library: &str) -> Option<&mut ArtifactCounter> {
        self.get_mut(library)
    }
}
struct Local {
    libraries: Arc<HashSet<String>>,
    table: Arc<ContextTable>,
    counts: HashMap<String, ContextCounts>,
}
impl Counters for Local {
    type Value = ContextCounts;
    fn counter(&mut self, library: &str) -> Option<&mut ContextCounts> {
        if !self.counts.contains_key(library) {
            if !self.libraries.contains(library) {
                return None;
            }
            self.counts
                .insert(library.to_owned(), ContextCounts::new(self.table.clone()));
        }
        self.counts.get_mut(library)
    }
}
impl CollectSequencingArtifactMetrics<'_> {
    // Equivalence: EQP-ARTIFACT-CONTEXTS
    #[allow(clippy::too_many_arguments)]
    fn count(
        rec: &SAMRecord,
        reference: Option<&ReferenceSequence>,
        p: &ReadOptions,
        filter: &mut AggregateFilter<'_>,
        cache: &mut ReferenceCache,
        counters: &mut impl Counters,
        mask: Option<&IntervalListReferenceSequenceMask<'_>>,
        snps: Option<&DbSnpBitSetUtil>,
    ) -> NativeResult<()> {
        if filter.filterOut(rec)? {
            return Ok(());
        }
        let library = rec
            .getReadGroup()?
            .and_then(|g| g.getLibrary())
            .unwrap_or("UnknownLibrary");
        let counter = counters.counter(library).ok_or_else(|| {
            exceptions::error(
                "picard.PicardException",
                format!("Record contains library that is missing from header: {library}"),
            )
        })?;

        let width = p.size.wrapping_mul(2).wrapping_add(1);
        let bases = rec.tryGetReadBases()?.unwrap_or_default();
        let oq = if p.use_oq {
            rec.getOriginalBaseQualities()?
        } else {
            None
        };
        let quals = match &oq {
            Some(original) => original,
            None => rec.tryGetBaseQualities()?.unwrap_or_default(),
        };
        for block in rec.getAlignmentBlocks()? {
            // Without intervals and variants, and if no access in the loop below can fail, all of
            // the loop depends only on the bases, their qualities and the reference. A damaged
            // position can leave the range of `int` there, and the context is then not found.
            // Letters beyond ASCII can make the text shorter than the contig, and a context at its
            // end then fails.
            let last = block.getReferenceStart().checked_add(block.getLength());
            if mask.is_none()
                && snps.is_none()
                && block.getReferenceStart() > 0
                && last.and_then(|last| last.checked_add(p.size)).is_some()
                && let Some(r) = reference
                && let Ok(first) = usize::try_from(block.getReadStart().wrapping_sub(1))
                && let Ok(position) = usize::try_from(block.getReferenceStart().wrapping_sub(1))
                && let Some(end) = first.checked_add(block.getLength().max(0) as usize)
                && let (Some(bases), Some(qualities)) =
                    (bases.get(first..end), quals.get(first..end))
            {
                cache.load(r);
                let aligned = AlignedBases {
                    bases,
                    qualities,
                    min_quality: p.min_quality,
                    reference: cache.sequence.as_bytes(),
                    position,
                };
                if aligned.reference.len() == r.getBases().len() && counter.block(aligned, rec) {
                    continue;
                }
            }
            for offset in 0..block.getLength() {
                let index = block.getReadStart().wrapping_add(offset).wrapping_sub(1);
                let pos = block.getReferenceStart().wrapping_add(offset);
                let at = |b: &[u8]| {
                    b.get(index as usize).copied().ok_or_else(|| {
                        exceptions::error(
                            "java.lang.ArrayIndexOutOfBoundsException",
                            format!("Index {index} out of bounds for length {}", b.len()),
                        )
                    })
                };
                if i32::from(at(quals)? as i8) < p.min_quality {
                    continue;
                }
                let base = at(bases)?.to_ascii_uppercase();
                if base == b'N' {
                    continue;
                }
                // A read on an unknown contig has no reference, which Java notices at the first use.
                let used_by = |method: &str| {
                    reference.ok_or_else(|| {
                        exceptions::null(format!(
                            r#"Cannot invoke "htsjdk.samtools.reference.ReferenceSequence.{method}()" because "ref" is null"#
                        ))
                    })
                };
                if let Some(mask) = &mask
                    && !mask.get(used_by("getContigIndex")?.getContigIndex(), pos)?
                {
                    continue;
                }
                if let Some(snps) = &snps
                    && snps.isDbSnpSite(Some(used_by("getName")?.getName()), pos)?
                {
                    continue;
                }
                let start = pos.wrapping_sub(p.size).wrapping_sub(1);
                if start < 0 {
                    continue;
                }
                let r = used_by("length")?;
                if start.wrapping_add(width) > r.length() {
                    continue;
                }
                let context = Self::getRefContext(cache, r, start, width)?;
                if context.as_bytes().contains(&b'N') || !SequenceUtil::isUpperACGTN(base) {
                    continue;
                }
                counter.base(context, base, rec)?;
            }
        }
        Ok(())
    }
}

use super::super::single_pass_sam_program::{BatchProgram, Counts, Plan, Totals};
pub(crate) type Libraries =
    HashMap<String, Vec<[super::context_accumulator::AlignmentAccumulator; 4]>>;
impl BatchProgram for CollectSequencingArtifactMetrics<'_> {
    // Equivalence: EQP-METRIC-BATCHES
    fn plan(&mut self, reference: Option<&Arc<ReferenceSequence>>) -> Option<Plan> {
        let r = reference?.clone();
        self.cache.load(&r);
        let (libraries, table) = self.batch.as_ref()?;
        let cache = self.cache.clone();
        let local = Local {
            libraries: libraries.clone(),
            table: table.clone(),
            counts: HashMap::new(),
        };
        let options = ReadOptions::from(&self.options);
        Some(Plan::new(
            move || Ok((options.filters()?, cache, local)),
            move |(filter, cache, local), rec| {
                Self::count(rec, Some(&r), &options, filter, cache, local, None, None)
            },
            |(_, _, local)| {
                Totals::Artifacts(local.counts.into_iter().map(|(k, v)| (k, v.rows)).collect())
            },
        ))
    }
    // Equivalence: EQP-METRIC-BATCHES
    fn merge(&mut self, counts: Counts) -> NativeResult<()> {
        let Totals::Artifacts(counts) = counts.0 else {
            unreachable!("plan and owner agree")
        };
        for (library, rows) in counts {
            self.counters
                .get_mut(&library)
                .expect("known library")
                .full
                .merge_counts(rows)?;
        }
        Ok(())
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
        let samples = hash_set_order(
            groups
                .iter()
                .map(|g| g.getSample().unwrap_or("UnknownSample").to_owned()),
        );
        let libraries = hash_set_order(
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
                Some(&[]),
                self.intervals.get(),
            )?);
        }
        self.filter = ReadOptions::from(p).filters()?;
        let sample = samples.join(",");
        self.order = map_order(&libraries)
            .into_iter()
            .map(|i| libraries[i].clone())
            .collect();
        // Picard would fail while it makes the metrics, before it writes a file.
        let width = p.size.wrapping_mul(2).wrapping_add(1);
        reserve_words(width, WORD_BYTES * (libraries.len() + 1) as f64)?;
        for lib in libraries {
            let counter = ArtifactCounter::new(Some(&sample), Some(&lib), p.size, p.tandem)?;
            self.counters.insert(lib, counter);
        }
        Ok(())
    }
    // Equivalence: EQP-ARTIFACT-CONTEXTS
    fn acceptRead(
        &mut self,
        rec: &SAMRecord,
        reference: Option<&ReferenceSequence>,
    ) -> NativeResult<()> {
        Self::count(
            rec,
            reference,
            &ReadOptions::from(&self.options),
            &mut self.filter,
            &mut self.cache,
            &mut self.counters,
            self.interval_mask.as_ref(),
            self.snps.as_ref(),
        )
    }
    fn batch_program(&mut self) -> Option<&mut dyn BatchProgram> {
        if self.interval_mask.is_some()
            || self.snps.is_some()
            || !(0..=2).contains(&self.options.size)
        {
            return None;
        }
        let words = 1usize << (2 * (2 * self.options.size + 1));
        if self.order.len() > 8192 / words {
            return None;
        }
        if self.batch.is_none() {
            let table = self.counters.get(self.order.first()?)?.full.table()?;
            self.batch = Some((
                Arc::new(self.order.iter().cloned().collect()),
                Arc::new(table.clone()),
            ));
        }
        Some(self)
    }
    fn finish(&mut self) -> NativeResult<()> {
        let selected = &self.options.contexts;
        let keep = |v: &Option<String>| {
            selected.is_empty() || v.as_ref().is_some_and(|x| selected.contains(x))
        };
        for library in &self.order {
            self.counters
                .get_mut(library)
                .expect("counter created during setup")
                .finish()?;
        }
        let counters: Vec<_> = self.order.iter().map(|lib| &self.counters[lib]).collect();
        fn rows<T>(
            counters: &[&ArtifactCounter],
            get: impl Fn(&ArtifactCounter) -> MetricList<T>,
        ) -> Vec<MetricList<T>> {
            counters.iter().map(|counter| get(counter)).collect()
        }
        let summaries = rows(&counters, ArtifactCounter::getPreAdapterSummaryMetrics);
        let details = rows(&counters, ArtifactCounter::getPreAdapterDetailMetrics);
        let bias_summaries = rows(&counters, ArtifactCounter::getBaitBiasSummaryMetrics);
        let bias_details = rows(&counters, ArtifactCounter::getBaitBiasDetailMetrics);
        let file = &self.headers;
        let [
            summary_out,
            details_out,
            bias_summary_out,
            bias_details_out,
            error_out,
        ] = &self.paths;
        // Only after the four strand-specific reports have been written may
        // the pre-adapter rows be complemented in place for the error table.
        write_rows(file, details_out, &details, |m| keep(&m.CONTEXT))?;
        write_rows(file, summary_out, &summaries, |_| true)?;
        write_rows(file, bias_details_out, &bias_details, |m| keep(&m.CONTEXT))?;
        write_rows(file, bias_summary_out, &bias_summaries, |_| true)?;
        let mut errors = BTreeMap::new();
        for details in &details {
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
        let mut rows = Vec::new();
        for mut summary in errors.into_values() {
            summary.calculateDerivedFields()?;
            rows.push(summary.to_metric_base());
        }
        file.writeFileWithRows(error_out, rows)
            .map_err(|e| exceptions::metrics_file(error_out, e))?;
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use ruhtsjdk::htsjdk::samtools::{
        SAMReadGroupRecord, SAMSequenceRecord, SAMTagValue, util::Interval,
    };
    use std::sync::Arc;

    fn collector<'a>(
        output: &'a str,
        intervals: Option<&'a str>,
        size: i32,
        storage: &'a OnceLock<IntervalList>,
    ) -> CollectSequencingArtifactMetrics<'a> {
        let options = ArtifactOptions {
            output,
            intervals,
            db_snp: None,
            min_quality: 20,
            min_mapping: 30,
            min_insert: 60,
            max_insert: 600,
            unpaired: false,
            duplicates: false,
            include_non_pf: false,
            tandem: false,
            use_oq: false,
            size,
            contexts: Vec::new(),
            extension: "",
        };
        CollectSequencingArtifactMetrics::new(options, MetricsFile::new(), storage)
    }

    /// Intervals that cover the whole contig exclude no base, but with them `acceptRead` goes
    /// through the loop over single bases.
    #[test]
    fn whole_blocks_and_single_bases_give_the_same_files() {
        let directory = std::env::temp_dir().join(format!("rupicard-sa-{}", std::process::id()));
        std::fs::create_dir_all(&directory).unwrap();
        let path = |name: &str| directory.join(name).to_str().unwrap().to_owned();
        let mut seed = 13_u32;
        let mut random = |n: usize| {
            seed = seed.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
            (seed >> 8) as usize % n
        };
        let header = || {
            let mut header = SAMFileHeader::new();
            let sequence = SAMSequenceRecord::new("chr", 300).unwrap();
            header.addSequence(sequence).unwrap();
            for (id, library) in [("1", "x"), ("2", "y")] {
                let mut group = SAMReadGroupRecord::new(id);
                group.setLibrary(Some(library));
                header.addReadGroup(group).unwrap();
            }
            header
        };
        let mut list = IntervalList::new(header());
        list.add(Interval::new("chr", 1, 300)).unwrap();
        list.write(path("all.interval_list")).unwrap();
        let shared = Arc::new(header());
        for size in 0..4 {
            let alphabet = b"ACGTACGTACGTACGTACGTacgtNR";
            let bases: Vec<_> = (0..300).map(|_| alphabet[random(alphabet.len())]).collect();
            let reference = ReferenceSequence::new("chr", 0, bases.clone());
            let records: Vec<_> = (0..300)
                .map(|_| {
                    let (head, tail) = (1 + random(40), 1 + random(40));
                    let start = random(300 - head - tail - 3);
                    let read =
                        (start..start + head).chain(start + head + 3..start + head + 3 + tail);
                    let read: Vec<_> = read
                        .map(|i| {
                            if random(6) == 0 {
                                alphabet[random(26)]
                            } else {
                                bases[i]
                            }
                        })
                        .collect();
                    let mut record = SAMRecord::new(shared.clone());
                    record.setFlags([99, 147, 163, 83][random(4)]);
                    record.setReferenceName("chr").unwrap();
                    record.setAlignmentStart(start as i32 + 1);
                    record.setMappingQuality(60);
                    record.setInferredInsertSize(200);
                    record.setBaseQualities(
                        read.iter()
                            .map(|_| 10 + random(30) as u8)
                            .collect::<Vec<_>>(),
                    );
                    record.setReadBases(read);
                    record.setCigarString(format!("{head}M3D{tail}M").as_str());
                    let group = SAMTagValue::String(["1", "2"][random(2)].into());
                    record.setAttribute("RG", Some(group)).unwrap();
                    record
                })
                .collect();
            let run = |intervals: Option<&str>| {
                let output = path("out");
                let storage = OnceLock::new();
                let mut program = collector(&output, intervals, size, &storage);
                program.setup(&shared, "").unwrap();
                for record in &records {
                    program.acceptRead(record, Some(&reference)).unwrap();
                }
                program.finish().unwrap();
                program
                    .paths
                    .clone()
                    .map(|path| std::fs::read_to_string(path).unwrap())
            };
            // The context of these positions leaves the range of an `int`. The first is that of a
            // BAM record whose position is the largest number.
            let ends = [
                (i32::MIN, i32::MAX - size, i32::MIN + size),
                (i32::MAX - size.max(1) + 1, i32::MAX - 2 * size, i32::MIN),
            ];
            for (start, begin, end) in &ends[..if size > 0 { 2 } else { 1 }] {
                let mut record = records[0].clone();
                record.setAlignmentStart(*start);
                record.setCigarString("1M");
                record.setReadBases(b"A".to_vec());
                record.setBaseQualities(vec![30]);
                let (output, storage) = (path("out"), OnceLock::new());
                let mut program = collector(&output, None, size, &storage);
                program.setup(&shared, "").unwrap();
                let result = program.acceptRead(&record, Some(&reference));
                let text = format!(
                    "java.lang.StringIndexOutOfBoundsException: begin {begin}, end {end}, length 300"
                );
                assert_eq!(result.map_err(|e| e.to_string()), Err(text));
            }
            let blocks = run(None);
            assert_eq!(blocks, run(Some(&path("all.interval_list"))));
            assert!(blocks.iter().all(|text| text.lines().count() > 5));
        }
        std::fs::remove_dir_all(&directory).unwrap();
    }

    /// A letter beyond ASCII is in no context, and Picard's positions count characters, not bytes.
    #[test]
    fn letters_beyond_ascii_take_one_position_each() {
        let header = || {
            let mut header = SAMFileHeader::new();
            let sequence = SAMSequenceRecord::new("chr", 40).unwrap();
            header.addSequence(sequence).unwrap();
            let group = SAMReadGroupRecord::new("1");
            header.addReadGroup(group).unwrap();
            header
        };
        let shared = Arc::new(header());
        let directory = std::env::temp_dir().join(format!("rupicard-sa8-{}", std::process::id()));
        std::fs::create_dir_all(&directory).unwrap();
        let path = |name: &str| directory.join(name).to_str().unwrap().to_owned();
        let mut list = IntervalList::new(header());
        list.add(Interval::new("chr", 1, 40)).unwrap();
        list.write(path("all.interval_list")).unwrap();
        let intervals = path("all.interval_list");
        let run = |bases: &[u8], intervals: Option<&str>, start: i32, length: usize| {
            let reference = ReferenceSequence::new("chr", 0, bases.to_vec());
            let mut record = SAMRecord::new(shared.clone());
            record.setReferenceName("chr").unwrap();
            record.setFlags(99);
            record.setAlignmentStart(start);
            record.setMappingQuality(60);
            record.setInferredInsertSize(200);
            record.setReadBases(b"GATTACA".repeat(6)[..length].to_vec());
            record.setBaseQualities(vec![30; length]);
            record.setCigarString(format!("{length}M").as_str());
            let group = SAMTagValue::String("1".into());
            record.setAttribute("RG", Some(group)).unwrap();
            let (output, storage) = (path("out"), OnceLock::new());
            let mut program = collector(&output, intervals, 1, &storage);
            program.setup(&shared, "").unwrap();
            program
                .acceptRead(&record, Some(&reference))
                .map_err(|e| e.to_string())?;
            program.finish().unwrap();
            let files = program.paths.clone();
            Ok::<_, String>(files.map(|path| std::fs::read_to_string(path).unwrap()))
        };
        let plain = b"ACGTTGCAAGCTTAGCCATGACGTACGATCCAGTTACGAT";
        for intervals in [None, Some(intervals.as_str())] {
            // One malformed byte takes the place of one base.
            for at in [0, 1, 20, 38, 39] {
                let (mut odd, mut dot) = (plain.to_vec(), plain.to_vec());
                (odd[at], dot[at]) = (0x80, b'.');
                let expected = run(&dot, intervals, 1, 40);
                assert_eq!(run(&odd, intervals, 1, 40), expected);
                assert_ne!(run(plain, intervals, 1, 40), expected);
            }
            // All of these bytes are one character, and the bases behind it move to the left.
            for letter in ["\u{e9}".as_bytes(), b"\xed\xa0\x80", "\u{20ac}".as_bytes()] {
                let odd = [&plain[..20], letter, &plain[20..40 - letter.len()]].concat();
                let moved = [&plain[..20], b".", &plain[20..]].concat();
                let end = 40 - letter.len();
                assert_eq!(
                    run(&odd, intervals, 1, end),
                    run(&moved[..40], intervals, 1, end)
                );
                let text = format!(
                    "java.lang.StringIndexOutOfBoundsException: begin {}, end {}, length {}",
                    end - 1,
                    end + 2,
                    end + 1
                );
                assert_eq!(run(&odd, intervals, 1, 40), Err(text));
            }
        }
        std::fs::remove_dir_all(&directory).unwrap();
    }
}
