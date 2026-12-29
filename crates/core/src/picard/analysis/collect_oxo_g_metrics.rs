//! Port of picard/analysis/CollectOxoGMetrics.java (owner: T13).
use crate::helpers::paths::absolute_path;
use crate::helpers::{
    exceptions::{self, error, library_error, record_error},
    lifecycle,
    strings::hash_set_order,
};
use crate::{
    helpers::{
        hts_records::AlignmentIo,
        jvm_heap::reserve_words,
        oxo_read_counter::{OxoPileup, OxoReadCounter},
    },
    picard::{
        cmdline::command_line_program::NativeResult,
        util::{
            db_snp_bit_set_util::DbSnpBitSetUtil, graph_utils::map_order,
            sequence_dictionary_utils::SequenceDictionaryUtils,
        },
    },
};
use ruhtsjdk::htsjdk::samtools::{
    SamReader,
    filter::{DuplicateReadFilter, InsertSizeFilter, SamRecordFilter, SecondaryAlignmentFilter},
    metrics::MetricsFile,
    reference::ReferenceSequenceFileWalker,
    util::{
        CountedLocus, CountingLocusIterator, IOUtil, IOUtilError, IntervalList, Locatable, Locus,
        SequenceUtil, fast_hash::FastHashMap,
    },
};
use rupicard_jdk::java::lang::{math, throwable::JavaException};
use std::{
    path::Path,
    time::{Duration, Instant},
};

const CLASS: &str = "CollectOxoGMetrics";
fn io_error(e: IOUtilError) -> JavaException {
    error(e.className(), e.getMessage())
}
fn array_error(msg: String) -> JavaException {
    error("java.lang.ArrayIndexOutOfBoundsException", msg)
}
#[derive(Debug, Default, PartialEq)]
pub struct Counts {
    pub(crate) control_a: i32,
    pub(crate) oxidated_a: i32,
    pub(crate) control_c: i32,
    pub(crate) oxidated_c: i32,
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
type OxoLocus = CountedLocus<OxoReadCounter>;
pub struct Calculator {
    library: String,
    /// The place of the library in the counts of a position.
    library_index: usize,
    context: String,
    min_q: i32,
    use_oq: bool,
    sites: i32,
    c: Strand,
    g: Strand,
}
#[allow(non_snake_case)]
impl Calculator {
    pub fn new(
        library: String,
        library_index: usize,
        context: String,
        min_q: i32,
        use_oq: bool,
    ) -> Self {
        Self {
            library,
            library_index,
            context,
            min_q,
            use_oq,
            sites: 0,
            c: Strand::default(),
            g: Strand::default(),
        }
    }
    pub fn accept(&mut self, info: &OxoLocus, reference: u8) -> NativeResult<()> {
        let counts = self.computeAlleleFraction(info.counts(), reference)?;
        if counts.total() > 0 {
            self.sites = self.sites.wrapping_add(1);
            match reference {
                b'C' => self.c.accumulate(&counts),
                b'G' => self.g.accumulate(&counts),
                _ => {
                    return Err(error(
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
    // Equivalence: EQP-OXO-COUNTS
    pub fn computeAlleleFraction(&self, bases: &OxoPileup, reference: u8) -> NativeResult<Counts> {
        let mut counts = Counts::default();
        if let Some(bases) = bases.library(self.library_index) {
            // A base is oxidated if the instrument read a G, or a T instead of it, in the first
            // read, or their complements in the second.
            let (oxidated, control, base, alt) = if reference == b'C' {
                (&bases[1], &bases[0], 1, 0)
            } else {
                (&bases[0], &bases[1], 2, 3)
            };
            counts = Counts {
                control_a: control[alt],
                oxidated_a: oxidated[alt],
                control_c: control[base],
                oxidated_c: oxidated[base],
            };
        }
        let alt = if reference == b'C' { b'A' } else { b'T' };
        for item in bases.others() {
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
                item.getBaseQuality().map_err(record_error)?
            };
            if i32::from(qual) < self.min_q {
                continue;
            }
            let group=rec.getReadGroup().map_err(record_error)?.ok_or_else(||error("java.lang.NullPointerException",r#"Cannot invoke "htsjdk.samtools.SAMReadGroupRecord.getLibrary()" because the return value of "htsjdk.samtools.SAMRecord.getReadGroup()" is null"#))?;
            if self.library != group.getLibrary().unwrap_or("UnknownLibrary") {
                continue;
            }
            let base = item.getReadBase().map_err(record_error)? as u8;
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
#[allow(non_snake_case)]
impl CollectOxoGMetrics<'_> {
    pub const fn requiresReference() -> bool {
        true
    }
    pub fn ordered_contexts(values: &[String]) -> Vec<String> {
        hash_set_order(values.iter().cloned())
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
        // A list node and an array for each word, and a string for each fourth one.
        reserve_words(width, 80.0)?;
        let words = SequenceUtil::generateAllKmers(width)
            .map_err(|e| error(e.className(), e.getMessage()))?;
        if size < 0 || size >= width {
            return Err(
                array_error(format!("Index {size} out of bounds for length {width}")).into(),
            );
        }
        let contexts = hash_set_order(
            words
                .into_iter()
                .filter(|k| k[size as usize] == b'C')
                .map(|k| String::from_utf8_lossy(&k).into_owned()),
        );
        lifecycle::log(CLASS).info([format!("Generated {} context strings.", contexts.len())]);
        Ok(contexts)
    }
    pub fn doWork(&mut self) -> NativeResult<i32> {
        IOUtil::assertFileIsReadable(self.input).map_err(io_error)?;
        IOUtil::assertFileIsWritable(self.output).map_err(io_error)?;
        if let Some(p) = self.intervals {
            IOUtil::assertFileIsReadable(p).map_err(io_error)?;
        }
        IOUtil::assertFileIsReadable(self.reference).map_err(io_error)?;
        let mut walker =
            ReferenceSequenceFileWalker::fromFile(IOUtil::absolutePath(self.reference)?)?;
        let io = AlignmentIo {
            policy: self.policy.into(),
            reference: Some(self.reference.into()),
            ..Default::default()
        };
        let mut reader = io.reader(self.input)?;
        let header = reader.getFileHeader().ok_or("Missing SAM header")?;
        let dict = header.getSequenceDictionary();
        if !dict.isEmpty() {
            SequenceDictionaryUtils::assertSequenceDictionariesEqual(
                Some(dict),
                &absolute_path(self.input.as_ref()).to_string_lossy(),
                walker.getSequenceDictionary()?,
                &absolute_path(self.reference.as_ref()).to_string_lossy(),
            )?;
        }
        let groups = header.getReadGroups();
        if groups.is_empty() {
            return Err(error(
                "picard.PicardException",
                "This analysis requires a read group entry in the alignment file header",
            )
            .into());
        }
        let samples = hash_set_order(
            groups
                .iter()
                .map(|g| g.getSample().unwrap_or("UnknownSample").to_owned()),
        )
        .join(",");
        let libraries = hash_set_order(
            groups
                .iter()
                .map(|g| g.getLibrary().unwrap_or("UnknownLibrary").to_owned()),
        );
        let contexts = if self.contexts.is_empty() {
            // With 4^11 words Picard fails at 498 MiB for one library and at 1113 MiB for three.
            // This gives 476 and 1068 MiB.
            let width = self.size.wrapping_mul(2).wrapping_add(1);
            reserve_words(width, 45.0 + 74.0 * libraries.len() as f64)?;
            Self::makeContextStrings(self.size)?
        } else {
            self.contexts.clone()
        };
        let mut calculators = FastHashMap::default();
        for ctx in &contexts {
            let list: Vec<_> = libraries
                .iter()
                .enumerate()
                .map(|(i, lib)| {
                    Calculator::new(lib.clone(), i, ctx.clone(), self.min_q, self.use_oq)
                })
                .collect();
            calculators.insert(ctx.as_bytes(), list);
        }
        let log = lifecycle::log(CLASS);
        log.info(["Loading dbSNP File: ", self.db_snp.unwrap_or("null")]);
        let snps = self
            .db_snp
            .map(|p| DbSnpBitSetUtil::fromFile(Some(Path::new(p)), Some(dict)))
            .transpose()?;
        let intervals = self
            .intervals
            .map(|p| -> NativeResult<_> { Ok(IntervalList::fromFile(p)?.uniqued()?) })
            .transpose()?;
        let use_index = intervals.is_none() && reader.hasIndex();
        let counter = OxoReadCounter::new(libraries, self.min_q, self.use_oq);
        let mut loci =
            CountingLocusIterator::withCounter(&mut reader, intervals.as_ref(), use_index, counter)
                .map_err(library_error)?;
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
        log.info(["Starting iteration."]);
        let mut next_message: Option<Instant> = None;
        let mut sites = 0i32;
        let size = self.size as usize;
        let mut buffer = Vec::new();
        while let Some(info) = loci.lendLocus().map_err(library_error)? {
            let pos = info.getPosition();
            if let Some(db) = &snps
                && db.isDbSnpSite(info.getContig(), pos)?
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
            let Some(list) = calculators.get_mut(buffer.as_slice()) else {
                continue;
            };
            for calc in list {
                calc.accept(info, base)?;
            }
            sites = sites.wrapping_add(1);
            // A line at the first of these sites, and at most one in a minute after it.
            if sites % 100 == 0 {
                let now = Instant::now();
                if next_message.is_none_or(|time| now > time) {
                    log.info([format!(
                        "Visited {sites} sites of interest. Last site: {}:{pos}",
                        info.getContig().unwrap_or("null")
                    )]);
                    next_message = Some(now + Duration::from_mins(1));
                }
            }
            if sites >= self.stop_after {
                break;
            }
        }
        // One row at a time, as there are millions of them with a large CONTEXT_SIZE.
        let rows = map_order(&contexts)
            .into_iter()
            .flat_map(|i| &calculators[contexts[i].as_bytes()])
            .map(|calc| {
                let mut metric = calc.finish();
                metric.SAMPLE_ALIAS = Some(samples.clone());
                metric.to_metric_base()
            });
        self.headers
            .writeFileWithRows(self.output, rows)
            .map_err(|e| exceptions::metrics_file(self.output, e))?;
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
        self.OXIDATION_Q = -10.0 * math::log10(self.OXIDATION_ERROR_RATE);
        let c = self.C_REF_ALT_BASES as f64
            / self.C_REF_ALT_BASES.wrapping_add(self.C_REF_REF_BASES) as f64;
        let g = self.G_REF_ALT_BASES as f64
            / self.G_REF_ALT_BASES.wrapping_add(self.G_REF_REF_BASES) as f64;
        // Java Math.max propagates a NaN from zero coverage.
        let floor = |x: f64| if x < 1e-10 { 1e-10 } else { x };
        self.C_REF_OXO_ERROR_RATE = floor(c - g);
        self.G_REF_OXO_ERROR_RATE = floor(g - c);
        self.C_REF_OXO_Q = -10.0 * math::log10(self.C_REF_OXO_ERROR_RATE);
        self.G_REF_OXO_Q = -10.0 * math::log10(self.G_REF_OXO_ERROR_RATE);
    }
}

/// Observed with Picard. The input ends too early while the reader is opened or while the loci are
/// read, or the interval list has another dictionary.
#[test]
fn an_input_that_cannot_be_read_fails_with_a_cause() {
    use exceptions::tests::gzip_without_end;
    let folder = std::env::temp_dir().join(format!("oxo-cause-{}", std::process::id()));
    std::fs::create_dir_all(&folder).unwrap();
    let path = |name: &str| folder.join(name).to_str().unwrap().to_owned();
    let bases = "ACGTTGCA".repeat(125);
    let header = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:c\tLN:1000\n@RG\tID:g\tSM:s\tLB:l\n";
    let read = format!(
        "r\t0\tc\t1\t60\t100M\t*\t0\t0\t{}\t{}\tRG:Z:g\n",
        &bases[..100],
        "I".repeat(100)
    );
    let short = format!("{header}{read}");
    let long = format!("{header}{}", read.repeat(4000));
    for (name, content) in [
        ("r.fa", format!(">c\n{bases}\n").into_bytes()),
        ("r.fa.fai", b"c\t1000\t3\t1000\t1001\n".to_vec()),
        ("r.dict", b"@HD\tVN:1.6\n@SQ\tSN:c\tLN:1000\n".to_vec()),
        ("list", b"@SQ\tSN:c\tLN:999\nc\t1\t800\t+\tx\n".to_vec()),
        ("open.sam.gz", gzip_without_end(&short)),
        ("loci.sam.gz", gzip_without_end(&long)),
        ("whole.sam", short.into_bytes()),
    ] {
        std::fs::write(path(name), content).unwrap();
    }
    let (list, end) = (path("list"), "Unexpected end of ZLIB input stream");
    for (name, intervals, class, below, text) in [
        (
            "open.sam.gz",
            None,
            "htsjdk.samtools.util.RuntimeIOException",
            "java.io.EOFException",
            end,
        ),
        (
            "loci.sam.gz",
            None,
            "htsjdk.samtools.util.RuntimeIOException",
            "java.io.EOFException",
            end,
        ),
        (
            "whole.sam",
            Some(list.as_str()),
            "htsjdk.samtools.util.SequenceUtil$SequenceListsDifferException",
            "htsjdk.samtools.util.SequenceUtil$SequenceListsDifferException",
            "Sequences at index 0 don't match: 0/999/c 0/1000/c",
        ),
    ] {
        let error = CollectOxoGMetrics {
            input: &path(name),
            output: &path("o.txt"),
            reference: &path("r.fa"),
            policy: "STRICT",
            intervals,
            db_snp: None,
            min_q: 20,
            min_mq: 30,
            min_insert: 60,
            max_insert: 600,
            include_non_pf: true,
            use_oq: true,
            size: 1,
            contexts: Vec::new(),
            stop_after: i32::MAX,
            headers: MetricsFile::new(),
        }
        .doWork()
        .unwrap_err();
        let error = exceptions::of(&*error);
        assert_eq!(error.class(), class, "{name}");
        let cause = error
            .getCause()
            .unwrap_or_else(|| panic!("{name}: no cause"));
        assert_eq!(cause.toString().to_string(), format!("{below}: {text}"));
    }
    std::fs::remove_dir_all(folder).unwrap();
}
