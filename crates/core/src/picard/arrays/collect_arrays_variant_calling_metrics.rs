//! Port of picard.arrays.CollectArraysVariantCallingMetrics.
#![allow(non_snake_case)]

use super::{
    arrays_calling_metric_accumulator::{ArraysCallingMetricAccumulator, ArraysCallingResult},
    illumina::arrays_control_info::ArraysControlInfo,
};
use crate::helpers::{exceptions, lifecycle};
use crate::picard::{
    cmdline::command_line_program::NativeResult,
    pedigree::sex::Sex,
    util::db_snp_bit_set_util::DbSnpBitSetUtil,
    vcf::{
        collect_variant_calling_metrics::write_metrics, processor::variant_processor::Builder,
        vcf_utils::open_variant_reader,
    },
};
use ruhtsjdk::htsjdk::samtools::util::parallelism::java_processors;
use ruhtsjdk::htsjdk::{
    samtools::{
        metrics::{MetricBase, MetricField, MetricsFile},
        util::{FormatValue, IOUtil, Iso8601Date},
    },
    variant::{
        utils::SAMSequenceDictionaryExtractor,
        vcf::{VCFHeader, VCFReader},
    },
};
use rupicard_jdk::java::io::file::absolute;
use rupicard_jdk::java::lang::throwable::JavaException;
use rupicard_jdk::java::lang::{integer::parseInt, j_str::JStr};
use std::{
    ops::{Deref, DerefMut},
    path::Path,
    sync::Arc,
};

pub struct CollectArraysVariantCallingMetrics<'a> {
    pub input: &'a str,
    pub output: &'a str,
    pub dbsnp: &'a str,
    pub sequence_dictionary: Option<&'a str>,
    pub num_processors: i32,
    pub call_rate_pf_threshold: f64,
    pub headers: MetricsFile<i32>,
}

impl CollectArraysVariantCallingMetrics<'_> {
    pub fn doWork(&mut self) -> NativeResult<i32> {
        for path in [Some(self.input), Some(self.dbsnp), self.sequence_dictionary]
            .into_iter()
            .flatten()
        {
            IOUtil::assertFileIsReadable(path)?;
        }
        // An index is required even with a single thread.
        let mut reader = open_variant_reader(Path::new(self.input), true)?;
        let header = reader.getFileHeader().clone();
        reader.close()?;
        let dictionary = SAMSequenceDictionaryExtractor::extractDictionary(Path::new(
            self.sequence_dictionary.unwrap_or(self.input),
        ))?;
        let log = lifecycle::log("CollectArraysVariantCallingMetrics");
        log.info(["Loading dbSNP file."]);
        let dbsnp = Arc::new(DbSnpBitSetUtil::createSnpAndIndelBitSets(
            Some(Path::new(self.dbsnp)),
            dictionary.as_ref(),
        )?);
        log.info(["Starting iteration of variants."]);
        let mut controls = Vec::with_capacity(ArraysControlInfo::CONTROL_INFO.len());
        for entry in &ArraysControlInfo::CONTROL_INFO {
            let value = Self::getValueFromVcfOtherHeaderLine(&header, entry.getControl())?;
            let info = Self::parseControlHeaderString(value)?;
            controls.push(ArraysControlCodesSummaryMetrics::withValues(
                info.getControl(),
                info.getCategory(),
                info.getRed(),
                info.getGreen(),
            ));
        }

        let threshold = self.call_rate_pf_threshold;
        let mut builder = Builder::<ArraysCallingMetricAccumulator, ArraysCallingResult>::generatingAccumulatorsBy(
            move || {
                let mut accumulator = ArraysCallingMetricAccumulator::new(Arc::clone(&dbsnp));
                accumulator.setup(&header)?;
                Ok(accumulator)
            },
        );
        builder
            .combiningResultsBy(move |parts| ArraysCallingResult::merge(parts, threshold))?
            .withInput([self.input])?
            .multithreadingBy(self.num_processors)?;
        let result = builder.build()?.process()?;

        // The original opens files only as it writes them. A later I/O
        // failure must leave earlier metrics intact.
        let prefix = absolute(self.output.as_ref())?;
        let filename = |extension: &str| format!("{prefix}.{extension}");
        write_metrics(
            &self.headers,
            &filename(ArraysVariantCallingDetailMetrics::getFileExtension()),
            result
                .details
                .iter()
                .map(ArraysVariantCallingDetailMetrics::as_metric),
        )?;
        write_metrics(
            &self.headers,
            &filename(ArraysVariantCallingSummaryMetrics::getFileExtension()),
            [result.summary.as_metric()],
        )?;
        write_metrics(
            &self.headers,
            &filename(ArraysControlCodesSummaryMetrics::getFileExtension()),
            controls
                .iter()
                .map(ArraysControlCodesSummaryMetrics::as_metric),
        )?;
        Ok(0)
    }

    fn parseControlHeaderString(value: &str) -> NativeResult<ArraysControlInfo> {
        let mut fields: Vec<_> = value.split('|').collect();
        if !value.is_empty() {
            while fields.last() == Some(&"") {
                fields.pop();
            }
        }
        let token = |index: usize| {
            fields.get(index).copied().ok_or_else(|| {
                exceptions::error(
                    "java.lang.ArrayIndexOutOfBoundsException",
                    format!("Index {index} out of bounds for length {}", fields.len()),
                )
            })
        };
        // Integer.valueOf is evaluated before accessing the following field.
        Ok(ArraysControlInfo::new(
            token(0)?,
            token(1)?,
            parseInt(&JStr::from(token(2)?))?,
            parseInt(&JStr::from(token(3)?))?,
        ))
    }

    fn getValueFromVcfOtherHeaderLine<'a>(
        header: &'a VCFHeader,
        key: &str,
    ) -> NativeResult<&'a str> {
        let line = header.getOtherHeaderLine(key).ok_or_else(|| {
            exceptions::error(
                "java.lang.IllegalArgumentException",
                format!("Input VCF file is missing header line of type '{key}'"),
            )
        })?;
        Ok(line.getValue().ok_or_else(|| {
            exceptions::error(
                "java.lang.NullPointerException",
                "Cannot invoke \"String.split(String)\" because \"controlString\" is null",
            )
        })?)
    }

    pub fn customCommandLineValidation(&mut self) -> Option<Vec<String>> {
        if self.num_processors <= 0 {
            let available = java_processors() as i32;
            self.num_processors = available.wrapping_add(self.num_processors).max(1);
        }
        // NaN compares false for both tests.
        if self.call_rate_pf_threshold <= 0.0 || self.call_rate_pf_threshold > 1.0 {
            return Some(vec![
                "The parameter CALL_RATE_PF_THRESHOLD must be > 0 and <= 1.0".to_owned(),
            ]);
        }
        None
    }

    pub fn getSexConcordance(
        reported: Option<&str>,
        fingerprint: Option<&str>,
        autocall: Option<&str>,
    ) -> NativeResult<bool> {
        let mut male = 0;
        let mut female = 0;
        for text in [reported, fingerprint, autocall] {
            match Sex::fromString(text)? {
                Sex::Male => male += 1,
                Sex::Female => female += 1,
                Sex::Unknown | Sex::NotReported => {}
            }
        }
        Ok((female > 1 && male == 0) || (male > 1 && female == 0))
    }
}

fn optional<T: Clone + Into<FormatValue>>(v: &Option<T>) -> FormatValue {
    v.clone().map_or(FormatValue::Null, Into::into)
}

#[derive(Default, Clone, Debug)]
pub struct ArraysVariantCallingSummaryMetrics {
    pub NUM_ASSAYS: i64,
    pub NUM_NON_FILTERED_ASSAYS: i64,
    pub NUM_FILTERED_ASSAYS: i64,
    pub NUM_ZEROED_OUT_ASSAYS: i64,
    pub NUM_SNPS: i64,
    pub NUM_INDELS: i64,
    pub NUM_CALLS: i64,
    pub NUM_AUTOCALL_CALLS: i64,
    pub NUM_NO_CALLS: i64,
    pub NUM_IN_DB_SNP: i64,
    pub NOVEL_SNPS: i64,
    pub PCT_DBSNP: f32,
    pub CALL_RATE: f32,
    pub AUTOCALL_CALL_RATE: f32,
    pub NUM_SINGLETONS: i64,
}

impl ArraysVariantCallingSummaryMetrics {
    pub fn getFileExtension() -> &'static str {
        "arrays_variant_calling_summary_metrics"
    }

    pub fn calculateDerivedFields(&mut self) {
        self.PCT_DBSNP = self.NUM_IN_DB_SNP as f32 / self.NUM_SNPS as f32;
        self.NOVEL_SNPS = self.NUM_SNPS.wrapping_sub(self.NUM_IN_DB_SNP);
        self.CALL_RATE = self.NUM_CALLS as f32 / self.NUM_NON_FILTERED_ASSAYS as f32;
        self.AUTOCALL_CALL_RATE =
            self.NUM_AUTOCALL_CALLS as f32 / self.NUM_NON_FILTERED_ASSAYS as f32;
    }

    // Both calls in Result.merge fold the same per-thread details. Only
    // the detail target also merges metadata and the hidden het counters.
    pub fn foldInto<T: ArraysMergeTarget>(
        target: &mut T,
        metrics: &[ArraysVariantCallingDetailMetrics],
    ) -> NativeResult<()> {
        for detail in metrics {
            target.merge_detail(detail)?;
        }
        Ok(())
    }

    fn fields(&self) -> [MetricField; 15] {
        [
            MetricField::new("NUM_ASSAYS", self.NUM_ASSAYS),
            MetricField::new("NUM_NON_FILTERED_ASSAYS", self.NUM_NON_FILTERED_ASSAYS),
            MetricField::new("NUM_FILTERED_ASSAYS", self.NUM_FILTERED_ASSAYS),
            MetricField::new("NUM_ZEROED_OUT_ASSAYS", self.NUM_ZEROED_OUT_ASSAYS),
            MetricField::new("NUM_SNPS", self.NUM_SNPS),
            MetricField::new("NUM_INDELS", self.NUM_INDELS),
            MetricField::new("NUM_CALLS", self.NUM_CALLS),
            MetricField::new("NUM_AUTOCALL_CALLS", self.NUM_AUTOCALL_CALLS),
            MetricField::new("NUM_NO_CALLS", self.NUM_NO_CALLS),
            MetricField::new("NUM_IN_DB_SNP", self.NUM_IN_DB_SNP),
            MetricField::new("NOVEL_SNPS", self.NOVEL_SNPS),
            MetricField::new("PCT_DBSNP", self.PCT_DBSNP),
            MetricField::new("CALL_RATE", self.CALL_RATE),
            MetricField::new("AUTOCALL_CALL_RATE", self.AUTOCALL_CALL_RATE),
            MetricField::new("NUM_SINGLETONS", self.NUM_SINGLETONS),
        ]
    }

    pub fn as_metric(&self) -> MetricBase {
        MetricBase::withFields(
            "picard.arrays.CollectArraysVariantCallingMetrics$ArraysVariantCallingSummaryMetrics",
            self.fields(),
        )
    }
}

pub trait ArraysMergeTarget {
    fn merge_detail(&mut self, other: &ArraysVariantCallingDetailMetrics) -> NativeResult<()>;
}

impl ArraysMergeTarget for ArraysVariantCallingSummaryMetrics {
    fn merge_detail(&mut self, other: &ArraysVariantCallingDetailMetrics) -> NativeResult<()> {
        self.NUM_ASSAYS = self.NUM_ASSAYS.wrapping_add(other.NUM_ASSAYS);
        self.NUM_NON_FILTERED_ASSAYS = self
            .NUM_NON_FILTERED_ASSAYS
            .wrapping_add(other.NUM_NON_FILTERED_ASSAYS);
        self.NUM_FILTERED_ASSAYS = self
            .NUM_FILTERED_ASSAYS
            .wrapping_add(other.NUM_FILTERED_ASSAYS);
        self.NUM_ZEROED_OUT_ASSAYS = self
            .NUM_ZEROED_OUT_ASSAYS
            .wrapping_add(other.NUM_ZEROED_OUT_ASSAYS);
        self.NUM_SNPS = self.NUM_SNPS.wrapping_add(other.NUM_SNPS);
        self.NUM_INDELS = self.NUM_INDELS.wrapping_add(other.NUM_INDELS);
        self.NUM_CALLS = self.NUM_CALLS.wrapping_add(other.NUM_CALLS);
        self.NUM_AUTOCALL_CALLS = self
            .NUM_AUTOCALL_CALLS
            .wrapping_add(other.NUM_AUTOCALL_CALLS);
        self.NUM_NO_CALLS = self.NUM_NO_CALLS.wrapping_add(other.NUM_NO_CALLS);
        self.NUM_IN_DB_SNP = self.NUM_IN_DB_SNP.wrapping_add(other.NUM_IN_DB_SNP);
        self.NOVEL_SNPS = self.NOVEL_SNPS.wrapping_add(other.NOVEL_SNPS);
        self.NUM_SINGLETONS = self.NUM_SINGLETONS.wrapping_add(other.NUM_SINGLETONS);
        Ok(())
    }
}

#[derive(Default, Clone, Debug)]
pub struct ArraysControlCodesSummaryMetrics {
    pub CONTROL: Option<String>,
    pub CATEGORY: Option<String>,
    pub RED: i32,
    pub GREEN: i32,
}

impl ArraysControlCodesSummaryMetrics {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn withValues(control: &str, category: &str, red: i32, green: i32) -> Self {
        Self {
            CONTROL: Some(control.to_owned()),
            CATEGORY: Some(category.to_owned()),
            RED: red,
            GREEN: green,
        }
    }

    pub fn getFileExtension() -> &'static str {
        "arrays_control_code_summary_metrics"
    }

    pub fn as_metric(&self) -> MetricBase {
        MetricBase::withFields(
            "picard.arrays.CollectArraysVariantCallingMetrics$ArraysControlCodesSummaryMetrics",
            [
                MetricField::new("CONTROL", optional(&self.CONTROL)),
                MetricField::new("CATEGORY", optional(&self.CATEGORY)),
                MetricField::new("RED", self.RED),
                MetricField::new("GREEN", self.GREEN),
            ],
        )
    }
}

#[derive(Default, Clone, Debug)]
pub struct ArraysVariantCallingDetailMetrics {
    pub summary: ArraysVariantCallingSummaryMetrics,
    pub CHIP_WELL_BARCODE: Option<String>,
    pub SAMPLE_ALIAS: Option<String>,
    pub ANALYSIS_VERSION: Option<i32>,
    pub CHIP_TYPE: Option<String>,
    pub AUTOCALL_PF: Option<bool>,
    pub AUTOCALL_DATE: Option<Iso8601Date>,
    pub IMAGING_DATE: Option<Iso8601Date>,
    pub IS_ZCALLED: Option<bool>,
    pub GTC_CALL_RATE: Option<f64>,
    pub AUTOCALL_GENDER: Option<String>,
    pub FP_GENDER: Option<String>,
    pub REPORTED_GENDER: Option<String>,
    pub GENDER_CONCORDANCE_PF: Option<bool>,
    pub HET_PCT: f64,
    pub CLUSTER_FILE_NAME: Option<String>,
    pub P95_GREEN: Option<i32>,
    pub P95_RED: Option<i32>,
    pub AUTOCALL_VERSION: Option<String>,
    pub ZCALL_VERSION: Option<String>,
    pub EXTENDED_MANIFEST_VERSION: Option<String>,
    pub HET_HOMVAR_RATIO: f64,
    pub SCANNER_NAME: Option<String>,
    pub PIPELINE_VERSION: Option<String>,
    pub numHets: i64,
    pub numHomVar: i64,
    pub zcallThresholdsFile: Option<String>,
}

impl Deref for ArraysVariantCallingDetailMetrics {
    type Target = ArraysVariantCallingSummaryMetrics;
    fn deref(&self) -> &Self::Target {
        &self.summary
    }
}
impl DerefMut for ArraysVariantCallingDetailMetrics {
    fn deref_mut(&mut self) -> &mut Self::Target {
        &mut self.summary
    }
}

impl ArraysVariantCallingDetailMetrics {
    pub fn calculateDerivedFields(&mut self, threshold: f64) -> NativeResult<()> {
        self.summary.calculateDerivedFields();
        self.HET_HOMVAR_RATIO = self.numHets as f64 / self.numHomVar as f64;
        self.HET_PCT = self.numHets as f64 / self.NUM_CALLS as f64;
        self.GENDER_CONCORDANCE_PF = Some(CollectArraysVariantCallingMetrics::getSexConcordance(
            self.REPORTED_GENDER.as_deref(),
            self.FP_GENDER.as_deref(),
            self.AUTOCALL_GENDER.as_deref(),
        )?);
        self.IS_ZCALLED = Some(
            self.zcallThresholdsFile
                .as_ref()
                .is_some_and(|s| !s.is_empty()),
        );
        self.AUTOCALL_PF = Some(f64::from(self.AUTOCALL_CALL_RATE) > threshold);
        Ok(())
    }

    pub fn getFileExtension() -> &'static str {
        "arrays_variant_calling_detail_metrics"
    }

    pub fn as_metric(&self) -> MetricBase {
        let fields = [
            MetricField::new("CHIP_WELL_BARCODE", optional(&self.CHIP_WELL_BARCODE)),
            MetricField::new("SAMPLE_ALIAS", optional(&self.SAMPLE_ALIAS)),
            MetricField::new("ANALYSIS_VERSION", optional(&self.ANALYSIS_VERSION)),
            MetricField::new("CHIP_TYPE", optional(&self.CHIP_TYPE)),
            MetricField::new("AUTOCALL_PF", optional(&self.AUTOCALL_PF)),
            MetricField::new("AUTOCALL_DATE", optional(&self.AUTOCALL_DATE)),
            MetricField::new("IMAGING_DATE", optional(&self.IMAGING_DATE)),
            MetricField::new("IS_ZCALLED", optional(&self.IS_ZCALLED)),
            MetricField::new("GTC_CALL_RATE", optional(&self.GTC_CALL_RATE)),
            MetricField::new("AUTOCALL_GENDER", optional(&self.AUTOCALL_GENDER)),
            MetricField::new("FP_GENDER", optional(&self.FP_GENDER)),
            MetricField::new("REPORTED_GENDER", optional(&self.REPORTED_GENDER)),
            MetricField::new(
                "GENDER_CONCORDANCE_PF",
                optional(&self.GENDER_CONCORDANCE_PF),
            ),
            MetricField::new("HET_PCT", self.HET_PCT),
            MetricField::new("CLUSTER_FILE_NAME", optional(&self.CLUSTER_FILE_NAME)),
            MetricField::new("P95_GREEN", optional(&self.P95_GREEN)),
            MetricField::new("P95_RED", optional(&self.P95_RED)),
            MetricField::new("AUTOCALL_VERSION", optional(&self.AUTOCALL_VERSION)),
            MetricField::new("ZCALL_VERSION", optional(&self.ZCALL_VERSION)),
            MetricField::new(
                "EXTENDED_MANIFEST_VERSION",
                optional(&self.EXTENDED_MANIFEST_VERSION),
            ),
            MetricField::new("HET_HOMVAR_RATIO", self.HET_HOMVAR_RATIO),
            MetricField::new("SCANNER_NAME", optional(&self.SCANNER_NAME)),
            MetricField::new("PIPELINE_VERSION", optional(&self.PIPELINE_VERSION)),
        ];
        MetricBase::withFields(
            "picard.arrays.CollectArraysVariantCallingMetrics$ArraysVariantCallingDetailMetrics",
            fields.into_iter().chain(self.summary.fields()),
        )
    }
}

fn unequal(
    name: &str,
    left: impl std::fmt::Display,
    right: impl std::fmt::Display,
) -> JavaException {
    exceptions::error(
        "java.lang.IllegalStateException",
        format!(
            "Field {name} is annotated as @MergeByAssertEquals, but found two different values: {left} & {right}"
        ),
    )
}

impl ArraysMergeTarget for ArraysVariantCallingDetailMetrics {
    fn merge_detail(&mut self, other: &Self) -> NativeResult<()> {
        // MergeableMetricBase first visits the declared fields, then the
        // inherited ones. An absent field can be filled by a later partition.
        macro_rules! merge_equal {
            ($($field:ident),+ $(,)?) => {
                $(
                    match (&self.$field, &other.$field) {
                        (None, Some(_)) => self.$field.clone_from(&other.$field),
                        (Some(left), Some(right)) if left != right =>
                            return Err(unequal(stringify!($field), left, right).into()),
                        _ => {}
                    }
                )+
            }
        }
        merge_equal!(
            CHIP_WELL_BARCODE,
            SAMPLE_ALIAS,
            ANALYSIS_VERSION,
            CHIP_TYPE,
            AUTOCALL_DATE,
            IMAGING_DATE
        );
        // java.lang.Double.equals canonicalizes NaNs and distinguishes ±0.
        if let (Some(left), Some(right)) = (self.GTC_CALL_RATE, other.GTC_CALL_RATE) {
            if left.to_bits() != right.to_bits() && !(left.is_nan() && right.is_nan()) {
                use rupicard_jdk::java::lang::double::toString;
                return Err(unequal("GTC_CALL_RATE", toString(left), toString(right)).into());
            }
        } else if self.GTC_CALL_RATE.is_none() {
            self.GTC_CALL_RATE = other.GTC_CALL_RATE;
        }
        merge_equal!(
            AUTOCALL_GENDER,
            FP_GENDER,
            REPORTED_GENDER,
            GENDER_CONCORDANCE_PF,
            CLUSTER_FILE_NAME,
            P95_GREEN,
            P95_RED,
            AUTOCALL_VERSION,
            ZCALL_VERSION,
            EXTENDED_MANIFEST_VERSION,
            SCANNER_NAME,
            PIPELINE_VERSION,
        );
        self.numHets = self.numHets.wrapping_add(other.numHets);
        self.numHomVar = self.numHomVar.wrapping_add(other.numHomVar);
        merge_equal!(zcallThresholdsFile);
        self.summary.merge_detail(other)
    }
}
