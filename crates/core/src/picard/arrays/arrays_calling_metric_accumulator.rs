//! Port of picard.arrays.ArraysCallingMetricAccumulator.
#![allow(non_snake_case)]

use super::{
    collect_arrays_variant_calling_metrics::{
        ArraysVariantCallingDetailMetrics as Detail, ArraysVariantCallingSummaryMetrics as Summary,
    },
    illumina::infinium_vcf_fields::InfiniumVcfFields as Fields,
};
use crate::helpers::{
    exceptions,
    progress::{SharedProgress, progress_logger},
};
use crate::picard::{
    cmdline::command_line_program::NativeResult,
    pedigree::sex::Sex,
    util::db_snp_bit_set_util::DbSnpBitSets,
    vcf::{
        accumulate_variant_calling_metrics::SampleMap,
        calling_metric_accumulator::{CallingMetricAccumulator, SampleOrder},
        processor::variant_processor::Accumulator,
    },
};
use ruhtsjdk::htsjdk::variant::{
    variantcontext::{Genotype, VariantAttribute, VariantContext},
    vcf::{VCFConstants, VCFHeader},
};
use rupicard_jdk::java::lang::throwable::JavaException;
use std::sync::{Arc, LazyLock};

static PROGRESS: LazyLock<SharedProgress> = LazyLock::new(|| {
    SharedProgress::new(progress_logger(
        "ArraysCallingMetricAccumulator",
        10_000,
        "Processed",
        "records",
    ))
});

pub struct ArraysCallingMetricAccumulator {
    dbsnp: Arc<DbSnpBitSets>,
    summary_metric: Summary,
    sample_metrics: SampleMap<Detail>,
    template: Detail,
    sample_order: SampleOrder,
}

impl ArraysCallingMetricAccumulator {
    pub fn new(dbsnp: Arc<DbSnpBitSets>) -> Self {
        Self {
            dbsnp,
            summary_metric: Summary::default(),
            sample_metrics: SampleMap::new(),
            template: Detail::default(),
            sample_order: SampleOrder::default(),
        }
    }

    pub fn setup(&mut self, header: &VCFHeader) -> NativeResult<()> {
        let text = |key| Fields::getValueFromVcfOtherHeaderLine(header, key);
        let optional = |key| Fields::getOptionalValueFromVcfOtherHeaderLine(header, key);
        let integer = |key| Fields::getIntegerFromVcfOtherHeaderLine(header, key);
        // The DefaultingMap factory reads the header fields at insertion time.
        let template = &mut self.template;
        template.SAMPLE_ALIAS = Some(text(Fields::SAMPLE_ALIAS)?);
        template.PIPELINE_VERSION = optional(Fields::PIPELINE_VERSION);
        template.ANALYSIS_VERSION = Fields::getOptionalIntegerFromVcfOtherHeaderLine(
            header,
            Fields::ANALYSIS_VERSION_NUMBER,
        )?;
        template.CHIP_TYPE = Some(text(Fields::ARRAY_TYPE)?);
        template.REPORTED_GENDER = Some(Self::getOptionalGenderStringFromVcfOtherHeaderLine(
            header,
            Fields::EXPECTED_GENDER,
        )?);
        template.FP_GENDER = Some(Self::getOptionalGenderStringFromVcfOtherHeaderLine(
            header,
            Fields::FINGERPRINT_GENDER,
        )?);
        template.GTC_CALL_RATE =
            Fields::getOptionalDoubleFromVcfOtherHeaderLine(header, Fields::GTC_CALL_RATE)?;
        let sex = text(Fields::AUTOCALL_GENDER)?;
        template.AUTOCALL_GENDER = Some(Sex::fromString(sex.as_str())?.toSymbol().to_owned());
        template.AUTOCALL_VERSION = Some(text(Fields::AUTOCALL_VERSION)?);
        template.AUTOCALL_DATE = Some(Fields::getDateFromVcfOtherHeaderLine(
            header,
            Fields::AUTOCALL_DATE,
            "MM/dd/yyyy HH:mm",
        )?);
        template.IMAGING_DATE = Some(Fields::getDateFromVcfOtherHeaderLine(
            header,
            Fields::IMAGING_DATE,
            "MM/dd/yyyy hh:mm:ss a",
        )?);
        template.EXTENDED_MANIFEST_VERSION =
            Some(text(Fields::EXTENDED_ILLUMINA_MANIFEST_VERSION)?);
        template.ZCALL_VERSION = optional(Fields::ZCALL_VERSION);
        template.zcallThresholdsFile = optional(Fields::ZCALL_THRESHOLDS);
        template.CLUSTER_FILE_NAME = Some(text(Fields::CLUSTER_FILE)?);
        template.P95_GREEN = Some(integer(Fields::P_95_GREEN)?);
        template.P95_RED = Some(integer(Fields::P_95_RED)?);
        template.SCANNER_NAME = Some(text(Fields::SCANNER_NAME)?);
        for name in header.getGenotypeSamples() {
            self.sample_metrics.get_or_insert_str(name, || Detail {
                CHIP_WELL_BARCODE: Some(name.to_owned()),
                ..template.clone()
            });
        }
        Ok(())
    }

    fn getOptionalGenderStringFromVcfOtherHeaderLine(
        header: &VCFHeader,
        key: &str,
    ) -> NativeResult<String> {
        let sex = match Fields::getOptionalValueFromVcfOtherHeaderLine(header, key) {
            Some(value) => Sex::fromString(value.as_str())?,
            None => Sex::NotReported,
        };
        Ok(sex.toSymbol().to_owned())
    }

    fn updateDetailMetric(
        dbsnp: &DbSnpBitSets,
        metric: &mut Detail,
        genotype: &Genotype,
        vc: &VariantContext,
        has_singleton_sample: bool,
    ) -> NativeResult<()> {
        metric.NUM_ASSAYS = metric.NUM_ASSAYS.wrapping_add(1);
        let filters = vc.getCommonInfo().getFilters();
        if !vc.isFiltered() || filters.contains(Fields::DUPE) {
            metric.NUM_NON_FILTERED_ASSAYS = metric.NUM_NON_FILTERED_ASSAYS.wrapping_add(1);
            if genotype.isCalled() {
                metric.NUM_CALLS = metric.NUM_CALLS.wrapping_add(1);
                let autocall = match genotype.getExtendedAttribute(Fields::GTA) {
                    None => genotype.getGenotypeString(),
                    Some(VariantAttribute::String(value)) => value,
                    Some(VariantAttribute::Missing) => ".".to_owned(),
                    Some(VariantAttribute::Null) => {
                        return Err(exceptions::error(
                            "java.lang.NullPointerException",
                            "Cannot invoke \"String.equals(Object)\" because \"gtA\" is null",
                        )
                        .into());
                    }
                    Some(value) => return Err(invalid_genotype_type(&value).into()),
                };
                if autocall != VCFConstants::EMPTY_GENOTYPE {
                    metric.NUM_AUTOCALL_CALLS = metric.NUM_AUTOCALL_CALLS.wrapping_add(1);
                }
            } else {
                metric.NUM_NO_CALLS = metric.NUM_NO_CALLS.wrapping_add(1);
            }
            // The original counts every SNP, including multiallelic SNPs
            // and those with no genotype call for this sample.
            if vc.isSNP() {
                let known = dbsnp
                    .snps
                    .isDbSnpSite(Some(vc.getContig()), vc.getStart())?;
                metric.NUM_SNPS = metric.NUM_SNPS.wrapping_add(1);
                if known {
                    metric.NUM_IN_DB_SNP = metric.NUM_IN_DB_SNP.wrapping_add(1);
                }
            } else if vc.isIndel() {
                metric.NUM_INDELS = metric.NUM_INDELS.wrapping_add(1);
            }
            if has_singleton_sample {
                metric.NUM_SINGLETONS = metric.NUM_SINGLETONS.wrapping_add(1);
            }
            if genotype.isHet() {
                metric.numHets = metric.numHets.wrapping_add(1);
            } else if genotype.isHomVar() {
                metric.numHomVar = metric.numHomVar.wrapping_add(1);
            }
        } else {
            metric.NUM_FILTERED_ASSAYS = metric.NUM_FILTERED_ASSAYS.wrapping_add(1);
            if filters.contains(Fields::ZEROED_OUT_ASSAY) {
                metric.NUM_ZEROED_OUT_ASSAYS = metric.NUM_ZEROED_OUT_ASSAYS.wrapping_add(1);
            }
        }
        Ok(())
    }
}

fn invalid_genotype_type(value: &VariantAttribute) -> JavaException {
    use VariantAttribute::*;
    let name = match value {
        Integer(_) => "java.lang.Integer",
        Long(_) => "java.lang.Long",
        Float(_) => "java.lang.Float",
        Double(_) => "java.lang.Double",
        Boolean(_) => "java.lang.Boolean",
        Character(_) => "java.lang.Character",
        Allele(_) => "htsjdk.variant.variantcontext.SimpleAllele",
        Likelihoods(_) => "htsjdk.variant.variantcontext.GenotypeLikelihoods",
        List(_) | Alleles(_) => "java.util.ArrayList",
        Integers(_) => "[I",
        Doubles(_) => "[D",
        Null | Missing | String(_) => unreachable!("string-compatible value"),
    };
    let message = format!("class {name} cannot be cast to class java.lang.String");
    exceptions::error("java.lang.ClassCastException", message)
}

impl Accumulator<ArraysCallingResult> for ArraysCallingMetricAccumulator {
    fn accumulate(&mut self, vc: VariantContext) -> NativeResult<()> {
        PROGRESS.recordPosition(Some(vc.getContig()), vc.getStart());
        let singleton = CallingMetricAccumulator::getSingletonSample(&vc)?;
        let genotypes = vc.getGenotypes().iterator()?.as_slice();
        for &i in self.sample_order.indices(genotypes) {
            let genotype = &genotypes[i];
            let Some(name) = genotype.getSampleName() else {
                self.sample_metrics
                    .get_or_insert(None, || self.template.clone());
                return Err(exceptions::error(
                    "java.lang.NullPointerException",
                    "Cannot invoke \"String.equals(Object)\" because \"sampleName\" is null",
                )
                .into());
            };
            let metric = self.sample_metrics.get_or_insert_str(name, || Detail {
                CHIP_WELL_BARCODE: Some(name.to_owned()),
                ..self.template.clone()
            });
            Self::updateDetailMetric(&self.dbsnp, metric, genotype, &vc, Some(name) == singleton)?;
        }
        Ok(())
    }

    fn result(&mut self) -> NativeResult<ArraysCallingResult> {
        // Values remain raw until Result.merge has folded every worker's rows.
        Ok(ArraysCallingResult::new(
            self.summary_metric.clone(),
            self.sample_metrics.values().cloned().collect(),
        ))
    }
}

#[derive(Clone, Debug)]
pub struct ArraysCallingResult {
    pub summary: Summary,
    pub details: Vec<Detail>,
}

impl ArraysCallingResult {
    pub fn new(summary: Summary, details: Vec<Detail>) -> Self {
        Self { summary, details }
    }

    pub fn merge(results: Vec<Self>, threshold: f64) -> NativeResult<Self> {
        let mut grouped = SampleMap::<Vec<Detail>>::new();
        for detail in results.into_iter().flat_map(|result| result.details) {
            let barcode = detail.CHIP_WELL_BARCODE.clone().ok_or_else(|| {
                exceptions::error(
                    "java.lang.NullPointerException",
                    "element cannot be mapped to a null key",
                )
            })?;
            grouped
                .compute_if_absent(Some(barcode), Vec::new)
                .push(detail);
        }
        let mut details = Vec::new();
        let mut summary = Summary::default();
        for group in grouped.into_values() {
            let mut collapsed = Detail::default();
            Summary::foldInto(&mut collapsed, &group)?;
            Summary::foldInto(&mut summary, &group)?;
            collapsed.calculateDerivedFields(threshold)?;
            details.push(collapsed);
        }
        summary.calculateDerivedFields();
        Ok(Self::new(summary, details))
    }
}
