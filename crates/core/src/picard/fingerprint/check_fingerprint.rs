//! Port of picard/fingerprint/CheckFingerprint.java.
#![allow(non_snake_case)]
use super::fingerprint_checker::FingerprintChecker;
use crate::helpers::{exceptions, lifecycle};
use crate::picard::util::sequence_dictionary_utils::SequenceDictionaryUtils;
use crate::picard::{
    analysis::{
        fingerprinting_detail_metrics::FingerprintingDetailMetrics,
        fingerprinting_summary_metrics::FingerprintingSummaryMetrics,
    },
    cmdline::command_line_program::{NativeResult, any_path},
    metrics::multilevel_metrics::MetricBean,
};
use ruhtsjdk::htsjdk::{
    samtools::{
        SamReader, SamReaderFactory,
        metrics::MetricsFile,
        util::{IOUtil, Log, SequenceUtil},
    },
    variant::{utils::SAMSequenceDictionaryExtractor, vcf::VCFFileReader},
};
use std::path::{Path, PathBuf};

fn log() -> Log {
    lifecycle::log("CheckFingerprint")
}

pub struct CheckFingerprint<'a> {
    pub input: &'a str,
    pub genotypes: &'a str,
    pub haplotype_map: &'a str,
    pub output: Option<&'a str>,
    pub summary_output: Option<&'a str>,
    pub detail_output: Option<&'a str>,
    pub reference_sequence: Option<&'a str>,
    pub observed_sample_alias: Option<&'a str>,
    pub expected_sample_alias: Option<String>,
    pub genotype_lod_threshold: f64,
    pub ignore_read_groups: bool,
    pub exit_code_when_expected_sample_not_found: i32,
    pub exit_code_when_no_valid_checks: i32,
    pub headers: MetricsFile<i32>,
}

impl CheckFingerprint<'_> {
    pub const FINGERPRINT_SUMMARY_FILE_SUFFIX: &'static str = ".fingerprinting_summary_metrics";
    pub const FINGERPRINT_DETAIL_FILE_SUFFIX: &'static str = ".fingerprinting_detail_metrics";

    pub fn doWork(&mut self) -> NativeResult<i32> {
        let null_file = || exceptions::illegal_argument("Cannot check readability of null file.");
        let (detail_path, summary_path) = match self.output {
            Some(prefix) => (
                PathBuf::from(format!("{prefix}{}", Self::FINGERPRINT_DETAIL_FILE_SUFFIX)),
                PathBuf::from(format!("{prefix}{}", Self::FINGERPRINT_SUMMARY_FILE_SUFFIX)),
            ),
            None => (
                PathBuf::from(self.detail_output.ok_or_else(null_file)?),
                PathBuf::from(self.summary_output.ok_or_else(null_file)?),
            ),
        };
        let input = any_path(self.input)?;
        let genotypes = any_path(self.genotypes)?;
        IOUtil::assertFileIsReadable(&input)?;
        IOUtil::assertFileIsReadable(self.haplotype_map)?;
        IOUtil::assertFileIsReadable(&genotypes)?;
        IOUtil::assertFileIsWritable(&detail_path)?;
        IOUtil::assertFileIsWritable(&summary_path)?;

        let mut checker = FingerprintChecker::from_file(Some(Path::new(self.haplotype_map)))?;
        checker.setReferenceFasta(self.reference_sequence.map(Path::new));
        let dictionary = SAMSequenceDictionaryExtractor::extractDictionary;
        SequenceUtil::assertSequenceDictionariesEqualWithPrefix(
            dictionary(&input)?.as_ref(),
            dictionary(&genotypes)?.as_ref(),
            true,
        )
        .map_err(|e| {
            let message = format!(
                "Dictionary in {} does not match dictionary in {}",
                input.display(),
                genotypes.display()
            );
            SequenceDictionaryUtils::differ(message, e)
        })?;
        SequenceUtil::assertSequenceDictionariesEqualWithPrefix(
            dictionary(&input)?.as_ref(),
            Some(
                checker
                    .getHeader()
                    .ok_or_else(|| {
                        exceptions::error("java.lang.NullPointerException", "missing map header")
                    })?
                    .borrow()
                    .getSequenceDictionary(),
            ),
            true,
        )
        .map_err(|e| {
            let message = format!(
                "Dictionary in {} does not match dictionary in {}",
                input.display(),
                self.haplotype_map
            );
            SequenceDictionaryUtils::differ(message, e)
        })?;

        let observed = Self::extractObservedSampleName(&input, self.observed_sample_alias)?;
        if self.expected_sample_alias.is_none() {
            self.expected_sample_alias = observed.clone();
        }
        let expected = self.expected_sample_alias.as_deref();
        if !Self::containsSample(&genotypes, expected)? {
            log().warnLazy(|| {
                format!(
                    "Sample {} where fingerprint was expected not found in {}",
                    expected.unwrap_or("null"),
                    genotypes.display()
                )
            });
            return Ok(self.exit_code_when_expected_sample_not_found);
        }
        let matches = if Self::fileContainsReads(&input) {
            checker.checkFingerprints(&[input], &[genotypes], expected, self.ignore_read_groups)?
        } else {
            checker.checkFingerprintsFromPaths(
                &[input],
                &[genotypes],
                observed.as_deref(),
                expected,
            )?
        };

        let mut summary = MetricsFile::<i32>::new();
        let mut details = MetricsFile::<i32>::new();
        for h in self.headers.getHeaders() {
            summary.addHeader(h.clone());
            details.addHeader(h.clone());
        }
        let mut all_zero_lod = true;
        for fpr in matches {
            let m = fpr.getMatchResults().first()?;
            let mut metrics = FingerprintingSummaryMetrics {
                READ_GROUP: fpr.getReadGroup().map(|s| s.to_string_lossy()),
                SAMPLE: self.expected_sample_alias.clone(),
                LL_EXPECTED_SAMPLE: m.getSampleLikelihood(),
                LL_RANDOM_SAMPLE: m.getPopulationLikelihood(),
                LOD_EXPECTED_SAMPLE: m.getLOD(),
                ..Default::default()
            };
            for lr in m
                .getLocusResults()
                .ok_or_else(|| {
                    exceptions::error("java.lang.NullPointerException", "missing locus results")
                })?
                .values()
            {
                let gt = lr.getExpectedGenotype().ok_or_else(|| {
                    exceptions::error(
                        "java.lang.NullPointerException",
                        "missing expected genotype",
                    )
                })?;
                let call = lr.getMostLikelyGenotype().ok_or_else(|| {
                    exceptions::error(
                        "java.lang.NullPointerException",
                        "missing observed genotype",
                    )
                })?;
                metrics.HAPLOTYPES_WITH_GENOTYPES =
                    metrics.HAPLOTYPES_WITH_GENOTYPES.wrapping_add(1);
                if lr.getLodGenotype() >= self.genotype_lod_threshold {
                    metrics.HAPLOTYPES_CONFIDENTLY_CHECKED =
                        metrics.HAPLOTYPES_CONFIDENTLY_CHECKED.wrapping_add(1);
                    if gt == call {
                        metrics.HAPLOTYPES_CONFIDENTLY_MATCHING =
                            metrics.HAPLOTYPES_CONFIDENTLY_MATCHING.wrapping_add(1);
                    }
                    if gt.isHeterozygous() && call.isHomomozygous() {
                        metrics.HET_AS_HOM = metrics.HET_AS_HOM.wrapping_add(1);
                    }
                    if gt.isHomomozygous() && call.isHeterozygous() {
                        metrics.HOM_AS_HET = metrics.HOM_AS_HET.wrapping_add(1);
                    }
                    if gt.isHomomozygous() && call.isHomomozygous() && gt != call {
                        metrics.HOM_AS_OTHER_HOM = metrics.HOM_AS_OTHER_HOM.wrapping_add(1);
                    }
                }
                let snp = lr.getSnp().ok_or_else(|| {
                    exceptions::error("java.lang.NullPointerException", "missing SNP")
                })?;
                details.addMetric(
                    FingerprintingDetailMetrics {
                        READ_GROUP: metrics.READ_GROUP.clone(),
                        SAMPLE: self.expected_sample_alias.clone(),
                        SNP: snp.getName().map(|s| s.to_string_lossy()),
                        SNP_ALLELES: Some(snp.getAlleleString()),
                        CHROM: snp.getChrom().map(|s| s.to_string_lossy()),
                        POSITION: snp.getPos(),
                        EXPECTED_GENOTYPE: Some(gt.to_string()),
                        OBSERVED_GENOTYPE: Some(call.to_string()),
                        LOD: lr.getLodGenotype(),
                        OBS_A: lr.getAllele1Count(),
                        OBS_B: lr.getAllele2Count(),
                    }
                    .to_metric_base(),
                );
            }
            summary.addMetric(metrics.to_metric_base());
            log().infoLazy(|| {
                format!(
                    "Read Group: {} / {} vs. {}: LOD = {}",
                    metrics.READ_GROUP.as_deref().unwrap_or("null"),
                    observed.as_deref().unwrap_or("null"),
                    metrics.SAMPLE.as_deref().unwrap_or("null"),
                    crate::picard::cmdline::command_line_program::native_double_text(
                        metrics.LOD_EXPECTED_SAMPLE
                    )
                )
            });
            all_zero_lod &= metrics.LOD_EXPECTED_SAMPLE == 0.;
        }
        summary
            .writeFile(&summary_path)
            .map_err(|e| exceptions::metrics_file(&summary_path, e))?;
        details
            .writeFile(&detail_path)
            .map_err(|e| exceptions::metrics_file(&detail_path, e))?;
        Ok(if all_zero_lod {
            log().error(["No non-zero results found. This is likely an error. Probable cause: EXPECTED_SAMPLE (if provided) or the sample name from INPUT (if EXPECTED_SAMPLE isn't provided)isn't a sample in GENOTYPES file."]);
            self.exit_code_when_no_valid_checks
        } else {
            0
        })
    }

    pub fn customCommandLineValidation(&self) -> NativeResult<Option<Vec<String>>> {
        let reads = Self::fileContainsReads(&any_path(self.input)?);
        let error = if !reads && self.ignore_read_groups {
            "The parameter IGNORE_READ_GROUPS can only be used with BAM/SAM/CRAM inputs."
        } else if reads && self.observed_sample_alias.is_some() {
            "The parameter OBSERVED_SAMPLE_ALIAS can only be used with a VCF input."
        } else if self.reference_sequence.is_none() && self.input.ends_with("cram") {
            "REFERENCE must be provided when using CRAM as input."
        } else {
            return Ok(None);
        };
        Ok(Some(vec![error.to_owned()]))
    }
    pub fn fileContainsReads(p: &Path) -> bool {
        crate::helpers::hts_fingerprint::has_read_suffix(p)
    }
    pub fn containsSample(p: &Path, sample: Option<&str>) -> NativeResult<bool> {
        let file = VCFFileReader::withRequirement(p, false)?;
        Ok(file
            .getFileHeader()
            .getGenotypeSamples()
            .iter()
            .any(|s| Some(s.as_str()) == sample))
    }
    pub fn extractObservedSampleName(
        p: &Path,
        alias: Option<&str>,
    ) -> NativeResult<Option<String>> {
        if Self::fileContainsReads(p) {
            let reader = SamReaderFactory::makeDefault().open(p)?;
            let mut observed = None;
            for rec in reader
                .getFileHeader()
                .ok_or_else(|| {
                    exceptions::error("java.lang.NullPointerException", "missing SAM header")
                })?
                .getReadGroups()
            {
                if observed.is_none() {
                    observed = rec.getSample().map(str::to_owned);
                } else if observed.as_deref() != rec.getSample() {
                    return Err(exceptions::error(
                        "picard.PicardException",
                        "inputPath SAM/BAM file must not contain data from multiple samples.",
                    )
                    .into());
                }
            }
            Ok(observed)
        } else {
            let file = VCFFileReader::withRequirement(p, false)?;
            let samples = file.getFileHeader().getGenotypeSamples();
            if samples.is_empty() {
                return Err(exceptions::error(
                    "picard.PicardException",
                    "inputPath VCF file must contain at least one sample.",
                )
                .into());
            }
            if samples.len() > 1 && alias.is_none() {
                return Err(exceptions::error("picard.PicardException", "inputPath VCF file contains multiple samples and yet the OBSERVED_SAMPLE_ALIAS parameter is not set.").into());
            }
            let observed = alias.unwrap_or(&samples[0]);
            if !samples.iter().any(|s| s == observed) {
                return Err(exceptions::error(
                    "picard.PicardException",
                    format!(
                        "inputPath VCF file does not contain OBSERVED_SAMPLE_ALIAS: {observed}"
                    ),
                )
                .into());
            }
            Ok(Some(observed.to_owned()))
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_validation_looks_at_the_scheme_and_the_ending_of_the_input() {
        let validate = |input: &str, edit: fn(&mut CheckFingerprint<'_>)| {
            let mut check = CheckFingerprint {
                input,
                genotypes: "g.vcf",
                haplotype_map: "h.map",
                output: Some("o"),
                summary_output: None,
                detail_output: None,
                reference_sequence: None,
                observed_sample_alias: None,
                expected_sample_alias: None,
                genotype_lod_threshold: 5.0,
                ignore_read_groups: false,
                exit_code_when_expected_sample_not_found: 1,
                exit_code_when_no_valid_checks: 1,
                headers: MetricsFile::new(),
            };
            edit(&mut check);
            match check.customCommandLineValidation() {
                Ok(errors) => errors.unwrap_or_default().concat(),
                Err(error) => error.to_string(),
            }
        };
        let other = validate("foo://bar/x.bam", |c| c.ignore_read_groups = true);
        assert_eq!(other, r#"Provider "foo" not found"#);
        assert_eq!(validate("file:///x.bam", |_| ()), "");
        let groups = validate("x.vcf", |c| c.ignore_read_groups = true);
        assert!(groups.contains("IGNORE_READ_GROUPS"), "{groups}");
        let alias = validate("x.bam", |c| c.observed_sample_alias = Some("s"));
        assert!(alias.contains("OBSERVED_SAMPLE_ALIAS"), "{alias}");
        let cram = validate("x.cram", |_| ());
        assert!(cram.starts_with("REFERENCE must be provided"), "{cram}");
        assert_eq!(
            validate("x.cram", |c| c.reference_sequence = Some("r.fa")),
            ""
        );
    }
}
