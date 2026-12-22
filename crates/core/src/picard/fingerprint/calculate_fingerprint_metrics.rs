//! Port of picard/fingerprint/CalculateFingerprintMetrics.java.
#![allow(non_snake_case)]
use super::{
    crosscheck_metric::DataType,
    fingerprint::{MergeError, NativeFingerprint as Fingerprint},
    fingerprint_checker::{FingerprintChecker, TimeUnit},
    fingerprint_metrics::FingerprintMetrics,
    haplotype_probabilities_from_genotype_likelihoods::{
        HaplotypeProbabilitiesFromGenotypeLikelihoods as GL, LogInput,
    },
};
use crate::picard::{
    cmdline::command_line_program::NativeResult, metrics::multilevel_metrics::MetricBean,
    nio::picard_hts_path::ResolvedPath, util::math_util,
};
use commons_math::{
    inference::chi_square_test,
    random::{MersenneTwister, RandomGenerator},
};
use ruhtsjdk::htsjdk::{
    samtools::{metrics::MetricsFile, util::IOUtil},
    tribble::util::RunningStat,
};
use rupicard_jdk::java::io::file::path_uri;
use std::{path::Path, rc::Rc};

pub struct CalculateFingerprintMetrics<'a> {
    pub input: &'a [String],
    pub output: &'a str,
    pub haplotype_map: &'a str,
    pub calculate_by: Option<DataType>,
    pub test_input_readability: bool,
    pub headers: MetricsFile<i32>,
}
impl CalculateFingerprintMetrics<'_> {
    const RANDOM_SEED: i32 = 42;
    // Both fields are Java final primitive constants. Picard 3.5.0's
    // bytecode inlines these values even when the parser prints overrides.
    pub const GENOTYPE_LOD_THRESHOLD: f64 = 3.0;
    pub const NUMBER_OF_SAMPLING: i32 = 100;
    pub fn doWork(&self) -> NativeResult<i32> {
        let paths = IOUtil::getPaths(self.input)?;
        if self.test_input_readability {
            IOUtil::assertPathsAreReadable(&paths)?;
        }
        IOUtil::assertFileIsReadable(self.haplotype_map)?;
        IOUtil::assertFileIsWritable(self.output)?;
        let checker = FingerprintChecker::from_file(Some(Path::new(self.haplotype_map)))?;
        let mut file = MetricsFile::<i32>::new();
        for h in self.headers.getHeaders() {
            file.addHeader(h.clone());
        }
        let fp_map = checker.fingerprintFilesLegacy(&paths, 1, 1, TimeUnit::Days)?;
        let by = Fingerprint::getFingerprintIdDetailsStringFunction(self.calculate_by)?;
        let merged = Fingerprint::mergeFingerprintsBy(Some(&fp_map), Some(&by)).map_err(
            |e| -> Box<dyn std::error::Error> {
                match e {
                    MergeError::Java(e) => e.into(),
                    MergeError::Unsupported(e) => {
                        format!("Unsupported JDK operation: {e:?}").into()
                    }
                }
            },
        )?;
        let metrics = merged
            .iter()
            .map(|(_, fp)| self.getFingerprintMetrics(fp))
            .collect::<NativeResult<Vec<_>>>()?;
        for metric in metrics {
            file.addMetric(metric.to_metric_base());
        }
        file.writeFile(self.output)?;
        Ok(0)
    }
    pub fn getFingerprintMetrics(&self, fp: &Fingerprint) -> NativeResult<FingerprintMetrics> {
        let mut rng = MersenneTwister::from_i32(Self::RANDOM_SEED);
        let entries = fp.entries();
        // Arrays.stream.reduce has no identity value. In particular a signed
        // zero in the first element must not be summed with a leading +0.
        let reduce = |posterior: bool| -> NativeResult<[f64; 3]> {
            let mut sum = [0.; 3];
            for (i, (_, hp)) in entries.iter().enumerate() {
                let values = if posterior {
                    hp.getPosteriorProbabilities()?
                } else {
                    hp.getPriorProbablities()?
                };
                let array = values.borrow();
                if i == 0 {
                    sum = *array;
                } else {
                    for j in 0..3 {
                        sum[j] += array[j];
                    }
                }
            }
            Ok(sum)
        };
        let genotype = reduce(true)?;
        let expected = reduce(false)?;
        let hom_het_expect = [expected[0] + expected[2], expected[1]];
        let hom_het_counts = [genotype[0] + genotype[2], genotype[1]];
        let homs_expect = [expected[0], expected[2]];
        let homs_counts = [genotype[0], genotype[2]];
        let homs = math_util::round(homs_counts.as_slice())?;
        let hom_het = math_util::round(hom_het_counts.as_slice())?;
        let rounded = math_util::round(genotype.as_slice())?;
        let mut metrics = FingerprintMetrics::new();
        metrics.SAMPLE_ALIAS = fp.getSample().map(|x| x.to_string_lossy());
        metrics.SOURCE = Some(match fp.getSource().as_deref() {
            Some(ResolvedPath::Local(path)) => path_uri(path)?,
            Some(ResolvedPath::Gcs { bucket, path }) => rupicard_gcs_nio::path::uri(bucket, path),
            None => String::new(),
        });
        metrics.INFO = fp.getInfo().map(|x| x.to_string_lossy());
        metrics.HAPLOTYPES = entries.len() as i64;
        for (_, hp) in &entries {
            metrics.HAPLOTYPES_WITH_EVIDENCE += i64::from(hp.hasEvidence()?);
        }
        for (_, hp) in &entries {
            metrics.DEFINITE_GENOTYPES +=
                i64::from(hp.getLodMostProbableGenotype()? >= Self::GENOTYPE_LOD_THRESHOLD);
        }
        metrics.NUM_HOM_ALLELE1 = rounded[0];
        metrics.NUM_HOM_ALLELE2 = rounded[2];
        // This is deliberately the second bin, as in Picard 3.5.0.
        metrics.NUM_HOM_ANY = hom_het[1];
        metrics.NUM_HET = rounded[1];
        metrics.EXPECTED_HOM_ALLELE1 = expected[0];
        metrics.EXPECTED_HOM_ALLELE2 = expected[2];
        metrics.EXPECTED_HET = expected[1];
        metrics.CHI_SQUARED_PVALUE = chi_square_test(&expected, &rounded)?;
        metrics.LOG10_CHI_SQUARED_PVALUE = metrics.CHI_SQUARED_PVALUE.log10();
        metrics.CROSS_ENTROPY_LOD =
            math_util::kl_divergance(genotype.as_slice(), expected.as_slice())?;
        metrics.HET_CHI_SQUARED_PVALUE = chi_square_test(&hom_het_expect, &hom_het)?;
        metrics.LOG10_HET_CHI_SQUARED_PVALUE = metrics.HET_CHI_SQUARED_PVALUE.log10();
        metrics.HET_CROSS_ENTROPY_LOD =
            math_util::kl_divergance(hom_het_counts.as_slice(), hom_het_expect.as_slice())?;
        metrics.HOM_CHI_SQUARED_PVALUE = chi_square_test(&homs_expect, &homs)?;
        metrics.LOG10_HOM_CHI_SQUARED_PVALUE = metrics.HOM_CHI_SQUARED_PVALUE.log10();
        metrics.HOM_CROSS_ENTROPY_LOD =
            math_util::kl_divergance(homs_counts.as_slice(), homs_expect.as_slice())?;
        let mut trials = RunningStat::new();
        for _ in 0..Self::NUMBER_OF_SAMPLING {
            let other = Self::randomizeFingerprint(fp, &mut rng)?;
            trials.push(FingerprintChecker::calculateMatchResultsDefault(fp, &other)?.getLOD());
        }
        metrics.LOD_SELF_CHECK = FingerprintChecker::calculateMatchResultsDefault(fp, fp)?.getLOD();
        metrics.DISCRIMINATORY_POWER = metrics.LOD_SELF_CHECK - trials.mean();
        Ok(metrics)
    }

    fn randomizeFingerprint(
        fp: &Fingerprint,
        rng: &mut dyn RandomGenerator,
    ) -> NativeResult<Fingerprint> {
        let result = Fingerprint::new(None, None, None);
        for (block, hp) in fp.entries() {
            let model = Rc::new(GL::new(Some(block)));
            let snp = hp.getRepresentativeSnp()?;
            let second = hp
                .getRepresentativeSnp()?
                .ok_or("java.lang.NullPointerException: missing representative SNP")?;
            let alleles = second
                .getAlleles()?
                .into_iter()
                .map(Some)
                .collect::<Vec<_>>();
            let permuted =
                math_util::permute(hp.getLogLikelihoods()?.borrow().as_slice(), Some(rng))?;
            model.addToLogLikelihoods(
                snp.as_deref(),
                Some(&alleles),
                Some(LogInput::Values(&permuted)),
            )?;
            result.add(Some(model))?;
        }
        Ok(result)
    }
}
