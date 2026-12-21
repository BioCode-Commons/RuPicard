//! Shared Picard bean schemas and MetricsFile.readBeans support. Parse the
//! entire file before applying the caller's cast, including later rows and
//! histograms. CompareMetrics uses FileReader and retains its own histograms.
use super::hts_records::exception;
use crate::picard::picard_exception::throwable;
use ruhtsjdk::htsjdk::samtools::metrics::{
    MetricBase, MetricColumn, MetricHistogramKey, MetricSchema, MetricsFile,
};
use ruhtsjdk::htsjdk::samtools::util::{FormatType, IOUtil};
use rupicard_boundary::channel::{Channel, Fault, Transport};
use rupicard_boundary::wire::JavaString;
use rupicard_spi::runtime;
use std::io::Read;

pub(crate) fn register<K: MetricHistogramKey>(file: &mut MetricsFile<K>) {
    for &(class, fields) in SCHEMAS {
        file.registerSchema(MetricSchema::new(
            class,
            fields.iter().flat_map(|&(ty, boxed, names)| {
                names.split_ascii_whitespace().map(move |name| {
                    let col = MetricColumn::new(name, ty);
                    if boxed { col.boxed() } else { col }
                })
            }),
        ));
    }
}

fn rows<K: MetricHistogramKey>(data: &[u8]) -> Result<Vec<MetricBase>, std::io::Error> {
    let mut file = MetricsFile::<K>::new();
    register(&mut file);
    file.read(data)?;
    Ok(file.getMetrics().to_vec())
}

pub(crate) fn read_beans<T: Transport>(
    ch: &mut Channel<T>,
    path: &str,
) -> Result<Vec<MetricBase>, Fault> {
    let mut data = Vec::new();
    IOUtil::openFileForBufferedReading(path)
        .map_err(|e| Fault::Internal(format!("metrics input after preflight: {e}")))?
        .read_to_end(&mut data)
        .map_err(|e| Fault::Internal(format!("reading metrics: {e}")))?;
    parse_native_beans(&data).map_err(|e| read_error(ch, e.to_string()))
}

// Observed for casts between Picard beans in the launcher's application loader.
pub(crate) fn cast_error<T: Transport>(ch: &mut Channel<T>, name: &str, target: &str) -> Fault {
    exception(
        ch,
        "java.lang.ClassCastException",
        Some(format!(
            "class {name} cannot be cast to class {target} ({name} and {target} are in unnamed module of loader 'app')"
        )),
    )
}

pub(crate) fn read_error<T: Transport>(ch: &mut Channel<T>, msg: String) -> Fault {
    let cause = if let Some(name) = msg.strip_prefix("Could not locate class with name ") {
        if !name.contains('.') {
            let n = rupicard_boundary::value::Value::Int(name.encode_utf16().count() as i32);
            return match runtime::format(ch, "begin -1, end %d, length %d", &[n.clone(), n]) {
                Ok(text) => throwable(
                    ch,
                    "java.lang.StringIndexOutOfBoundsException",
                    Some(&text),
                    None,
                ),
                Err(e) => e,
            };
        }
        Some(exception(
            ch,
            "java.lang.ClassNotFoundException",
            Some(name.into()),
        ))
    } else if let Some((name, class)) = msg
        .strip_prefix("Error setting field ")
        .and_then(|s| s.split_once(" on class of type "))
    {
        SCHEMAS
            .iter()
            .find(|(c, _)| *c == class)
            .and_then(|(_, groups)| {
                groups
                    .iter()
                    .find(|(_, _, columns)| columns.split_ascii_whitespace().any(|n| n == name))
            })
            .and_then(|(ty, _, _)| {
                let kind = match ty {
                    Int => "int",
                    Long => "long",
                    Double => "double",
                    Float => "float",
                    Boolean => "boolean",
                    Char => "char",
                    _ => return None,
                };
                Some(exception(
                    ch,
                    "java.lang.IllegalArgumentException",
                    Some(format!(
                        "Can not set {kind} field {class}.{name} to null value"
                    )),
                ))
            })
    } else {
        None
    };
    if let Some(cause) = cause {
        return match cause {
            Fault::Thrown(t) => throwable(
                ch,
                "htsjdk.samtools.SAMException",
                Some(&JavaString::of(&msg)),
                Some(&t),
            ),
            e => e,
        };
    }
    let class = if msg.starts_with("Don't know how to convert a String to a ") {
        // HTSJDK FormatUtil.parseObject, including GcBiasMetrics.SUMMARY.
        "java.security.InvalidParameterException"
    } else if msg.starts_with("For input string:") {
        "java.lang.NumberFormatException"
    } else if msg.starts_with("Index ") {
        "java.lang.ArrayIndexOutOfBoundsException"
    } else if msg.starts_with("Consecutive header") || msg.starts_with("Header class must") {
        "java.lang.IllegalStateException"
    } else {
        "htsjdk.samtools.SAMException"
    };
    exception(ch, class, Some(msg))
}

// Generated by rust-tests/cmds/gates/Mergeable.java on the pinned jar.
pub(crate) const MERGEABLE: &[&str] = &[
    "picard.analysis.CollectQualityYieldMetrics$QualityYieldMetrics",
    "picard.analysis.CollectQualityYieldMetricsFlow$QualityYieldMetricsFlow",
    "picard.analysis.CollectQualityYieldMetricsSNVQ$QualityYieldMetrics",
    "picard.analysis.CollectRawWgsMetrics$RawWgsMetrics",
    "picard.analysis.CollectWgsMetricsWithNonZeroCoverage$WgsMetricsWithNonZeroCoverage",
    "picard.analysis.WgsMetrics",
    "picard.analysis.artifacts.ErrorSummaryMetrics",
    "picard.analysis.replicates.IndependentReplicateMetric",
    "picard.arrays.CollectArraysVariantCallingMetrics$ArraysVariantCallingDetailMetrics",
    "picard.arrays.CollectArraysVariantCallingMetrics$ArraysVariantCallingSummaryMetrics",
    "picard.sam.DuplicationMetrics",
    "picard.sam.FlowBasedDuplicationMetrics",
    "picard.sam.SamErrorMetric.BaseErrorMetric",
    "picard.sam.SamErrorMetric.ErrorMetric",
    "picard.sam.SamErrorMetric.IndelErrorMetric",
    "picard.sam.SamErrorMetric.OverlappingErrorMetric",
    "picard.vcf.CollectVariantCallingMetrics$VariantCallingDetailMetrics",
    "picard.vcf.CollectVariantCallingMetrics$VariantCallingSummaryMetrics",
    "picard.vcf.MendelianViolations.MendelianViolationMetrics",
];

// Picard 3.5.0 public fields, including inherited fields, in getFields
// order. Regenerate with rust-tests/cmds/metrics2/{MetricColumns.java,columns.py}.
type Group = (FormatType<'static>, bool, &'static str);
use FormatType::{Boolean, Char, Double, Enum, Float, Int, Iso8601Date, Long, Other};
#[rustfmt::skip]
pub(crate) const SCHEMAS: &[(&str, &[Group])] = &[
    ("picard.analysis.AlignmentSummaryMetrics", &[
        (Enum { name: "picard.analysis.AlignmentSummaryMetrics$Category", constants: &["UNPAIRED", "FIRST_OF_PAIR", "SECOND_OF_PAIR", "PAIR"] }, false, "CATEGORY"),
        (Long, false, "TOTAL_READS PF_READS"),
        (Double, false, "PCT_PF_READS"),
        (Long, false, "PF_NOISE_READS PF_READS_ALIGNED"),
        (Double, false, "PCT_PF_READS_ALIGNED"),
        (Long, false, "PF_ALIGNED_BASES PF_HQ_ALIGNED_READS PF_HQ_ALIGNED_BASES PF_HQ_ALIGNED_Q20_BASES"),
        (Double, false, "PF_HQ_MEDIAN_MISMATCHES PF_MISMATCH_RATE PF_HQ_ERROR_RATE PF_INDEL_RATE"),
        (Double, false, "MEAN_READ_LENGTH SD_READ_LENGTH MEDIAN_READ_LENGTH MAD_READ_LENGTH MIN_READ_LENGTH"),
        (Double, false, "MAX_READ_LENGTH MEAN_ALIGNED_READ_LENGTH"),
        (Long, false, "READS_ALIGNED_IN_PAIRS"),
        (Double, false, "PCT_READS_ALIGNED_IN_PAIRS"),
        (Long, false, "PF_READS_IMPROPER_PAIRS"),
        (Double, false, "PCT_PF_READS_IMPROPER_PAIRS"),
        (Long, false, "BAD_CYCLES"),
        (Double, false, "STRAND_BALANCE PCT_CHIMERAS PCT_ADAPTER PCT_SOFTCLIP PCT_HARDCLIP"),
        (Double, false, "AVG_POS_3PRIME_SOFTCLIP_LENGTH"),
        (FormatType::String, false, "SAMPLE LIBRARY READ_GROUP"),
    ]),
    ("picard.analysis.BaseDistributionByCycleMetrics", &[
        (Int, false, "READ_END CYCLE"),
        (Double, false, "PCT_A PCT_C PCT_G PCT_T PCT_N"),
    ]),
    ("picard.analysis.CollectOxoGMetrics$CpcgMetrics", &[
        (FormatType::String, false, "SAMPLE_ALIAS LIBRARY CONTEXT"),
        (Int, false, "TOTAL_SITES"),
        (Long, false, "TOTAL_BASES REF_NONOXO_BASES REF_OXO_BASES REF_TOTAL_BASES ALT_NONOXO_BASES"),
        (Long, false, "ALT_OXO_BASES"),
        (Double, false, "OXIDATION_ERROR_RATE OXIDATION_Q"),
        (Long, false, "C_REF_REF_BASES G_REF_REF_BASES C_REF_ALT_BASES G_REF_ALT_BASES"),
        (Double, false, "C_REF_OXO_ERROR_RATE C_REF_OXO_Q G_REF_OXO_ERROR_RATE G_REF_OXO_Q"),
    ]),
    ("picard.analysis.CollectQualityYieldMetrics$QualityYieldMetrics", &[
        (Long, false, "TOTAL_READS PF_READS"),
        (Int, false, "READ_LENGTH"),
        (Long, false, "TOTAL_BASES PF_BASES Q20_BASES PF_Q20_BASES Q30_BASES PF_Q30_BASES"),
        (Long, false, "Q20_EQUIVALENT_YIELD PF_Q20_EQUIVALENT_YIELD"),
    ]),
    ("picard.analysis.CollectQualityYieldMetricsFlow$QualityYieldMetricsFlow", &[
        (Long, false, "TOTAL_READS PF_READS"),
        (Int, false, "MEAN_PF_READ_NUMBER_OF_FLOWS"),
        (Long, false, "PF_FLOWS PF_Q20_FLOWS"),
        (Double, false, "PCT_PF_Q20_FLOWS"),
        (Long, false, "PF_Q30_FLOWS"),
        (Double, false, "PCT_PF_Q30_FLOWS"),
        (Long, false, "PF_Q20_EQUIVALENT_YIELD"),
    ]),
    ("picard.analysis.CollectQualityYieldMetricsSNVQ$QualityYieldMetrics", &[
        (Long, false, "TOTAL_READS PF_READS"),
        (Int, false, "READ_LENGTH"),
        (Long, false, "TOTAL_BASES PF_BASES Q20_BASES PF_Q20_BASES Q30_BASES PF_Q30_BASES Q40_BASES"),
        (Long, false, "PF_Q40_BASES"),
        (Double, false, "PCT_Q20_BASES PCT_Q30_BASES PCT_Q40_BASES PCT_PF_Q20_BASES PCT_PF_Q30_BASES"),
        (Double, false, "PCT_PF_Q40_BASES"),
        (Long, false, "TOTAL_SNVQ PF_SNVQ Q20_SNVQ PF_Q20_SNVQ Q30_SNVQ PF_Q30_SNVQ Q40_SNVQ PF_Q40_SNVQ"),
        (Double, false, "PCT_Q20_SNVQ PCT_Q30_SNVQ PCT_Q40_SNVQ PCT_PF_Q20_SNVQ PCT_PF_Q30_SNVQ"),
        (Double, false, "PCT_PF_Q40_SNVQ"),
    ]),
    ("picard.analysis.CollectRawWgsMetrics$RawWgsMetrics", &[
        (Long, false, "GENOME_TERRITORY"),
        (Double, false, "MEAN_COVERAGE SD_COVERAGE MEDIAN_COVERAGE MAD_COVERAGE PCT_EXC_ADAPTER"),
        (Double, false, "PCT_EXC_MAPQ PCT_EXC_DUPE PCT_EXC_UNPAIRED PCT_EXC_BASEQ PCT_EXC_OVERLAP"),
        (Double, false, "PCT_EXC_CAPPED PCT_EXC_TOTAL PCT_1X PCT_5X PCT_10X PCT_15X PCT_20X PCT_25X PCT_30X"),
        (Double, false, "PCT_40X PCT_50X PCT_60X PCT_70X PCT_80X PCT_90X PCT_100X FOLD_80_BASE_PENALTY"),
        (Double, false, "FOLD_90_BASE_PENALTY FOLD_95_BASE_PENALTY HET_SNP_SENSITIVITY HET_SNP_Q"),
    ]),
    ("picard.analysis.CollectWgsMetricsWithNonZeroCoverage$WgsMetricsWithNonZeroCoverage", &[
        (Enum { name: "picard.analysis.CollectWgsMetricsWithNonZeroCoverage$WgsMetricsWithNonZeroCoverage$Category", constants: &["WHOLE_GENOME", "NON_ZERO_REGIONS"] }, false, "CATEGORY"),
        (Long, false, "GENOME_TERRITORY"),
        (Double, false, "MEAN_COVERAGE SD_COVERAGE MEDIAN_COVERAGE MAD_COVERAGE PCT_EXC_ADAPTER"),
        (Double, false, "PCT_EXC_MAPQ PCT_EXC_DUPE PCT_EXC_UNPAIRED PCT_EXC_BASEQ PCT_EXC_OVERLAP"),
        (Double, false, "PCT_EXC_CAPPED PCT_EXC_TOTAL PCT_1X PCT_5X PCT_10X PCT_15X PCT_20X PCT_25X PCT_30X"),
        (Double, false, "PCT_40X PCT_50X PCT_60X PCT_70X PCT_80X PCT_90X PCT_100X FOLD_80_BASE_PENALTY"),
        (Double, false, "FOLD_90_BASE_PENALTY FOLD_95_BASE_PENALTY HET_SNP_SENSITIVITY HET_SNP_Q"),
    ]),
    ("picard.analysis.CompareMetrics$MetricComparisonDifferences", &[
        (FormatType::String, false, "KEY METRIC"),
        (Other("java.lang.Object"), false, "VALUE1 VALUE2"),
    ]),
    ("picard.analysis.FingerprintingDetailMetrics", &[
        (FormatType::String, false, "READ_GROUP SAMPLE SNP SNP_ALLELES CHROM"),
        (Int, false, "POSITION"),
        (FormatType::String, false, "EXPECTED_GENOTYPE OBSERVED_GENOTYPE"),
        (Double, false, "LOD"),
        (Int, false, "OBS_A OBS_B"),
    ]),
    ("picard.analysis.FingerprintingSummaryMetrics", &[
        (FormatType::String, false, "READ_GROUP SAMPLE"),
        (Double, false, "LL_EXPECTED_SAMPLE LL_RANDOM_SAMPLE LOD_EXPECTED_SAMPLE"),
        (Int, false, "HAPLOTYPES_WITH_GENOTYPES HAPLOTYPES_CONFIDENTLY_CHECKED"),
        (Int, false, "HAPLOTYPES_CONFIDENTLY_MATCHING HET_AS_HOM HOM_AS_HET HOM_AS_OTHER_HOM"),
    ]),
    ("picard.analysis.GcBiasDetailMetrics", &[
        (FormatType::String, false, "ACCUMULATION_LEVEL READS_USED"),
        (Int, false, "GC WINDOWS"),
        (Long, false, "READ_STARTS"),
        (Int, false, "MEAN_BASE_QUALITY"),
        (Double, false, "NORMALIZED_COVERAGE ERROR_BAR_WIDTH"),
        (FormatType::String, false, "SAMPLE LIBRARY READ_GROUP"),
    ]),
    ("picard.analysis.GcBiasSummaryMetrics", &[
        (FormatType::String, false, "ACCUMULATION_LEVEL READS_USED"),
        (Int, false, "WINDOW_SIZE"),
        (Long, false, "TOTAL_CLUSTERS ALIGNED_READS"),
        (Double, false, "AT_DROPOUT GC_DROPOUT GC_NC_0_19 GC_NC_20_39 GC_NC_40_59 GC_NC_60_79 GC_NC_80_100"),
        (FormatType::String, false, "SAMPLE LIBRARY READ_GROUP"),
    ]),
    ("picard.analysis.InsertSizeMetrics", &[
        (Double, false, "MEDIAN_INSERT_SIZE MODE_INSERT_SIZE MEDIAN_ABSOLUTE_DEVIATION"),
        (Int, false, "MIN_INSERT_SIZE MAX_INSERT_SIZE"),
        (Double, false, "MEAN_INSERT_SIZE STANDARD_DEVIATION"),
        (Long, false, "READ_PAIRS"),
        (Enum { name: "htsjdk.samtools.SamPairUtil$PairOrientation", constants: &["FR", "RF", "TANDEM"] }, false, "PAIR_ORIENTATION"),
        (Int, false, "WIDTH_OF_10_PERCENT WIDTH_OF_20_PERCENT WIDTH_OF_30_PERCENT WIDTH_OF_40_PERCENT"),
        (Int, false, "WIDTH_OF_50_PERCENT WIDTH_OF_60_PERCENT WIDTH_OF_70_PERCENT WIDTH_OF_80_PERCENT"),
        (Int, false, "WIDTH_OF_90_PERCENT WIDTH_OF_95_PERCENT WIDTH_OF_99_PERCENT"),
        (FormatType::String, false, "SAMPLE LIBRARY READ_GROUP"),
    ]),
    ("picard.analysis.JumpingLibraryMetrics", &[
        (Long, false, "JUMP_PAIRS JUMP_DUPLICATE_PAIRS"),
        (Double, false, "JUMP_DUPLICATE_PCT"),
        (Long, false, "JUMP_LIBRARY_SIZE"),
        (Double, false, "JUMP_MEAN_INSERT_SIZE JUMP_STDEV_INSERT_SIZE"),
        (Long, false, "NONJUMP_PAIRS NONJUMP_DUPLICATE_PAIRS"),
        (Double, false, "NONJUMP_DUPLICATE_PCT"),
        (Long, false, "NONJUMP_LIBRARY_SIZE"),
        (Double, false, "NONJUMP_MEAN_INSERT_SIZE NONJUMP_STDEV_INSERT_SIZE"),
        (Long, false, "CHIMERIC_PAIRS FRAGMENTS"),
        (Double, false, "PCT_JUMPS PCT_NONJUMPS PCT_CHIMERAS"),
    ]),
    ("picard.analysis.RnaSeqMetrics", &[
        (Long, false, "PF_BASES PF_ALIGNED_BASES"),
        (Long, true, "RIBOSOMAL_BASES"),
        (Long, false, "CODING_BASES UTR_BASES INTRONIC_BASES INTERGENIC_BASES IGNORED_READS"),
        (Long, false, "CORRECT_STRAND_READS INCORRECT_STRAND_READS NUM_R1_TRANSCRIPT_STRAND_READS"),
        (Long, false, "NUM_R2_TRANSCRIPT_STRAND_READS NUM_UNEXPLAINED_READS"),
        (Double, false, "PCT_R1_TRANSCRIPT_STRAND_READS PCT_R2_TRANSCRIPT_STRAND_READS"),
        (Double, true, "PCT_RIBOSOMAL_BASES"),
        (Double, false, "PCT_CODING_BASES PCT_UTR_BASES PCT_INTRONIC_BASES PCT_INTERGENIC_BASES"),
        (Double, false, "PCT_MRNA_BASES PCT_USABLE_BASES PCT_CORRECT_STRAND_READS MEDIAN_CV_COVERAGE"),
        (Double, false, "MEDIAN_5PRIME_BIAS MEDIAN_3PRIME_BIAS MEDIAN_5PRIME_TO_3PRIME_BIAS"),
        (FormatType::String, false, "SAMPLE LIBRARY READ_GROUP"),
    ]),
    ("picard.analysis.RrbsCpgDetailMetrics", &[
        (FormatType::String, false, "SEQUENCE_NAME"),
        (Int, true, "POSITION TOTAL_SITES CONVERTED_SITES"),
        (Double, true, "PCT_CONVERTED"),
        (FormatType::String, false, "SAMPLE LIBRARY READ_GROUP"),
    ]),
    ("picard.analysis.RrbsMetrics", &[
    ]),
    ("picard.analysis.RrbsSummaryMetrics", &[
        (Int, true, "READS_ALIGNED NON_CPG_BASES NON_CPG_CONVERTED_BASES"),
        (Double, true, "PCT_NON_CPG_BASES_CONVERTED"),
        (Int, true, "CPG_BASES_SEEN CPG_BASES_CONVERTED"),
        (Double, true, "PCT_CPG_BASES_CONVERTED MEAN_CPG_COVERAGE"),
        (Int, true, "MEDIAN_CPG_COVERAGE READS_WITH_NO_CPG READS_IGNORED_SHORT"),
        (Int, true, "READS_IGNORED_MISMATCHES"),
        (FormatType::String, false, "SAMPLE LIBRARY READ_GROUP"),
    ]),
    ("picard.analysis.TheoreticalSensitivityMetrics", &[
        (Double, false, "ALLELE_FRACTION THEORETICAL_SENSITIVITY"),
        (Int, false, "THEORETICAL_SENSITIVITY_Q"),
        (Double, false, "LOG_ODDS_THRESHOLD"),
        (Int, false, "SAMPLE_SIZE"),
    ]),
    ("picard.analysis.WgsMetrics", &[
        (Long, false, "GENOME_TERRITORY"),
        (Double, false, "MEAN_COVERAGE SD_COVERAGE MEDIAN_COVERAGE MAD_COVERAGE PCT_EXC_ADAPTER"),
        (Double, false, "PCT_EXC_MAPQ PCT_EXC_DUPE PCT_EXC_UNPAIRED PCT_EXC_BASEQ PCT_EXC_OVERLAP"),
        (Double, false, "PCT_EXC_CAPPED PCT_EXC_TOTAL PCT_1X PCT_5X PCT_10X PCT_15X PCT_20X PCT_25X PCT_30X"),
        (Double, false, "PCT_40X PCT_50X PCT_60X PCT_70X PCT_80X PCT_90X PCT_100X FOLD_80_BASE_PENALTY"),
        (Double, false, "FOLD_90_BASE_PENALTY FOLD_95_BASE_PENALTY HET_SNP_SENSITIVITY HET_SNP_Q"),
    ]),
    ("picard.analysis.artifacts.ErrorSummaryMetrics", &[
        (Char, false, "REF_BASE ALT_BASE"),
        (FormatType::String, false, "SUBSTITUTION"),
        (Long, false, "REF_COUNT ALT_COUNT"),
        (Double, false, "SUBSTITUTION_RATE"),
    ]),
    ("picard.analysis.artifacts.SequencingArtifactMetrics$BaitBiasDetailMetrics", &[
        (FormatType::String, false, "SAMPLE_ALIAS LIBRARY"),
        (Char, false, "REF_BASE ALT_BASE"),
        (FormatType::String, false, "CONTEXT"),
        (Long, false, "FWD_CXT_REF_BASES FWD_CXT_ALT_BASES REV_CXT_REF_BASES REV_CXT_ALT_BASES"),
        (Double, false, "FWD_ERROR_RATE REV_ERROR_RATE ERROR_RATE QSCORE"),
    ]),
    ("picard.analysis.artifacts.SequencingArtifactMetrics$BaitBiasSummaryMetrics", &[
        (FormatType::String, false, "SAMPLE_ALIAS LIBRARY"),
        (Char, false, "REF_BASE ALT_BASE"),
        (Double, false, "TOTAL_QSCORE"),
        (FormatType::String, false, "WORST_CXT"),
        (Double, false, "WORST_CXT_QSCORE"),
        (FormatType::String, false, "WORST_PRE_CXT"),
        (Double, false, "WORST_PRE_CXT_QSCORE"),
        (FormatType::String, false, "WORST_POST_CXT"),
        (Double, false, "WORST_POST_CXT_QSCORE"),
        (FormatType::String, false, "ARTIFACT_NAME"),
    ]),
    ("picard.analysis.artifacts.SequencingArtifactMetrics$PreAdapterDetailMetrics", &[
        (FormatType::String, false, "SAMPLE_ALIAS LIBRARY"),
        (Char, false, "REF_BASE ALT_BASE"),
        (FormatType::String, false, "CONTEXT"),
        (Long, false, "PRO_REF_BASES PRO_ALT_BASES CON_REF_BASES CON_ALT_BASES"),
        (Double, false, "ERROR_RATE QSCORE"),
    ]),
    ("picard.analysis.artifacts.SequencingArtifactMetrics$PreAdapterSummaryMetrics", &[
        (FormatType::String, false, "SAMPLE_ALIAS LIBRARY"),
        (Char, false, "REF_BASE ALT_BASE"),
        (Double, false, "TOTAL_QSCORE"),
        (FormatType::String, false, "WORST_CXT"),
        (Double, false, "WORST_CXT_QSCORE"),
        (FormatType::String, false, "WORST_PRE_CXT"),
        (Double, false, "WORST_PRE_CXT_QSCORE"),
        (FormatType::String, false, "WORST_POST_CXT"),
        (Double, false, "WORST_POST_CXT_QSCORE"),
        (FormatType::String, false, "ARTIFACT_NAME"),
    ]),
    ("picard.analysis.directed.HsMetrics", &[
        (FormatType::String, false, "BAIT_SET"),
        (Long, false, "BAIT_TERRITORY"),
        (Double, false, "BAIT_DESIGN_EFFICIENCY"),
        (Long, false, "ON_BAIT_BASES NEAR_BAIT_BASES OFF_BAIT_BASES"),
        (Double, false, "PCT_SELECTED_BASES PCT_OFF_BAIT ON_BAIT_VS_SELECTED MEAN_BAIT_COVERAGE"),
        (Double, false, "PCT_USABLE_BASES_ON_BAIT PCT_USABLE_BASES_ON_TARGET FOLD_ENRICHMENT"),
        (Long, true, "HS_LIBRARY_SIZE"),
        (Double, false, "HS_PENALTY_10X HS_PENALTY_20X HS_PENALTY_30X HS_PENALTY_40X HS_PENALTY_50X"),
        (Double, false, "HS_PENALTY_100X"),
        (Long, false, "TARGET_TERRITORY GENOME_SIZE TOTAL_READS PF_READS PF_BASES PF_UNIQUE_READS"),
        (Long, false, "PF_UQ_READS_ALIGNED PF_BASES_ALIGNED PF_UQ_BASES_ALIGNED ON_TARGET_BASES"),
        (Double, false, "PCT_PF_READS PCT_PF_UQ_READS PCT_PF_UQ_READS_ALIGNED MEAN_TARGET_COVERAGE"),
        (Double, false, "MEDIAN_TARGET_COVERAGE"),
        (Long, false, "MAX_TARGET_COVERAGE MIN_TARGET_COVERAGE"),
        (Double, false, "ZERO_CVG_TARGETS_PCT PCT_EXC_DUPE PCT_EXC_ADAPTER PCT_EXC_MAPQ PCT_EXC_BASEQ"),
        (Double, false, "PCT_EXC_OVERLAP PCT_EXC_OFF_TARGET FOLD_80_BASE_PENALTY PCT_TARGET_BASES_1X"),
        (Double, false, "PCT_TARGET_BASES_2X PCT_TARGET_BASES_10X PCT_TARGET_BASES_20X PCT_TARGET_BASES_30X"),
        (Double, false, "PCT_TARGET_BASES_40X PCT_TARGET_BASES_50X PCT_TARGET_BASES_100X"),
        (Double, false, "PCT_TARGET_BASES_250X PCT_TARGET_BASES_500X PCT_TARGET_BASES_1000X"),
        (Double, false, "PCT_TARGET_BASES_2500X PCT_TARGET_BASES_5000X PCT_TARGET_BASES_10000X"),
        (Double, false, "PCT_TARGET_BASES_25000X PCT_TARGET_BASES_50000X PCT_TARGET_BASES_100000X"),
        (Double, false, "AT_DROPOUT GC_DROPOUT HET_SNP_SENSITIVITY HET_SNP_Q"),
        (FormatType::String, false, "SAMPLE LIBRARY READ_GROUP"),
    ]),
    ("picard.analysis.directed.PanelMetricsBase", &[
        (Long, false, "TARGET_TERRITORY GENOME_SIZE TOTAL_READS PF_READS PF_BASES PF_UNIQUE_READS"),
        (Long, false, "PF_UQ_READS_ALIGNED PF_BASES_ALIGNED PF_UQ_BASES_ALIGNED ON_TARGET_BASES"),
        (Double, false, "PCT_PF_READS PCT_PF_UQ_READS PCT_PF_UQ_READS_ALIGNED MEAN_TARGET_COVERAGE"),
        (Double, false, "MEDIAN_TARGET_COVERAGE"),
        (Long, false, "MAX_TARGET_COVERAGE MIN_TARGET_COVERAGE"),
        (Double, false, "ZERO_CVG_TARGETS_PCT PCT_EXC_DUPE PCT_EXC_ADAPTER PCT_EXC_MAPQ PCT_EXC_BASEQ"),
        (Double, false, "PCT_EXC_OVERLAP PCT_EXC_OFF_TARGET FOLD_80_BASE_PENALTY PCT_TARGET_BASES_1X"),
        (Double, false, "PCT_TARGET_BASES_2X PCT_TARGET_BASES_10X PCT_TARGET_BASES_20X PCT_TARGET_BASES_30X"),
        (Double, false, "PCT_TARGET_BASES_40X PCT_TARGET_BASES_50X PCT_TARGET_BASES_100X"),
        (Double, false, "PCT_TARGET_BASES_250X PCT_TARGET_BASES_500X PCT_TARGET_BASES_1000X"),
        (Double, false, "PCT_TARGET_BASES_2500X PCT_TARGET_BASES_5000X PCT_TARGET_BASES_10000X"),
        (Double, false, "PCT_TARGET_BASES_25000X PCT_TARGET_BASES_50000X PCT_TARGET_BASES_100000X"),
        (Double, false, "AT_DROPOUT GC_DROPOUT HET_SNP_SENSITIVITY HET_SNP_Q"),
        (FormatType::String, false, "SAMPLE LIBRARY READ_GROUP"),
    ]),
    ("picard.analysis.directed.TargetMetrics", &[
        (FormatType::String, false, "PROBE_SET"),
        (Long, false, "PROBE_TERRITORY ON_PROBE_BASES NEAR_PROBE_BASES OFF_PROBE_BASES"),
        (Double, false, "PCT_SELECTED_BASES PCT_OFF_PROBE ON_PROBE_VS_SELECTED MEAN_PROBE_COVERAGE"),
        (Double, false, "FOLD_ENRICHMENT"),
        (Long, false, "PF_SELECTED_PAIRS PF_SELECTED_UNIQUE_PAIRS ON_TARGET_FROM_PAIR_BASES"),
        (Long, false, "TARGET_TERRITORY GENOME_SIZE TOTAL_READS PF_READS PF_BASES PF_UNIQUE_READS"),
        (Long, false, "PF_UQ_READS_ALIGNED PF_BASES_ALIGNED PF_UQ_BASES_ALIGNED ON_TARGET_BASES"),
        (Double, false, "PCT_PF_READS PCT_PF_UQ_READS PCT_PF_UQ_READS_ALIGNED MEAN_TARGET_COVERAGE"),
        (Double, false, "MEDIAN_TARGET_COVERAGE"),
        (Long, false, "MAX_TARGET_COVERAGE MIN_TARGET_COVERAGE"),
        (Double, false, "ZERO_CVG_TARGETS_PCT PCT_EXC_DUPE PCT_EXC_ADAPTER PCT_EXC_MAPQ PCT_EXC_BASEQ"),
        (Double, false, "PCT_EXC_OVERLAP PCT_EXC_OFF_TARGET FOLD_80_BASE_PENALTY PCT_TARGET_BASES_1X"),
        (Double, false, "PCT_TARGET_BASES_2X PCT_TARGET_BASES_10X PCT_TARGET_BASES_20X PCT_TARGET_BASES_30X"),
        (Double, false, "PCT_TARGET_BASES_40X PCT_TARGET_BASES_50X PCT_TARGET_BASES_100X"),
        (Double, false, "PCT_TARGET_BASES_250X PCT_TARGET_BASES_500X PCT_TARGET_BASES_1000X"),
        (Double, false, "PCT_TARGET_BASES_2500X PCT_TARGET_BASES_5000X PCT_TARGET_BASES_10000X"),
        (Double, false, "PCT_TARGET_BASES_25000X PCT_TARGET_BASES_50000X PCT_TARGET_BASES_100000X"),
        (Double, false, "AT_DROPOUT GC_DROPOUT HET_SNP_SENSITIVITY HET_SNP_Q"),
        (FormatType::String, false, "SAMPLE LIBRARY READ_GROUP"),
    ]),
    ("picard.analysis.directed.TargetMetricsBase", &[
        (Long, false, "PF_SELECTED_PAIRS PF_SELECTED_UNIQUE_PAIRS ON_TARGET_FROM_PAIR_BASES"),
        (Long, false, "TARGET_TERRITORY GENOME_SIZE TOTAL_READS PF_READS PF_BASES PF_UNIQUE_READS"),
        (Long, false, "PF_UQ_READS_ALIGNED PF_BASES_ALIGNED PF_UQ_BASES_ALIGNED ON_TARGET_BASES"),
        (Double, false, "PCT_PF_READS PCT_PF_UQ_READS PCT_PF_UQ_READS_ALIGNED MEAN_TARGET_COVERAGE"),
        (Double, false, "MEDIAN_TARGET_COVERAGE"),
        (Long, false, "MAX_TARGET_COVERAGE MIN_TARGET_COVERAGE"),
        (Double, false, "ZERO_CVG_TARGETS_PCT PCT_EXC_DUPE PCT_EXC_ADAPTER PCT_EXC_MAPQ PCT_EXC_BASEQ"),
        (Double, false, "PCT_EXC_OVERLAP PCT_EXC_OFF_TARGET FOLD_80_BASE_PENALTY PCT_TARGET_BASES_1X"),
        (Double, false, "PCT_TARGET_BASES_2X PCT_TARGET_BASES_10X PCT_TARGET_BASES_20X PCT_TARGET_BASES_30X"),
        (Double, false, "PCT_TARGET_BASES_40X PCT_TARGET_BASES_50X PCT_TARGET_BASES_100X"),
        (Double, false, "PCT_TARGET_BASES_250X PCT_TARGET_BASES_500X PCT_TARGET_BASES_1000X"),
        (Double, false, "PCT_TARGET_BASES_2500X PCT_TARGET_BASES_5000X PCT_TARGET_BASES_10000X"),
        (Double, false, "PCT_TARGET_BASES_25000X PCT_TARGET_BASES_50000X PCT_TARGET_BASES_100000X"),
        (Double, false, "AT_DROPOUT GC_DROPOUT HET_SNP_SENSITIVITY HET_SNP_Q"),
        (FormatType::String, false, "SAMPLE LIBRARY READ_GROUP"),
    ]),
    ("picard.analysis.directed.TargetedPcrMetrics", &[
        (FormatType::String, false, "CUSTOM_AMPLICON_SET"),
        (Long, false, "AMPLICON_TERRITORY ON_AMPLICON_BASES NEAR_AMPLICON_BASES OFF_AMPLICON_BASES"),
        (Double, false, "PCT_AMPLIFIED_BASES PCT_OFF_AMPLICON ON_AMPLICON_VS_SELECTED"),
        (Double, false, "MEAN_AMPLICON_COVERAGE FOLD_ENRICHMENT"),
        (Long, false, "PF_SELECTED_PAIRS PF_SELECTED_UNIQUE_PAIRS ON_TARGET_FROM_PAIR_BASES"),
        (Long, false, "TARGET_TERRITORY GENOME_SIZE TOTAL_READS PF_READS PF_BASES PF_UNIQUE_READS"),
        (Long, false, "PF_UQ_READS_ALIGNED PF_BASES_ALIGNED PF_UQ_BASES_ALIGNED ON_TARGET_BASES"),
        (Double, false, "PCT_PF_READS PCT_PF_UQ_READS PCT_PF_UQ_READS_ALIGNED MEAN_TARGET_COVERAGE"),
        (Double, false, "MEDIAN_TARGET_COVERAGE"),
        (Long, false, "MAX_TARGET_COVERAGE MIN_TARGET_COVERAGE"),
        (Double, false, "ZERO_CVG_TARGETS_PCT PCT_EXC_DUPE PCT_EXC_ADAPTER PCT_EXC_MAPQ PCT_EXC_BASEQ"),
        (Double, false, "PCT_EXC_OVERLAP PCT_EXC_OFF_TARGET FOLD_80_BASE_PENALTY PCT_TARGET_BASES_1X"),
        (Double, false, "PCT_TARGET_BASES_2X PCT_TARGET_BASES_10X PCT_TARGET_BASES_20X PCT_TARGET_BASES_30X"),
        (Double, false, "PCT_TARGET_BASES_40X PCT_TARGET_BASES_50X PCT_TARGET_BASES_100X"),
        (Double, false, "PCT_TARGET_BASES_250X PCT_TARGET_BASES_500X PCT_TARGET_BASES_1000X"),
        (Double, false, "PCT_TARGET_BASES_2500X PCT_TARGET_BASES_5000X PCT_TARGET_BASES_10000X"),
        (Double, false, "PCT_TARGET_BASES_25000X PCT_TARGET_BASES_50000X PCT_TARGET_BASES_100000X"),
        (Double, false, "AT_DROPOUT GC_DROPOUT HET_SNP_SENSITIVITY HET_SNP_Q"),
        (FormatType::String, false, "SAMPLE LIBRARY READ_GROUP"),
    ]),
    ("picard.analysis.replicates.IndependentReplicateMetric", &[
        (Int, true, "nSites nThreeAllelesSites nTotalReads nDuplicateSets nExactlyTriple"),
        (Int, true, "nExactlyDouble nReadsInBigSets nDifferentAllelesBiDups"),
        (Int, true, "nReferenceAllelesBiDups nAlternateAllelesBiDups"),
        (Int, true, "nDifferentAllelesTriDups nMismatchingAllelesBiDups"),
        (Int, true, "nReferenceAllelesTriDups nAlternateAllelesTriDups"),
        (Int, true, "nMismatchingAllelesTriDups nReferenceReads nAlternateReads"),
        (Int, true, "nMismatchingUMIsInDiffBiDups nMatchingUMIsInDiffBiDups"),
        (Int, true, "nMismatchingUMIsInSameBiDups nMatchingUMIsInSameBiDups"),
        (Int, true, "nMismatchingUMIsInCoOrientedBiDups"),
        (Int, true, "nMismatchingUMIsInContraOrientedBiDups nBadBarcodes nGoodBarcodes"),
        (Double, true, "biSiteHeterogeneityRate triSiteHeterogeneityRate biSiteHomogeneityRate"),
        (Double, true, "triSiteHomogeneityRate independentReplicationRateFromBiDups"),
        (Double, true, "independentReplicationRateFromTriDups pSameUmiInIndependentBiDup"),
        (Double, true, "pSameAlleleWhenMismatchingUmi independentReplicationRateFromUmi"),
        (Double, true, "replicationRateFromReplicateSets"),
    ]),
    ("picard.arrays.BafRegressMetrics", &[
        (FormatType::String, false, "SAMPLE"),
        (Double, false, "ESTIMATE STDERR TVAL PVAL LOG10_PVAL CALL_RATE"),
        (Int, false, "NHOM"),
    ]),
    ("picard.arrays.CollectArraysVariantCallingMetrics$ArraysControlCodesSummaryMetrics", &[
        (FormatType::String, false, "CONTROL CATEGORY"),
        (Int, false, "RED GREEN"),
    ]),
    ("picard.arrays.CollectArraysVariantCallingMetrics$ArraysVariantCallingDetailMetrics", &[
        (FormatType::String, false, "CHIP_WELL_BARCODE SAMPLE_ALIAS"),
        (Int, true, "ANALYSIS_VERSION"),
        (FormatType::String, false, "CHIP_TYPE"),
        (Boolean, true, "AUTOCALL_PF"),
        (Iso8601Date, false, "AUTOCALL_DATE IMAGING_DATE"),
        (Boolean, true, "IS_ZCALLED"),
        (Double, true, "GTC_CALL_RATE"),
        (FormatType::String, false, "AUTOCALL_GENDER FP_GENDER REPORTED_GENDER"),
        (Boolean, true, "GENDER_CONCORDANCE_PF"),
        (Double, false, "HET_PCT"),
        (FormatType::String, false, "CLUSTER_FILE_NAME"),
        (Int, true, "P95_GREEN P95_RED"),
        (FormatType::String, false, "AUTOCALL_VERSION ZCALL_VERSION EXTENDED_MANIFEST_VERSION"),
        (Double, false, "HET_HOMVAR_RATIO"),
        (FormatType::String, false, "SCANNER_NAME PIPELINE_VERSION"),
        (Long, false, "NUM_ASSAYS NUM_NON_FILTERED_ASSAYS NUM_FILTERED_ASSAYS NUM_ZEROED_OUT_ASSAYS"),
        (Long, false, "NUM_SNPS NUM_INDELS NUM_CALLS NUM_AUTOCALL_CALLS NUM_NO_CALLS NUM_IN_DB_SNP"),
        (Long, false, "NOVEL_SNPS"),
        (Float, false, "PCT_DBSNP CALL_RATE AUTOCALL_CALL_RATE"),
        (Long, false, "NUM_SINGLETONS"),
    ]),
    ("picard.arrays.CollectArraysVariantCallingMetrics$ArraysVariantCallingSummaryMetrics", &[
        (Long, false, "NUM_ASSAYS NUM_NON_FILTERED_ASSAYS NUM_FILTERED_ASSAYS NUM_ZEROED_OUT_ASSAYS"),
        (Long, false, "NUM_SNPS NUM_INDELS NUM_CALLS NUM_AUTOCALL_CALLS NUM_NO_CALLS NUM_IN_DB_SNP"),
        (Long, false, "NOVEL_SNPS"),
        (Float, false, "PCT_DBSNP CALL_RATE AUTOCALL_CALL_RATE"),
        (Long, false, "NUM_SINGLETONS"),
    ]),
    ("picard.arrays.VerifyIDIntensityContaminationMetrics", &[
        (Int, false, "ID"),
        (Double, false, "PCT_MIX LLK LLK0"),
    ]),
    ("picard.fingerprint.ClusteredCrosscheckMetric", &[
        (Int, true, "CLUSTER CLUSTER_SIZE"),
        (FormatType::String, false, "LEFT_GROUP_VALUE RIGHT_GROUP_VALUE"),
        (Enum { name: "picard.fingerprint.CrosscheckMetric$FingerprintResult", constants: &["EXPECTED_MATCH", "EXPECTED_MISMATCH", "UNEXPECTED_MATCH", "UNEXPECTED_MISMATCH", "INCONCLUSIVE"] }, false, "RESULT"),
        (Enum { name: "picard.fingerprint.CrosscheckMetric$DataType", constants: &["FILE", "SAMPLE", "LIBRARY", "READGROUP"] }, false, "DATA_TYPE"),
        (Double, true, "LOD_SCORE LOD_SCORE_TUMOR_NORMAL LOD_SCORE_NORMAL_TUMOR"),
        (FormatType::String, false, "LEFT_RUN_BARCODE"),
        (Int, true, "LEFT_LANE"),
        (FormatType::String, false, "LEFT_MOLECULAR_BARCODE_SEQUENCE LEFT_LIBRARY LEFT_SAMPLE LEFT_FILE"),
        (FormatType::String, false, "RIGHT_RUN_BARCODE"),
        (Int, true, "RIGHT_LANE"),
        (FormatType::String, false, "RIGHT_MOLECULAR_BARCODE_SEQUENCE RIGHT_LIBRARY RIGHT_SAMPLE RIGHT_FILE"),
    ]),
    ("picard.fingerprint.CrosscheckMetric", &[
        (FormatType::String, false, "LEFT_GROUP_VALUE RIGHT_GROUP_VALUE"),
        (Enum { name: "picard.fingerprint.CrosscheckMetric$FingerprintResult", constants: &["EXPECTED_MATCH", "EXPECTED_MISMATCH", "UNEXPECTED_MATCH", "UNEXPECTED_MISMATCH", "INCONCLUSIVE"] }, false, "RESULT"),
        (Enum { name: "picard.fingerprint.CrosscheckMetric$DataType", constants: &["FILE", "SAMPLE", "LIBRARY", "READGROUP"] }, false, "DATA_TYPE"),
        (Double, true, "LOD_SCORE LOD_SCORE_TUMOR_NORMAL LOD_SCORE_NORMAL_TUMOR"),
        (FormatType::String, false, "LEFT_RUN_BARCODE"),
        (Int, true, "LEFT_LANE"),
        (FormatType::String, false, "LEFT_MOLECULAR_BARCODE_SEQUENCE LEFT_LIBRARY LEFT_SAMPLE LEFT_FILE"),
        (FormatType::String, false, "RIGHT_RUN_BARCODE"),
        (Int, true, "RIGHT_LANE"),
        (FormatType::String, false, "RIGHT_MOLECULAR_BARCODE_SEQUENCE RIGHT_LIBRARY RIGHT_SAMPLE RIGHT_FILE"),
    ]),
    ("picard.fingerprint.FingerprintMetrics", &[
        (FormatType::String, false, "SAMPLE_ALIAS SOURCE INFO"),
        (Long, false, "HAPLOTYPES HAPLOTYPES_WITH_EVIDENCE DEFINITE_GENOTYPES NUM_HOM_ALLELE1"),
        (Long, false, "NUM_HOM_ALLELE2 NUM_HOM_ANY NUM_HET"),
        (Double, false, "EXPECTED_HOM_ALLELE1 EXPECTED_HOM_ALLELE2 EXPECTED_HET CHI_SQUARED_PVALUE"),
        (Double, false, "LOG10_CHI_SQUARED_PVALUE CROSS_ENTROPY_LOD HET_CHI_SQUARED_PVALUE"),
        (Double, false, "LOG10_HET_CHI_SQUARED_PVALUE HET_CROSS_ENTROPY_LOD HOM_CHI_SQUARED_PVALUE"),
        (Double, false, "LOG10_HOM_CHI_SQUARED_PVALUE HOM_CROSS_ENTROPY_LOD LOD_SELF_CHECK"),
        (Double, false, "DISCRIMINATORY_POWER"),
    ]),
    ("picard.illumina.BarcodeMetric", &[
        (FormatType::String, false, "BARCODE BARCODE_WITHOUT_DELIMITER BARCODE_NAME LIBRARY_NAME"),
        (Long, false, "READS PF_READS PERFECT_MATCHES PF_PERFECT_MATCHES ONE_MISMATCH_MATCHES"),
        (Long, false, "PF_ONE_MISMATCH_MATCHES"),
        (Double, false, "PCT_MATCHES RATIO_THIS_BARCODE_TO_BEST_BARCODE_PCT PF_PCT_MATCHES"),
        (Double, false, "PF_RATIO_THIS_BARCODE_TO_BEST_BARCODE_PCT PF_NORMALIZED_MATCHES"),
    ]),
    ("picard.illumina.IlluminaBasecallingMetrics", &[
        (FormatType::String, false, "LANE MOLECULAR_BARCODE_SEQUENCE_1 MOLECULAR_BARCODE_NAME"),
        (Long, false, "TOTAL_BASES PF_BASES TOTAL_READS PF_READS TOTAL_CLUSTERS PF_CLUSTERS"),
        (Double, false, "MEAN_CLUSTERS_PER_TILE SD_CLUSTERS_PER_TILE MEAN_PCT_PF_CLUSTERS_PER_TILE"),
        (Double, false, "SD_PCT_PF_CLUSTERS_PER_TILE MEAN_PF_CLUSTERS_PER_TILE SD_PF_CLUSTERS_PER_TILE"),
    ]),
    ("picard.illumina.IlluminaLaneMetrics", &[
        (Double, true, "CLUSTER_DENSITY"),
        (Long, true, "LANE"),
    ]),
    ("picard.illumina.IlluminaPhasingMetrics", &[
        (Long, false, "LANE"),
        (FormatType::String, false, "TYPE_NAME"),
        (Double, false, "PHASING_APPLIED PREPHASING_APPLIED"),
    ]),
    ("picard.illumina.quality.CollectHiSeqXPfFailMetrics$PFFailDetailedMetric", &[
        (Int, true, "TILE"),
        (Int, false, "X Y NUM_N NUM_Q_GT_TWO"),
        (Enum { name: "picard.illumina.quality.CollectHiSeqXPfFailMetrics$ReadClassifier$PfFailReason", constants: &["EMPTY", "POLYCLONAL", "MISALIGNED", "UNKNOWN"] }, false, "CLASSIFICATION"),
    ]),
    ("picard.illumina.quality.CollectHiSeqXPfFailMetrics$PFFailSummaryMetric", &[
        (FormatType::String, false, "TILE"),
        (Int, false, "READS PF_FAIL_READS"),
        (Double, false, "PCT_PF_FAIL_READS"),
        (Int, false, "PF_FAIL_EMPTY"),
        (Double, false, "PCT_PF_FAIL_EMPTY"),
        (Int, false, "PF_FAIL_POLYCLONAL"),
        (Double, false, "PCT_PF_FAIL_POLYCLONAL"),
        (Int, false, "PF_FAIL_MISALIGNED"),
        (Double, false, "PCT_PF_FAIL_MISALIGNED"),
        (Int, false, "PF_FAIL_UNKNOWN"),
        (Double, false, "PCT_PF_FAIL_UNKNOWN"),
    ]),
    ("picard.metrics.GcBiasMetrics", &[
        (Other("htsjdk.samtools.metrics.MetricsFile"), false, "DETAILS"),
        (Other("picard.analysis.GcBiasSummaryMetrics"), false, "SUMMARY"),
    ]),
    ("picard.metrics.MultilevelMetrics", &[
        (FormatType::String, false, "SAMPLE LIBRARY READ_GROUP"),
    ]),
    ("picard.sam.DuplicationMetrics", &[
        (FormatType::String, false, "LIBRARY"),
        (Long, false, "UNPAIRED_READS_EXAMINED READ_PAIRS_EXAMINED SECONDARY_OR_SUPPLEMENTARY_RDS"),
        (Long, false, "UNMAPPED_READS UNPAIRED_READ_DUPLICATES READ_PAIR_DUPLICATES"),
        (Long, false, "READ_PAIR_OPTICAL_DUPLICATES"),
        (Double, true, "PERCENT_DUPLICATION"),
        (Long, true, "ESTIMATED_LIBRARY_SIZE"),
    ]),
    ("picard.sam.FlowBasedDuplicationMetrics", &[
        (Long, false, "UNPAIRED_WITH_TLEN UNPAIRED_DUPS_WITHOUT_TLEN UNPAIRED_DUPS_WITH_TLEN"),
        (Double, true, "UNPAIRED_DUP_RATE_WITHOUT_TLEN UNPAIRED_DUP_RATE_WITH_TLEN"),
        (FormatType::String, false, "LIBRARY"),
        (Long, false, "UNPAIRED_READS_EXAMINED READ_PAIRS_EXAMINED SECONDARY_OR_SUPPLEMENTARY_RDS"),
        (Long, false, "UNMAPPED_READS UNPAIRED_READ_DUPLICATES READ_PAIR_DUPLICATES"),
        (Long, false, "READ_PAIR_OPTICAL_DUPLICATES"),
        (Double, true, "PERCENT_DUPLICATION"),
        (Long, true, "ESTIMATED_LIBRARY_SIZE"),
    ]),
    ("picard.sam.SamComparisonMetric", &[
        (FormatType::String, false, "LEFT_FILE RIGHT_FILE"),
        (Long, false, "MAPPINGS_MATCH MAPPINGS_DIFFER UNMAPPED_BOTH UNMAPPED_LEFT UNMAPPED_RIGHT"),
        (Long, false, "MISSING_LEFT MISSING_RIGHT DUPLICATE_MARKINGS_DIFFER"),
        (Boolean, false, "ARE_EQUAL"),
    ]),
    ("picard.sam.SamErrorMetric.BaseErrorMetric", &[
        (Long, false, "ERROR_BASES"),
        (Int, false, "Q_SCORE"),
        (FormatType::String, false, "COVARIATE"),
        (Long, false, "TOTAL_BASES"),
    ]),
    ("picard.sam.SamErrorMetric.ErrorMetric", &[
        (FormatType::String, false, "COVARIATE"),
        (Long, false, "TOTAL_BASES"),
    ]),
    ("picard.sam.SamErrorMetric.IndelErrorMetric", &[
        (Long, false, "NUM_INSERTIONS NUM_INSERTED_BASES"),
        (Int, false, "INSERTIONS_Q"),
        (Long, false, "NUM_DELETIONS NUM_DELETED_BASES"),
        (Int, false, "DELETIONS_Q"),
        (Long, false, "ERROR_BASES"),
        (Int, false, "Q_SCORE"),
        (FormatType::String, false, "COVARIATE"),
        (Long, false, "TOTAL_BASES"),
    ]),
    ("picard.sam.SamErrorMetric.OverlappingErrorMetric", &[
        (Long, false, "NUM_BASES_WITH_OVERLAPPING_READS NUM_DISAGREES_WITH_REFERENCE_ONLY"),
        (Int, false, "DISAGREES_WITH_REFERENCE_ONLY_Q"),
        (Long, false, "NUM_DISAGREES_WITH_REF_AND_MATE"),
        (Int, false, "DISAGREES_WITH_REF_AND_MATE_ONLY_Q"),
        (Long, false, "NUM_THREE_WAYS_DISAGREEMENT"),
        (Int, false, "THREE_WAYS_DISAGREEMENT_ONLY_Q"),
        (FormatType::String, false, "COVARIATE"),
        (Long, false, "TOTAL_BASES"),
    ]),
    ("picard.sam.markduplicates.UmiMetrics", &[
        (FormatType::String, false, "LIBRARY"),
        (Double, false, "MEAN_UMI_LENGTH"),
        (Long, false, "OBSERVED_UNIQUE_UMIS INFERRED_UNIQUE_UMIS OBSERVED_BASE_ERRORS"),
        (Long, false, "DUPLICATE_SETS_IGNORING_UMI DUPLICATE_SETS_WITH_UMI"),
        (Double, false, "OBSERVED_UMI_ENTROPY INFERRED_UMI_ENTROPY UMI_BASE_QUALITIES PCT_UMI_WITH_N"),
    ]),
    ("picard.vcf.CollectVariantCallingMetrics$VariantCallingDetailMetrics", &[
        (FormatType::String, false, "SAMPLE_ALIAS"),
        (Double, false, "HET_HOMVAR_RATIO PCT_GQ0_VARIANTS"),
        (Long, false, "TOTAL_GQ0_VARIANTS TOTAL_HET_DEPTH TOTAL_SNPS NUM_IN_DB_SNP NOVEL_SNPS FILTERED_SNPS"),
        (Float, false, "PCT_DBSNP"),
        (Double, false, "DBSNP_TITV NOVEL_TITV"),
        (Long, false, "TOTAL_INDELS NOVEL_INDELS FILTERED_INDELS"),
        (Float, false, "PCT_DBSNP_INDELS"),
        (Long, false, "NUM_IN_DB_SNP_INDELS"),
        (Double, false, "DBSNP_INS_DEL_RATIO NOVEL_INS_DEL_RATIO TOTAL_MULTIALLELIC_SNPS"),
        (Double, false, "NUM_IN_DB_SNP_MULTIALLELIC TOTAL_COMPLEX_INDELS NUM_IN_DB_SNP_COMPLEX_INDELS"),
        (Double, false, "SNP_REFERENCE_BIAS"),
        (Long, false, "NUM_SINGLETONS"),
    ]),
    ("picard.vcf.CollectVariantCallingMetrics$VariantCallingSummaryMetrics", &[
        (Long, false, "TOTAL_SNPS NUM_IN_DB_SNP NOVEL_SNPS FILTERED_SNPS"),
        (Float, false, "PCT_DBSNP"),
        (Double, false, "DBSNP_TITV NOVEL_TITV"),
        (Long, false, "TOTAL_INDELS NOVEL_INDELS FILTERED_INDELS"),
        (Float, false, "PCT_DBSNP_INDELS"),
        (Long, false, "NUM_IN_DB_SNP_INDELS"),
        (Double, false, "DBSNP_INS_DEL_RATIO NOVEL_INS_DEL_RATIO TOTAL_MULTIALLELIC_SNPS"),
        (Double, false, "NUM_IN_DB_SNP_MULTIALLELIC TOTAL_COMPLEX_INDELS NUM_IN_DB_SNP_COMPLEX_INDELS"),
        (Double, false, "SNP_REFERENCE_BIAS"),
        (Long, false, "NUM_SINGLETONS"),
    ]),
    ("picard.vcf.GenotypeConcordanceContingencyMetrics", &[
        (Enum { name: "htsjdk.variant.variantcontext.VariantContext$Type", constants: &["NO_VARIATION", "SNP", "MNP", "INDEL", "SYMBOLIC", "MIXED"] }, false, "VARIANT_TYPE"),
        (FormatType::String, false, "TRUTH_SAMPLE CALL_SAMPLE"),
        (Long, false, "TP_COUNT TN_COUNT FP_COUNT FN_COUNT EMPTY_COUNT"),
    ]),
    ("picard.vcf.GenotypeConcordanceDetailMetrics", &[
        (Enum { name: "htsjdk.variant.variantcontext.VariantContext$Type", constants: &["NO_VARIATION", "SNP", "MNP", "INDEL", "SYMBOLIC", "MIXED"] }, false, "VARIANT_TYPE"),
        (FormatType::String, false, "TRUTH_SAMPLE CALL_SAMPLE"),
        (Enum { name: "picard.vcf.GenotypeConcordanceStates$TruthState", constants: &["MISSING", "HOM_REF", "HET_REF_VAR1", "HET_VAR1_VAR2", "HOM_VAR1", "NO_CALL", "LOW_GQ", "LOW_DP", "VC_FILTERED", "GT_FILTERED", "IS_MIXED"] }, false, "TRUTH_STATE"),
        (Enum { name: "picard.vcf.GenotypeConcordanceStates$CallState", constants: &["MISSING", "HOM_REF", "HET_REF_VAR1", "HET_VAR1_VAR2", "HOM_VAR1", "HET_REF_VAR2", "HET_REF_VAR3", "HET_VAR1_VAR3", "HET_VAR3_VAR4", "HOM_VAR2", "HOM_VAR3", "NO_CALL", "LOW_GQ", "LOW_DP", "VC_FILTERED", "GT_FILTERED", "IS_MIXED"] }, false, "CALL_STATE"),
        (Long, false, "COUNT"),
        (FormatType::String, false, "CONTINGENCY_VALUES"),
    ]),
    ("picard.vcf.GenotypeConcordanceSummaryMetrics", &[
        (Enum { name: "htsjdk.variant.variantcontext.VariantContext$Type", constants: &["NO_VARIATION", "SNP", "MNP", "INDEL", "SYMBOLIC", "MIXED"] }, false, "VARIANT_TYPE"),
        (FormatType::String, false, "TRUTH_SAMPLE CALL_SAMPLE"),
        (Double, false, "HET_SENSITIVITY HET_PPV HET_SPECIFICITY HOMVAR_SENSITIVITY HOMVAR_PPV"),
        (Double, false, "HOMVAR_SPECIFICITY VAR_SENSITIVITY VAR_PPV VAR_SPECIFICITY GENOTYPE_CONCORDANCE"),
        (Double, false, "NON_REF_GENOTYPE_CONCORDANCE"),
    ]),
    ("picard.vcf.MendelianViolations.MendelianViolationMetrics", &[
        (FormatType::String, false, "FAMILY_ID MOTHER FATHER OFFSPRING"),
        (Enum { name: "picard.pedigree.Sex", constants: &["Male", "Female", "Unknown", "NotReported"] }, false, "OFFSPRING_SEX"),
        (Long, false, "NUM_VARIANT_SITES NUM_DIPLOID_DENOVO NUM_HOMVAR_HOMVAR_HET NUM_HOMREF_HOMVAR_HOM"),
        (Long, false, "NUM_HOM_HET_HOM NUM_HAPLOID_DENOVO NUM_HAPLOID_OTHER NUM_OTHER"),
        (Long, false, "TOTAL_MENDELIAN_VIOLATIONS"),
    ]),
];

pub(crate) fn read_native_beans(path: &str) -> std::io::Result<Vec<MetricBase>> {
    let mut data = Vec::new();
    IOUtil::openFileForBufferedReading(path)
        .map_err(std::io::Error::other)?
        .read_to_end(&mut data)?;
    parse_native_beans(&data)
}
fn parse_native_beans(data: &[u8]) -> std::io::Result<Vec<MetricBase>> {
    let text = String::from_utf8_lossy(data);
    let key = text
        .split(['\n', '\r'])
        .find_map(|l| l.trim().strip_prefix("## HISTOGRAM\t"))
        .map(str::trim);
    match key {
        Some("java.lang.Double") => rows::<f64>(data),
        Some("java.lang.Float") => rows::<f32>(data),
        Some("java.lang.Long") => rows::<i64>(data),
        Some("java.lang.Short") => rows::<i16>(data),
        Some("java.lang.String") => rows::<String>(data),
        Some("java.lang.Character") => rows::<char>(data),
        Some("java.lang.Boolean") => rows::<bool>(data),
        _ => rows::<i32>(data),
    }
}
