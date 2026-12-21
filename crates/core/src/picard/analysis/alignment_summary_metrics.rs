//! Port of `picard/analysis/AlignmentSummaryMetrics.java` (owner: T11).

pub(super) const COLUMNS: &str = concat!(
    "CATEGORY\tTOTAL_READS\tPF_READS\tPCT_PF_READS",
    "\tPF_NOISE_READS\tPF_READS_ALIGNED\tPCT_PF_READS_ALIGNED\tPF_ALIGNED_BASES",
    "\tPF_HQ_ALIGNED_READS\tPF_HQ_ALIGNED_BASES\tPF_HQ_ALIGNED_Q20_BASES\tPF_HQ_MEDIAN_MISMATCHES",
    "\tPF_MISMATCH_RATE\tPF_HQ_ERROR_RATE\tPF_INDEL_RATE\tMEAN_READ_LENGTH",
    "\tSD_READ_LENGTH\tMEDIAN_READ_LENGTH\tMAD_READ_LENGTH\tMIN_READ_LENGTH",
    "\tMAX_READ_LENGTH\tMEAN_ALIGNED_READ_LENGTH\tREADS_ALIGNED_IN_PAIRS\tPCT_READS_ALIGNED_IN_PAIRS",
    "\tPF_READS_IMPROPER_PAIRS\tPCT_PF_READS_IMPROPER_PAIRS\tBAD_CYCLES\tSTRAND_BALANCE",
    "\tPCT_CHIMERAS\tPCT_ADAPTER\tPCT_SOFTCLIP\tPCT_HARDCLIP",
    "\tAVG_POS_3PRIME_SOFTCLIP_LENGTH\tSAMPLE\tLIBRARY\tREAD_GROUP",
);

use crate::picard::metrics::multilevel_metrics::{MetricBean, MultilevelMetrics, metric_fields};

use rupicard_jdk::java::lang::throwable::{JResult, JavaException};

#[allow(non_camel_case_types, clippy::upper_case_acronyms)]
#[derive(Clone, Copy, Debug, Eq, PartialEq, Ord, PartialOrd, Hash)]
pub enum Category {
    UNPAIRED,
    FIRST_OF_PAIR,
    SECOND_OF_PAIR,
    PAIR,
}

#[allow(non_snake_case)]
impl Category {
    pub const fn values() -> &'static [Self] {
        &[
            Self::UNPAIRED,
            Self::FIRST_OF_PAIR,
            Self::SECOND_OF_PAIR,
            Self::PAIR,
        ]
    }
    pub const fn name(self) -> &'static str {
        match self {
            Self::UNPAIRED => "UNPAIRED",
            Self::FIRST_OF_PAIR => "FIRST_OF_PAIR",
            Self::SECOND_OF_PAIR => "SECOND_OF_PAIR",
            Self::PAIR => "PAIR",
        }
    }
    pub const fn ordinal(self) -> i32 {
        self as i32
    }
    pub fn valueOf(name: &str) -> JResult<Self> {
        Self::values()
            .iter()
            .copied()
            .find(|v| v.name() == name)
            .ok_or_else(|| JavaException {
                class: "java.lang.IllegalArgumentException",
                message: Some(
                    format!(
                        "No enum constant picard.analysis.AlignmentSummaryMetrics.Category.{name}"
                    )
                    .into(),
                ),
            })
    }
    pub fn value_of_nullable(name: Option<&str>) -> JResult<Self> {
        Self::valueOf(name.ok_or_else(|| JavaException {
            class: "java.lang.NullPointerException",
            message: Some("Name is null".into()),
        })?)
    }
}

impl std::fmt::Display for Category {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(self.name())
    }
}

use crate::picard::metrics::multilevel_metrics::MetricCell;
use ruhtsjdk::htsjdk::samtools::util::{FormatType, FormatValue};

impl MetricCell for Category {
    const KIND: FormatType<'static> = FormatType::Enum {
        name: "picard.analysis.AlignmentSummaryMetrics.Category",
        constants: &["UNPAIRED", "FIRST_OF_PAIR", "SECOND_OF_PAIR", "PAIR"],
    };
    fn encode_cell(&self) -> FormatValue {
        FormatValue::Enum(self.name().into())
    }
    fn decode_cell(value: &FormatValue) -> Option<Self> {
        if let FormatValue::Enum(s) = value {
            Self::valueOf(s).ok()
        } else {
            None
        }
    }
}

#[allow(non_snake_case)]
#[derive(Clone, Debug, Default)]
pub struct AlignmentSummaryMetrics {
    pub CATEGORY: Option<Category>,
    pub TOTAL_READS: i64,
    pub PF_READS: i64,
    pub PCT_PF_READS: f64,
    pub PF_NOISE_READS: i64,
    pub PF_READS_ALIGNED: i64,
    pub PCT_PF_READS_ALIGNED: f64,
    pub PF_ALIGNED_BASES: i64,
    pub PF_HQ_ALIGNED_READS: i64,
    pub PF_HQ_ALIGNED_BASES: i64,
    pub PF_HQ_ALIGNED_Q20_BASES: i64,
    pub PF_HQ_MEDIAN_MISMATCHES: f64,
    pub PF_MISMATCH_RATE: f64,
    pub PF_HQ_ERROR_RATE: f64,
    pub PF_INDEL_RATE: f64,
    pub MEAN_READ_LENGTH: f64,
    pub SD_READ_LENGTH: f64,
    pub MEDIAN_READ_LENGTH: f64,
    pub MAD_READ_LENGTH: f64,
    pub MIN_READ_LENGTH: f64,
    pub MAX_READ_LENGTH: f64,
    pub MEAN_ALIGNED_READ_LENGTH: f64,
    pub READS_ALIGNED_IN_PAIRS: i64,
    pub PCT_READS_ALIGNED_IN_PAIRS: f64,
    pub PF_READS_IMPROPER_PAIRS: i64,
    pub PCT_PF_READS_IMPROPER_PAIRS: f64,
    pub BAD_CYCLES: i64,
    pub STRAND_BALANCE: f64,
    pub PCT_CHIMERAS: f64,
    pub PCT_ADAPTER: f64,
    pub PCT_SOFTCLIP: f64,
    pub PCT_HARDCLIP: f64,
    pub AVG_POS_3PRIME_SOFTCLIP_LENGTH: f64,
    pub multilevel: MultilevelMetrics,
}

impl AlignmentSummaryMetrics {
    pub fn new() -> Self {
        Self::default()
    }
}

impl std::ops::Deref for AlignmentSummaryMetrics {
    type Target = MultilevelMetrics;
    fn deref(&self) -> &Self::Target {
        &self.multilevel
    }
}
impl std::ops::DerefMut for AlignmentSummaryMetrics {
    fn deref_mut(&mut self) -> &mut Self::Target {
        &mut self.multilevel
    }
}

impl MetricBean for AlignmentSummaryMetrics {
    const CLASS: &'static str = "picard.analysis.AlignmentSummaryMetrics";
    metric_fields!(
        CATEGORY,
        TOTAL_READS,
        PF_READS,
        PCT_PF_READS,
        PF_NOISE_READS,
        PF_READS_ALIGNED,
        PCT_PF_READS_ALIGNED,
        PF_ALIGNED_BASES,
        PF_HQ_ALIGNED_READS,
        PF_HQ_ALIGNED_BASES,
        PF_HQ_ALIGNED_Q20_BASES,
        PF_HQ_MEDIAN_MISMATCHES,
        PF_MISMATCH_RATE,
        PF_HQ_ERROR_RATE,
        PF_INDEL_RATE,
        MEAN_READ_LENGTH,
        SD_READ_LENGTH,
        MEDIAN_READ_LENGTH,
        MAD_READ_LENGTH,
        MIN_READ_LENGTH,
        MAX_READ_LENGTH,
        MEAN_ALIGNED_READ_LENGTH,
        READS_ALIGNED_IN_PAIRS,
        PCT_READS_ALIGNED_IN_PAIRS,
        PF_READS_IMPROPER_PAIRS,
        PCT_PF_READS_IMPROPER_PAIRS,
        BAD_CYCLES,
        STRAND_BALANCE,
        PCT_CHIMERAS,
        PCT_ADAPTER,
        PCT_SOFTCLIP,
        PCT_HARDCLIP,
        AVG_POS_3PRIME_SOFTCLIP_LENGTH,
        SAMPLE,
        LIBRARY,
        READ_GROUP,
    );
}
