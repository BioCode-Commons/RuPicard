//! Port of `picard/analysis/InsertSizeMetrics.java` (owner: T10).

pub(super) const COLUMNS: &str = concat!(
    "MEDIAN_INSERT_SIZE\tMODE_INSERT_SIZE\tMEDIAN_ABSOLUTE_DEVIATION\tMIN_INSERT_SIZE",
    "\tMAX_INSERT_SIZE\tMEAN_INSERT_SIZE\tSTANDARD_DEVIATION\tREAD_PAIRS",
    "\tPAIR_ORIENTATION\tWIDTH_OF_10_PERCENT\tWIDTH_OF_20_PERCENT\tWIDTH_OF_30_PERCENT",
    "\tWIDTH_OF_40_PERCENT\tWIDTH_OF_50_PERCENT\tWIDTH_OF_60_PERCENT\tWIDTH_OF_70_PERCENT",
    "\tWIDTH_OF_80_PERCENT\tWIDTH_OF_90_PERCENT\tWIDTH_OF_95_PERCENT\tWIDTH_OF_99_PERCENT",
    "\tSAMPLE\tLIBRARY\tREAD_GROUP",
);

use crate::picard::metrics::multilevel_metrics::{MetricBean, MultilevelMetrics, metric_fields};

pub use ruhtsjdk::htsjdk::samtools::PairOrientation;

use crate::picard::metrics::multilevel_metrics::MetricCell;
use ruhtsjdk::htsjdk::samtools::util::{FormatType, FormatValue};

impl MetricCell for PairOrientation {
    const KIND: FormatType<'static> = FormatType::Enum {
        name: "htsjdk.samtools.SamPairUtil.PairOrientation",
        constants: &["FR", "RF", "TANDEM"],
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
pub struct InsertSizeMetrics {
    pub MEDIAN_INSERT_SIZE: f64,
    pub MODE_INSERT_SIZE: f64,
    pub MEDIAN_ABSOLUTE_DEVIATION: f64,
    pub MIN_INSERT_SIZE: i32,
    pub MAX_INSERT_SIZE: i32,
    pub MEAN_INSERT_SIZE: f64,
    pub STANDARD_DEVIATION: f64,
    pub READ_PAIRS: i64,
    pub PAIR_ORIENTATION: Option<PairOrientation>,
    pub WIDTH_OF_10_PERCENT: i32,
    pub WIDTH_OF_20_PERCENT: i32,
    pub WIDTH_OF_30_PERCENT: i32,
    pub WIDTH_OF_40_PERCENT: i32,
    pub WIDTH_OF_50_PERCENT: i32,
    pub WIDTH_OF_60_PERCENT: i32,
    pub WIDTH_OF_70_PERCENT: i32,
    pub WIDTH_OF_80_PERCENT: i32,
    pub WIDTH_OF_90_PERCENT: i32,
    pub WIDTH_OF_95_PERCENT: i32,
    pub WIDTH_OF_99_PERCENT: i32,
    pub multilevel: MultilevelMetrics,
}

impl InsertSizeMetrics {
    pub fn new() -> Self {
        Self::default()
    }
}

impl std::ops::Deref for InsertSizeMetrics {
    type Target = MultilevelMetrics;
    fn deref(&self) -> &Self::Target {
        &self.multilevel
    }
}
impl std::ops::DerefMut for InsertSizeMetrics {
    fn deref_mut(&mut self) -> &mut Self::Target {
        &mut self.multilevel
    }
}

impl MetricBean for InsertSizeMetrics {
    const CLASS: &'static str = "picard.analysis.InsertSizeMetrics";
    metric_fields!(
        MEDIAN_INSERT_SIZE,
        MODE_INSERT_SIZE,
        MEDIAN_ABSOLUTE_DEVIATION,
        MIN_INSERT_SIZE,
        MAX_INSERT_SIZE,
        MEAN_INSERT_SIZE,
        STANDARD_DEVIATION,
        READ_PAIRS,
        PAIR_ORIENTATION,
        WIDTH_OF_10_PERCENT,
        WIDTH_OF_20_PERCENT,
        WIDTH_OF_30_PERCENT,
        WIDTH_OF_40_PERCENT,
        WIDTH_OF_50_PERCENT,
        WIDTH_OF_60_PERCENT,
        WIDTH_OF_70_PERCENT,
        WIDTH_OF_80_PERCENT,
        WIDTH_OF_90_PERCENT,
        WIDTH_OF_95_PERCENT,
        WIDTH_OF_99_PERCENT,
        SAMPLE,
        LIBRARY,
        READ_GROUP,
    );
}
