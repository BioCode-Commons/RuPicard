//! Port of `picard/analysis/BaseDistributionByCycleMetrics.java` (owner: T10).

use rupicard_boundary::value::Value;

pub(super) const CLASS: &str = "picard.analysis.BaseDistributionByCycleMetrics";
pub(super) const COLUMNS: &str = "READ_END\tCYCLE\tPCT_A\tPCT_C\tPCT_G\tPCT_T\tPCT_N";

/// Numeric fields in MetricsFile's public field order.
pub(super) struct BaseDistributionByCycleMetrics {
    pub(super) read_end: i32,
    pub(super) cycle: i32,
    pub(super) percentages: [f64; 5],
}

impl BaseDistributionByCycleMetrics {
    pub(super) fn values(self) -> impl Iterator<Item = Value> {
        [Value::Int(self.read_end), Value::Int(self.cycle)]
            .into_iter()
            .chain(self.percentages.map(Value::double))
    }
}
