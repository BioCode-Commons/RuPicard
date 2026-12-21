//! Port of `picard/analysis/artifacts/ErrorSummaryMetrics.java` (owner: T13).

use crate::picard::analysis::mergeable_metric_base::{
    MergeClass, MergeField, MergeRule, MergeSource, MergeValue, MergeableMetricBase,
};
use crate::picard::metrics::multilevel_metrics::{MetricBean, metric_fields};
use rupicard_jdk::java::lang::throwable::JResult;

#[allow(non_snake_case)]
#[derive(Clone, Debug, Default)]
pub struct ErrorSummaryMetrics {
    pub REF_BASE: char,
    pub ALT_BASE: char,
    pub SUBSTITUTION: Option<String>,
    pub REF_COUNT: i64,
    pub ALT_COUNT: i64,
    pub SUBSTITUTION_RATE: f64,
}

impl MetricBean for ErrorSummaryMetrics {
    const CLASS: &'static str = "picard.analysis.artifacts.ErrorSummaryMetrics";
    metric_fields!(
        REF_BASE,
        ALT_BASE,
        SUBSTITUTION,
        REF_COUNT,
        ALT_COUNT,
        SUBSTITUTION_RATE
    );
}

#[allow(non_snake_case)]
impl ErrorSummaryMetrics {
    pub fn new() -> Self {
        Self::default()
    }

    fn source(other: Option<&Self>) -> MergeSource<'_> {
        other.map_or(MergeSource::Null, |m| MergeSource::Other(m))
    }
    pub fn canMerge(&self, other: Option<&Self>) -> bool {
        MergeableMetricBase::canMerge(self, Self::source(other))
    }
    pub fn mergeIfCan(&mut self, other: Option<&Self>) -> JResult<bool> {
        MergeableMetricBase::mergeIfCan(self, Self::source(other))
    }
    pub fn merge(&mut self, other: Option<&Self>) -> JResult<&mut Self> {
        MergeableMetricBase::merge(self, Self::source(other))
    }
    pub fn merge_collection(&mut self, many: Option<&[Option<&Self>]>) -> JResult<&mut Self> {
        let sources = many.map(|rows| rows.iter().copied().map(Self::source).collect::<Vec<_>>());
        MergeableMetricBase::merge_collection(self, sources.as_deref())
    }
}

impl MergeableMetricBase for ErrorSummaryMetrics {
    fn merge_class(&self) -> &'static MergeClass {
        static CLASS: MergeClass = MergeClass {
            binary_name: <ErrorSummaryMetrics as MetricBean>::CLASS,
            fields: &[
                MergeField::new("REF_BASE", "char", MergeRule::AssertEquals),
                MergeField::new("ALT_BASE", "char", MergeRule::AssertEquals),
                MergeField::new("SUBSTITUTION", "java.lang.String", MergeRule::AssertEquals),
                MergeField::new("REF_COUNT", "long", MergeRule::Add),
                MergeField::new("ALT_COUNT", "long", MergeRule::Add),
                MergeField::new("SUBSTITUTION_RATE", "double", MergeRule::Derived),
            ],
            parent: None,
        };
        &CLASS
    }
    fn read_merge_field(&self, _: &MergeClass, field: &MergeField) -> MergeValue {
        match field.name {
            "REF_BASE" => MergeValue::Char(self.REF_BASE as u16),
            "ALT_BASE" => MergeValue::Char(self.ALT_BASE as u16),
            "SUBSTITUTION" => self
                .SUBSTITUTION
                .as_ref()
                .map_or(MergeValue::Null, |v| MergeValue::Text(v.as_str().into())),
            "REF_COUNT" => MergeValue::Long(self.REF_COUNT),
            "ALT_COUNT" => MergeValue::Long(self.ALT_COUNT),
            "SUBSTITUTION_RATE" => MergeValue::Double(self.SUBSTITUTION_RATE),
            _ => unreachable!("unknown ErrorSummaryMetrics field"),
        }
    }
    fn write_merge_field(&mut self, _: &MergeClass, field: &MergeField, value: MergeValue) {
        match (field.name, value) {
            ("SUBSTITUTION", MergeValue::Null) => self.SUBSTITUTION = None,
            ("SUBSTITUTION", MergeValue::Text(s)) => self.SUBSTITUTION = Some(s.to_string_lossy()),
            ("REF_COUNT", MergeValue::Long(v)) => self.REF_COUNT = v,
            ("ALT_COUNT", MergeValue::Long(v)) => self.ALT_COUNT = v,
            _ => unreachable!("only counts and a null substitution can be replaced"),
        }
    }
    fn calculateDerivedFields(&mut self) -> JResult<()> {
        // The Java expression is evaluated as a long before widening.
        let total = self.REF_COUNT.wrapping_add(self.ALT_COUNT) as f64;
        self.SUBSTITUTION_RATE = if total == 0.0 {
            0.0
        } else {
            self.ALT_COUNT as f64 / total
        };
        Ok(())
    }
}
#[cfg(test)]
mod tests {
    use super::{ErrorSummaryMetrics, MergeableMetricBase};

    #[test]
    fn rate_uses_wrapping_long_addition_before_conversion() {
        let mut m = ErrorSummaryMetrics {
            REF_COUNT: i64::MAX,
            ALT_COUNT: 1,
            ..Default::default()
        };
        m.calculateDerivedFields().unwrap();
        assert_eq!(m.SUBSTITUTION_RATE.to_bits(), 0xbc00_0000_0000_0000);
        m.REF_COUNT = -1;
        m.calculateDerivedFields().unwrap();
        assert_eq!(m.SUBSTITUTION_RATE.to_bits(), 0);
        m.ALT_COUNT = 0;
        m.calculateDerivedFields().unwrap();
        assert_eq!(m.SUBSTITUTION_RATE.to_bits(), (-0.0_f64).to_bits());
    }

    #[test]
    fn collection_recalculates_but_single_merge_preserves_previous_rate() {
        let mut target = ErrorSummaryMetrics {
            SUBSTITUTION_RATE: 42.0,
            ..Default::default()
        };
        let source = ErrorSummaryMetrics {
            SUBSTITUTION: Some("C>T".into()),
            REF_COUNT: 3,
            ALT_COUNT: 1,
            ..Default::default()
        };
        assert!(!target.mergeIfCan(None).unwrap());
        assert!(target.mergeIfCan(Some(&source)).unwrap());
        assert_eq!(target.SUBSTITUTION.as_deref(), Some("C>T"));
        assert_eq!(target.SUBSTITUTION_RATE, 42.0);
        target.merge_collection(Some(&[])).unwrap();
        assert_eq!(target.SUBSTITUTION_RATE, 0.25);
    }

    #[test]
    fn failed_collection_keeps_earlier_counts_and_does_not_recalculate() {
        let mut target = ErrorSummaryMetrics {
            REF_COUNT: i64::MAX,
            ..Default::default()
        };
        let compatible = ErrorSummaryMetrics {
            REF_COUNT: 1,
            ALT_COUNT: 2,
            ..Default::default()
        };
        let conflict = ErrorSummaryMetrics {
            ALT_BASE: 'G',
            ..Default::default()
        };
        assert!(!target.canMerge(Some(&conflict)));
        let e = target
            .merge_collection(Some(&[Some(&compatible), Some(&conflict)]))
            .unwrap_err();
        assert_eq!(e.class, "java.lang.IllegalStateException");
        assert!(e.to_string().contains("Field ALT_BASE"));
        assert_eq!((target.REF_COUNT, target.ALT_COUNT), (i64::MIN, 2));
        assert_eq!(target.SUBSTITUTION_RATE, 0.0);
    }
}
