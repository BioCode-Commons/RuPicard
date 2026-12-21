//! Port of `picard/analysis/artifacts/SequencingArtifactMetrics.java` (owner: T13).

use crate::picard::metrics::multilevel_metrics::{MetricBean, MetricCell, metric_fields};
use ruhtsjdk::htsjdk::samtools::util::{FormatType, FormatValue};
use rupicard_htsjdk::quality_util::QualityUtil;
use rupicard_jdk::java::lang::throwable::{JResult, JavaException};
use std::{cell::RefCell, rc::Rc};

pub struct SequencingArtifactMetrics;

impl SequencingArtifactMetrics {
    pub const PRE_ADAPTER_SUMMARY_EXT: &'static str = ".pre_adapter_summary_metrics";
    pub const PRE_ADAPTER_DETAILS_EXT: &'static str = ".pre_adapter_detail_metrics";
    pub const BAIT_BIAS_SUMMARY_EXT: &'static str = ".bait_bias_summary_metrics";
    pub const BAIT_BIAS_DETAILS_EXT: &'static str = ".bait_bias_detail_metrics";
    pub const ERROR_SUMMARY_EXT: &'static str = ".error_summary_metrics";
    const MIN_ERROR: f64 = 1e-10;
}

impl MetricCell for char {
    const KIND: FormatType<'static> = FormatType::Char;

    fn encode_cell(&self) -> FormatValue {
        FormatValue::Char(*self)
    }

    fn decode_cell(value: &FormatValue) -> Option<Self> {
        match value {
            FormatValue::Char(c) if c.len_utf16() == 1 => Some(*c),
            _ => None,
        }
    }
}

#[allow(non_snake_case)]
#[derive(Clone, Debug, Default)]
pub struct PreAdapterSummaryMetrics {
    pub SAMPLE_ALIAS: Option<String>,
    pub LIBRARY: Option<String>,
    pub REF_BASE: char,
    pub ALT_BASE: char,
    pub TOTAL_QSCORE: f64,
    pub WORST_CXT: Option<String>,
    pub WORST_CXT_QSCORE: f64,
    pub WORST_PRE_CXT: Option<String>,
    pub WORST_PRE_CXT_QSCORE: f64,
    pub WORST_POST_CXT: Option<String>,
    pub WORST_POST_CXT_QSCORE: f64,
    pub ARTIFACT_NAME: Option<String>,
}

impl MetricBean for PreAdapterSummaryMetrics {
    const CLASS: &'static str =
        "picard.analysis.artifacts.SequencingArtifactMetrics$PreAdapterSummaryMetrics";
    metric_fields!(
        SAMPLE_ALIAS,
        LIBRARY,
        REF_BASE,
        ALT_BASE,
        TOTAL_QSCORE,
        WORST_CXT,
        WORST_CXT_QSCORE,
        WORST_PRE_CXT,
        WORST_PRE_CXT_QSCORE,
        WORST_POST_CXT,
        WORST_POST_CXT_QSCORE,
        ARTIFACT_NAME,
    );
}

#[allow(non_snake_case)]
impl PreAdapterSummaryMetrics {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn inferArtifactName(&mut self) {
        let name = match (self.REF_BASE, self.ALT_BASE) {
            ('G', 'T') => "OxoG",
            ('C', 'T') => "Deamination",
            _ => "NA",
        };
        self.ARTIFACT_NAME = Some(name.into());
    }
}

#[allow(non_snake_case)]
#[derive(Clone, Debug, Default)]
pub struct BaitBiasSummaryMetrics {
    pub SAMPLE_ALIAS: Option<String>,
    pub LIBRARY: Option<String>,
    pub REF_BASE: char,
    pub ALT_BASE: char,
    pub TOTAL_QSCORE: f64,
    pub WORST_CXT: Option<String>,
    pub WORST_CXT_QSCORE: f64,
    pub WORST_PRE_CXT: Option<String>,
    pub WORST_PRE_CXT_QSCORE: f64,
    pub WORST_POST_CXT: Option<String>,
    pub WORST_POST_CXT_QSCORE: f64,
    pub ARTIFACT_NAME: Option<String>,
}

impl MetricBean for BaitBiasSummaryMetrics {
    const CLASS: &'static str =
        "picard.analysis.artifacts.SequencingArtifactMetrics$BaitBiasSummaryMetrics";
    metric_fields!(
        SAMPLE_ALIAS,
        LIBRARY,
        REF_BASE,
        ALT_BASE,
        TOTAL_QSCORE,
        WORST_CXT,
        WORST_CXT_QSCORE,
        WORST_PRE_CXT,
        WORST_PRE_CXT_QSCORE,
        WORST_POST_CXT,
        WORST_POST_CXT_QSCORE,
        ARTIFACT_NAME,
    );
}

#[allow(non_snake_case)]
impl BaitBiasSummaryMetrics {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn inferArtifactName(&mut self) {
        let name = match (self.REF_BASE, self.ALT_BASE) {
            ('G', 'T') => "Gref",
            ('C', 'A') => "Cref",
            _ => "NA",
        };
        self.ARTIFACT_NAME = Some(name.into());
    }
}

fn null(message: &'static str) -> JavaException {
    JavaException {
        class: "java.lang.NullPointerException",
        message: Some(message.into()),
    }
}

fn error_rate(alt: i64, total: i64) -> f64 {
    if total > 0 {
        SequencingArtifactMetrics::MIN_ERROR.max(alt as f64 / total as f64)
    } else {
        SequencingArtifactMetrics::MIN_ERROR
    }
}

type DetailKey<'a> = (f64, char, char, Option<&'a str>);

fn compare_details(left: DetailKey<'_>, right: DetailKey<'_>) -> JResult<i32> {
    let (q1, r1, a1, c1) = left;
    let (q2, r2, a2, c2) = right;
    // Double.compare canonicalizes all NaNs and orders -0.0 before +0.0.
    let canonical = |q: f64| if q.is_nan() { f64::NAN } else { q };
    let score = canonical(q1).total_cmp(&canonical(q2));
    if !score.is_eq() {
        return Ok(score as i32);
    }
    if r1 != r2 {
        return Ok(r1 as i32 - r2 as i32);
    }
    if a1 != a2 {
        return Ok(a1 as i32 - a2 as i32);
    }

    let c1 = c1.ok_or_else(|| {
        null(r#"Cannot invoke "String.compareTo(String)" because "this.CONTEXT" is null"#)
    })?;
    let c2 =
        c2.ok_or_else(|| null(r#"Cannot read field "value" because "<parameter1>" is null"#))?;
    // String.compareTo returns the difference of the first distinct UTF-16
    // code units, or the length difference when one string is a prefix.
    for (a, b) in c1.encode_utf16().zip(c2.encode_utf16()) {
        if a != b {
            return Ok(i32::from(a) - i32::from(b));
        }
    }
    Ok(c1.encode_utf16().count() as i32 - c2.encode_utf16().count() as i32)
}

#[allow(non_snake_case)]
#[derive(Clone, Debug, Default)]
pub struct PreAdapterDetailMetrics {
    pub SAMPLE_ALIAS: Option<String>,
    pub LIBRARY: Option<String>,
    pub REF_BASE: char,
    pub ALT_BASE: char,
    pub CONTEXT: Option<String>,
    pub PRO_REF_BASES: i64,
    pub PRO_ALT_BASES: i64,
    pub CON_REF_BASES: i64,
    pub CON_ALT_BASES: i64,
    pub ERROR_RATE: f64,
    pub QSCORE: f64,
}

impl MetricBean for PreAdapterDetailMetrics {
    const CLASS: &'static str =
        "picard.analysis.artifacts.SequencingArtifactMetrics$PreAdapterDetailMetrics";
    metric_fields!(
        SAMPLE_ALIAS,
        LIBRARY,
        REF_BASE,
        ALT_BASE,
        CONTEXT,
        PRO_REF_BASES,
        PRO_ALT_BASES,
        CON_REF_BASES,
        CON_ALT_BASES,
        ERROR_RATE,
        QSCORE,
    );
}

#[allow(non_snake_case)]
impl PreAdapterDetailMetrics {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn calculateDerivedStatistics(&mut self) {
        // Java performs all additions and the subtraction as signed longs.
        let total = self
            .PRO_REF_BASES
            .wrapping_add(self.PRO_ALT_BASES)
            .wrapping_add(self.CON_REF_BASES)
            .wrapping_add(self.CON_ALT_BASES);
        self.ERROR_RATE = error_rate(self.PRO_ALT_BASES.wrapping_sub(self.CON_ALT_BASES), total);
        self.QSCORE = f64::from(QualityUtil::getPhredScoreFromErrorProbability(
            self.ERROR_RATE,
        ));
    }

    pub fn compareTo(&self, other: Option<&Self>) -> JResult<i32> {
        let other =
            other.ok_or_else(|| null(r#"Cannot read field "QSCORE" because "o" is null"#))?;
        compare_details(
            (
                self.QSCORE,
                self.REF_BASE,
                self.ALT_BASE,
                self.CONTEXT.as_deref(),
            ),
            (
                other.QSCORE,
                other.REF_BASE,
                other.ALT_BASE,
                other.CONTEXT.as_deref(),
            ),
        )
    }
}

#[allow(non_snake_case)]
#[derive(Clone, Debug, Default)]
pub struct BaitBiasDetailMetrics {
    pub SAMPLE_ALIAS: Option<String>,
    pub LIBRARY: Option<String>,
    pub REF_BASE: char,
    pub ALT_BASE: char,
    pub CONTEXT: Option<String>,
    pub FWD_CXT_REF_BASES: i64,
    pub FWD_CXT_ALT_BASES: i64,
    pub REV_CXT_REF_BASES: i64,
    pub REV_CXT_ALT_BASES: i64,
    pub FWD_ERROR_RATE: f64,
    pub REV_ERROR_RATE: f64,
    pub ERROR_RATE: f64,
    pub QSCORE: f64,
}

impl MetricBean for BaitBiasDetailMetrics {
    const CLASS: &'static str =
        "picard.analysis.artifacts.SequencingArtifactMetrics$BaitBiasDetailMetrics";
    metric_fields!(
        SAMPLE_ALIAS,
        LIBRARY,
        REF_BASE,
        ALT_BASE,
        CONTEXT,
        FWD_CXT_REF_BASES,
        FWD_CXT_ALT_BASES,
        REV_CXT_REF_BASES,
        REV_CXT_ALT_BASES,
        FWD_ERROR_RATE,
        REV_ERROR_RATE,
        ERROR_RATE,
        QSCORE,
    );
}

#[allow(non_snake_case)]
impl BaitBiasDetailMetrics {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn calculateDerivedStatistics(&mut self) {
        let forward = self.FWD_CXT_REF_BASES.wrapping_add(self.FWD_CXT_ALT_BASES);
        self.FWD_ERROR_RATE = error_rate(self.FWD_CXT_ALT_BASES, forward);
        let reverse = self.REV_CXT_REF_BASES.wrapping_add(self.REV_CXT_ALT_BASES);
        self.REV_ERROR_RATE = error_rate(self.REV_CXT_ALT_BASES, reverse);
        self.ERROR_RATE =
            SequencingArtifactMetrics::MIN_ERROR.max(self.FWD_ERROR_RATE - self.REV_ERROR_RATE);
        self.QSCORE = f64::from(QualityUtil::getPhredScoreFromErrorProbability(
            self.ERROR_RATE,
        ));
    }

    pub fn compareTo(&self, other: Option<&Self>) -> JResult<i32> {
        let other =
            other.ok_or_else(|| null(r#"Cannot read field "QSCORE" because "o" is null"#))?;
        compare_details(
            (
                self.QSCORE,
                self.REF_BASE,
                self.ALT_BASE,
                self.CONTEXT.as_deref(),
            ),
            (
                other.QSCORE,
                other.REF_BASE,
                other.ALT_BASE,
                other.CONTEXT.as_deref(),
            ),
        )
    }
}

#[allow(non_snake_case)]
#[derive(Clone, Debug)]
pub struct DetailPair {
    pub preAdapterMetrics: Option<Rc<RefCell<PreAdapterDetailMetrics>>>,
    pub baitBiasMetrics: Option<Rc<RefCell<BaitBiasDetailMetrics>>>,
}

impl DetailPair {
    pub fn new(
        pre: Option<Rc<RefCell<PreAdapterDetailMetrics>>>,
        bait: Option<Rc<RefCell<BaitBiasDetailMetrics>>>,
    ) -> Self {
        Self {
            preAdapterMetrics: pre,
            baitBiasMetrics: bait,
        }
    }
}

#[allow(non_snake_case)]
#[derive(Clone, Debug)]
pub struct SummaryPair {
    pub preAdapterMetrics: Option<Rc<RefCell<PreAdapterSummaryMetrics>>>,
    pub baitBiasMetrics: Option<Rc<RefCell<BaitBiasSummaryMetrics>>>,
}

impl SummaryPair {
    pub fn new(
        pre: Option<Rc<RefCell<PreAdapterSummaryMetrics>>>,
        bait: Option<Rc<RefCell<BaitBiasSummaryMetrics>>>,
    ) -> Self {
        Self {
            preAdapterMetrics: pre,
            baitBiasMetrics: bait,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn infer_names_overwrites_old_values_and_preserves_case() {
        let mut pre = PreAdapterSummaryMetrics::new();
        let mut bait = BaitBiasSummaryMetrics::new();
        for (r, a, p, b) in [
            ('G', 'T', "OxoG", "Gref"),
            ('C', 'A', "NA", "Cref"),
            ('C', 'T', "Deamination", "NA"),
            ('c', 't', "NA", "NA"),
        ] {
            pre.REF_BASE = r;
            pre.ALT_BASE = a;
            bait.REF_BASE = r;
            bait.ALT_BASE = a;
            pre.inferArtifactName();
            bait.inferArtifactName();
            assert_eq!(pre.ARTIFACT_NAME.as_deref(), Some(p));
            assert_eq!(bait.ARTIFACT_NAME.as_deref(), Some(b));
        }
    }

    #[test]
    fn signed_overflow_and_quality_rounding_follow_java() {
        let mut m = PreAdapterDetailMetrics {
            PRO_REF_BASES: i64::MAX,
            PRO_ALT_BASES: 1,
            ..Default::default()
        };
        m.calculateDerivedStatistics();
        assert_eq!((m.ERROR_RATE, m.QSCORE), (1e-10, 100.0));
        let denominator = 1_i64 << 54;
        let rate = f64::from_bits(0x3fd6_b543_37bc_3b66);
        m.PRO_ALT_BASES = (rate * denominator as f64) as i64;
        m.PRO_REF_BASES = denominator - m.PRO_ALT_BASES;
        m.calculateDerivedStatistics();
        assert_eq!((m.ERROR_RATE, m.QSCORE), (rate, 4.0));
    }

    #[test]
    fn forward_and_reverse_use_separate_minima_before_subtraction() {
        let mut m = BaitBiasDetailMetrics {
            FWD_CXT_ALT_BASES: 1,
            FWD_CXT_REF_BASES: 3,
            ..Default::default()
        };
        m.calculateDerivedStatistics();
        assert_eq!(m.FWD_ERROR_RATE, 0.25);
        assert_eq!(m.REV_ERROR_RATE, 1e-10);
        assert_eq!(m.ERROR_RATE, 0.25 - 1e-10);
        m.REV_CXT_ALT_BASES = 1;
        m.calculateDerivedStatistics();
        assert_eq!((m.ERROR_RATE, m.QSCORE), (1e-10, 100.0));
    }

    #[test]
    fn comparisons_keep_java_magnitude_and_lazy_null_checks() {
        let mut a = PreAdapterDetailMetrics {
            QSCORE: -0.0,
            ..Default::default()
        };
        let mut b = PreAdapterDetailMetrics::new();
        assert_eq!(a.compareTo(Some(&b)).unwrap(), -1);
        a.QSCORE = f64::from_bits(0xfff0_0000_0000_0001);
        b.QSCORE = f64::NAN;
        assert_eq!(
            a.compareTo(Some(&b)).unwrap_err().class,
            "java.lang.NullPointerException"
        );
        a.REF_BASE = 'A';
        b.REF_BASE = 'T';
        assert_eq!(a.compareTo(Some(&b)).unwrap(), -19);
        b.REF_BASE = 'A';
        a.ALT_BASE = 'T';
        b.ALT_BASE = 'C';
        assert_eq!(a.compareTo(Some(&b)).unwrap(), 17);
        b.ALT_BASE = 'T';
        a.CONTEXT = Some("🦀".into());
        b.CONTEXT = Some("\u{e000}".into());
        assert_eq!(a.compareTo(Some(&b)).unwrap(), -1986);
        b.CONTEXT = Some("🦀🦀".into());
        assert_eq!(a.compareTo(Some(&b)).unwrap(), -2);
        assert!(a.compareTo(None).is_err());
    }

    #[test]
    fn metric_conversion_preserves_primitive_defaults_and_nullable_text() {
        let mut metric = BaitBiasDetailMetrics::new();
        let row = metric.to_metric_base();
        assert_eq!(row.getClassName(), BaitBiasDetailMetrics::CLASS);
        assert_eq!(row.fields().len(), 13);
        assert_eq!(row.fields()[0].value, FormatValue::Null);
        assert_eq!(row.fields()[2].value, FormatValue::Char('\0'));
        assert!(metric.set_field("REF_BASE", &FormatValue::Null).is_err());
        assert!(
            metric
                .set_field("REF_BASE", &FormatValue::Char('🦀'))
                .is_err()
        );
        metric
            .set_field("REF_BASE", &FormatValue::Char('A'))
            .unwrap();
        let round_trip = BaitBiasDetailMetrics::from_metric_base(&metric.to_metric_base()).unwrap();
        assert_eq!(round_trip.REF_BASE, 'A');
        assert_eq!(round_trip.CONTEXT, None);
        assert!(PreAdapterDetailMetrics::from_metric_base(&row).is_err());
    }

    #[test]
    fn pairs_preserve_nullable_shared_metric_instances() {
        let pre = Rc::new(RefCell::new(PreAdapterDetailMetrics::new()));
        let pair = DetailPair::new(Some(pre.clone()), None);
        assert!(pair.baitBiasMetrics.is_none());
        assert!(Rc::ptr_eq(pair.preAdapterMetrics.as_ref().unwrap(), &pre));
        pre.borrow_mut().PRO_REF_BASES = 7;
        assert_eq!(pair.preAdapterMetrics.unwrap().borrow().PRO_REF_BASES, 7);
        let bait = Rc::new(RefCell::new(BaitBiasSummaryMetrics::new()));
        let summary = SummaryPair::new(None, Some(bait.clone()));
        assert!(summary.preAdapterMetrics.is_none());
        assert!(Rc::ptr_eq(summary.baitBiasMetrics.as_ref().unwrap(), &bait));
    }
}
