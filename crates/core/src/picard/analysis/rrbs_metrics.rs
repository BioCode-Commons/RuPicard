//! Port of `picard/analysis/RrbsMetrics.java` (owner: T30).

use super::{
    rrbs_cpg_detail_metrics::RrbsCpgDetailMetrics, rrbs_summary_metrics::RrbsSummaryMetrics,
};
use ruhtsjdk::htsjdk::samtools::metrics::MetricBase;
use std::{cell::RefCell, rc::Rc};

pub type SummaryRef = Rc<RefCell<RrbsSummaryMetrics>>;
pub type DetailRef = Rc<RefCell<RrbsCpgDetailMetrics>>;
pub type DetailList = Rc<RefCell<Vec<Option<DetailRef>>>>;

/// The collector passes a single object through a metric collection stage.
/// Both private references are final. The shared list can be reordered and
/// may contain null entries or several references to the same detail row.
#[derive(Clone, Debug)]
pub struct RrbsMetrics {
    summary_metrics: Option<SummaryRef>,
    detail_metrics: Option<DetailList>,
}

#[allow(non_snake_case)]
impl RrbsMetrics {
    pub const CLASS: &'static str = "picard.analysis.RrbsMetrics";

    pub fn new(summary_metrics: Option<SummaryRef>, detail_metrics: Option<DetailList>) -> Self {
        Self {
            summary_metrics,
            detail_metrics,
        }
    }

    pub fn getDetailMetrics(&self) -> Option<DetailList> {
        self.detail_metrics.clone()
    }

    pub fn getSummaryMetrics(&self) -> Option<SummaryRef> {
        self.summary_metrics.clone()
    }

    /// MetricBase reflection sees no public fields on this internal wrapper.
    pub fn to_metric_base(&self) -> MetricBase {
        MetricBase::withFields(Self::CLASS, [])
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn getters_preserve_identity_and_shared_mutations() {
        let summary = Rc::new(RefCell::new(RrbsSummaryMetrics::new()));
        let detail = Rc::new(RefCell::new(RrbsCpgDetailMetrics::new()));
        let rows = Rc::new(RefCell::new(vec![
            Some(detail.clone()),
            None,
            Some(detail.clone()),
        ]));
        let wrapper = RrbsMetrics::new(Some(summary.clone()), Some(rows.clone()));
        let exposed = wrapper.getDetailMetrics().unwrap();
        assert!(Rc::ptr_eq(&exposed, &rows));
        assert!(Rc::ptr_eq(&summary, &wrapper.getSummaryMetrics().unwrap()));
        summary.borrow_mut().SAMPLE = Some("new".into());
        assert_eq!(
            wrapper
                .getSummaryMetrics()
                .unwrap()
                .borrow()
                .SAMPLE
                .as_deref(),
            Some("new")
        );
        exposed.borrow_mut().remove(1);
        assert_eq!(rows.borrow().len(), 2);
        exposed.borrow()[0].as_ref().unwrap().borrow_mut().POSITION = Some(42);
        assert_eq!(
            rows.borrow()[1].as_ref().unwrap().borrow().POSITION,
            Some(42)
        );
    }

    #[test]
    fn nullable_references_are_distinct_from_an_empty_list() {
        let empty = RrbsMetrics::new(None, Some(Rc::new(RefCell::new(Vec::new()))));
        let absent = RrbsMetrics::new(None, None);
        assert!(empty.getDetailMetrics().unwrap().borrow().is_empty());
        assert!(absent.getDetailMetrics().is_none());
        assert!(absent.getSummaryMetrics().is_none());
        let metric = empty.to_metric_base();
        assert!(metric.fields().is_empty());
        assert!(metric.equals(&absent.to_metric_base()));
        assert_eq!(metric.hashCode(), 0);
        assert_eq!(metric.toString(), "");
    }
}
