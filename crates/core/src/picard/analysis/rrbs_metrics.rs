//! Port of `picard/analysis/RrbsMetrics.java` (owner: T30).

use super::{
    rrbs_cpg_detail_metrics::RrbsCpgDetailMetrics, rrbs_summary_metrics::RrbsSummaryMetrics,
};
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
}
