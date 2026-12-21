//! Port of `picard/metrics/GcBiasMetrics.java` (owner: T12).
// Copyright (c) 2009 The Broad Institute. See licenses/picard-LICENSE.txt.

use crate::picard::analysis::gc_bias_summary_metrics::GcBiasSummaryMetrics;
use ruhtsjdk::htsjdk::samtools::metrics::MetricsFile;
use std::{cell::RefCell, rc::Rc};

/// The original holds a nested metrics file and a separate summary object.
/// GcBiasDetailMetrics rows enter DETAILS through MetricBean::to_metric_base.
/// No histogram is required by the GC detail table.
#[allow(non_snake_case)]
pub struct GcBiasMetrics {
    pub DETAILS: Option<Rc<RefCell<MetricsFile<i32>>>>,
    pub SUMMARY: Option<Rc<RefCell<GcBiasSummaryMetrics>>>,
}
impl Default for GcBiasMetrics {
    fn default() -> Self {
        Self {
            DETAILS: Some(Rc::new(RefCell::new(MetricsFile::new()))),
            SUMMARY: None,
        }
    }
}
impl GcBiasMetrics {
    pub fn new() -> Self {
        Self::default()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::picard::{
        analysis::gc_bias_detail_metrics::GcBiasDetailMetrics,
        metrics::multilevel_metrics::MetricBean,
    };
    #[test]
    fn initial_file_is_fresh_and_accepts_detail_rows() {
        let a = GcBiasMetrics::new();
        let b = GcBiasMetrics::new();
        assert!(a.SUMMARY.is_none());
        let details = a.DETAILS.unwrap();
        let other = b.DETAILS.unwrap();
        assert!(!Rc::ptr_eq(&details, &other));
        let row = GcBiasDetailMetrics {
            GC: 73,
            ..Default::default()
        };
        details.borrow_mut().addMetric(row.to_metric_base());
        assert_eq!(details.borrow().getMetrics().len(), 1);
        assert!(other.borrow().getMetrics().is_empty());
    }
}
