//! Constructor overloads of picard.sam.DuplicationMetricsFactory.
use super::{
    duplication_metrics::DuplicationMetrics,
    flow_based_duplication_metrics::FlowBasedDuplicationMetrics,
};
use crate::picard::cmdline::command_line_program::NativeResult;
use ruhtsjdk::htsjdk::samtools::{SAMRecord, util::Histogram};
pub enum Metrics {
    Standard(DuplicationMetrics),
    Flow(FlowBasedDuplicationMetrics),
}
#[allow(non_snake_case)]
impl Metrics {
    pub fn base(&self) -> &DuplicationMetrics {
        match self {
            Self::Standard(m) => m,
            Self::Flow(m) => &m.base,
        }
    }
    pub fn base_mut(&mut self) -> &mut DuplicationMetrics {
        match self {
            Self::Standard(m) => m,
            Self::Flow(m) => &mut m.base,
        }
    }
    pub fn addReadToLibraryMetrics(&mut self, rec: &SAMRecord) -> NativeResult<()> {
        match self {
            Self::Standard(m) => m.addReadToLibraryMetrics(rec),
            Self::Flow(m) => m.addReadToLibraryMetrics(rec),
        }
    }
    pub fn addDuplicateReadToMetrics(&mut self, rec: &SAMRecord) -> NativeResult<()> {
        match self {
            Self::Standard(m) => m.addDuplicateReadToMetrics(rec),
            Self::Flow(m) => m.addDuplicateReadToMetrics(rec),
        }
    }
    pub fn calculateDerivedFields(&mut self) -> NativeResult<()> {
        match self {
            Self::Standard(m) => m.calculateDerivedFields(),
            Self::Flow(m) => m.calculateDerivedFields(),
        }
    }
    pub fn calculateDerivedMetrics(&mut self) -> NativeResult<()> {
        self.calculateDerivedFields()
    }
    pub fn calculateRoiHistogram(&mut self) -> Option<Histogram<f64>> {
        match self {
            Self::Standard(m) => m.calculateRoiHistogram(),
            Self::Flow(m) => m.calculateRoiHistogram(),
        }
    }
}
pub struct DuplicationMetricsFactory;
#[allow(non_snake_case)]
impl DuplicationMetricsFactory {
    pub fn createMetricsWithFlow(flow_metrics: bool) -> Metrics {
        if flow_metrics {
            Metrics::Flow(FlowBasedDuplicationMetrics::default())
        } else {
            Self::createMetrics()
        }
    }
    pub fn createMetrics() -> Metrics {
        Metrics::Standard(DuplicationMetrics::default())
    }
}
