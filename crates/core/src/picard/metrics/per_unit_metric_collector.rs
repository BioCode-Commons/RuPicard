//! Port of `picard/metrics/PerUnitMetricCollector.java` (owner: U-COLLECT).
// Copyright (c) 2012 The Broad Institute. See licenses/picard-LICENSE.txt.

use crate::helpers::exceptions::Outcome;

/// Receives the exact argument constructed once by the outer collector.
/// Implementations choose the matching MetricsFile<K> as their associated file
/// type, including collectors that fill a composite report.
#[allow(non_snake_case)]
pub trait PerUnitMetricCollector<A> {
    type File;
    fn acceptRecord(&mut self, args: &A) -> Outcome<()>;
    fn finish(&mut self) -> Outcome<()>;
    fn addMetricsToFile(&mut self, file: Option<&mut Self::File>) -> Outcome<()>;
}
