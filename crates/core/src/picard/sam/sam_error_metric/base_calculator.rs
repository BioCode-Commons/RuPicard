//! Port of `picard/sam/SamErrorMetric/BaseCalculator.java` (owner: T31).

use ruhtsjdk::htsjdk::samtools::{reference::SAMLocusAndReference, util::RecordAndOffset};
use rupicard_jdk::java::lang::throwable::JResult;

#[allow(non_snake_case)]
pub trait BaseCalculator {
    type Metric;

    fn getSuffix(&self) -> &'static str;

    fn getMetric(&self) -> Self::Metric;

    fn addBase(&mut self, at: &RecordAndOffset, locus: &SAMLocusAndReference) -> JResult<()>;

    /// Adds the counts of a calculator of the same class. Then this one is as if it had got the
    /// bases of both.
    fn addCounts(&mut self, other: &Self);
}
