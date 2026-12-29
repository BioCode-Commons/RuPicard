//! Port of `picard/filter/CountingAdapterFilter.java` (owner: U-SAMUTIL).

use super::counting_filter::{CountingFilter, FilterCounts};
use crate::picard::{
    analysis::adapter_utility::AdapterUtility, cmdline::command_line_program::NativeResult,
};
use ruhtsjdk::htsjdk::samtools::SAMRecord;
use rupicard_jdk::java::lang::throwable::JResult;

#[derive(Clone, Debug)]
pub struct CountingAdapterFilter {
    counts: FilterCounts,
    adapter_utility: std::sync::Arc<AdapterUtility>,
}

impl CountingAdapterFilter {
    pub fn new() -> JResult<Self> {
        Ok(Self {
            counts: FilterCounts::default(),
            adapter_utility: AdapterUtility::from_defaults()?.into(),
        })
    }

    #[allow(non_snake_case)]
    pub fn reallyFilterOutNullable(&self, record: Option<&SAMRecord>) -> JResult<bool> {
        self.adapter_utility.isAdapter(record)
    }
}

#[allow(non_snake_case)]
impl CountingFilter for CountingAdapterFilter {
    fn counts(&self) -> &FilterCounts {
        &self.counts
    }

    fn counts_mut(&mut self) -> &mut FilterCounts {
        &mut self.counts
    }

    fn reallyFilterOut(&mut self, record: &SAMRecord) -> NativeResult<bool> {
        Ok(self.reallyFilterOutNullable(Some(record))?)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_null_record_raises_before_counting() {
        let filter = CountingAdapterFilter::new().unwrap();
        assert_eq!(
            filter.reallyFilterOutNullable(None).unwrap_err().class,
            "java.lang.NullPointerException"
        );
        assert_eq!(
            (filter.getFilteredRecords(), filter.getFilteredBases()),
            (0, 0)
        );
    }
}
