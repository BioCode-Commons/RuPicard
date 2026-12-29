//! picard.filter.CountingFilter. Count aligned bases only for rejected records.
use crate::helpers::exceptions;
use crate::picard::cmdline::command_line_program::NativeResult;
use ruhtsjdk::htsjdk::samtools::SAMRecord;
#[derive(Default, Debug, Clone, Copy)]
pub struct FilterCounts {
    records: i64,
    bases: i64,
}
impl FilterCounts {
    pub(crate) fn add(&mut self, other: Self) {
        self.records = self.records.wrapping_add(other.records);
        self.bases = self.bases.wrapping_add(other.bases);
    }
}
#[allow(non_snake_case)]
pub trait CountingFilter {
    fn counts(&self) -> &FilterCounts;
    fn counts_mut(&mut self) -> &mut FilterCounts;
    fn getFilteredRecords(&self) -> i64 {
        self.counts().records
    }
    fn getFilteredBases(&self) -> i64 {
        self.counts().bases
    }
    fn reallyFilterOut(&mut self, r: &SAMRecord) -> NativeResult<bool>;
    fn filterOut(&mut self, r: &SAMRecord) -> NativeResult<bool> {
        let filtered = self.reallyFilterOut(r)?;
        if filtered {
            let c = self.counts_mut();
            c.records = c.records.wrapping_add(1);
            for b in r.getAlignmentBlocks()? {
                c.bases = c.bases.wrapping_add(i64::from(b.getLength()));
            }
        }
        Ok(filtered)
    }
    fn filterOutPair(&mut self, _first: &SAMRecord, _second: &SAMRecord) -> NativeResult<bool> {
        Err(exceptions::without_message("java.lang.UnsupportedOperationException").into())
    }
}
