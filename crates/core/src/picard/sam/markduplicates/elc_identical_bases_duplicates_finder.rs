//! Port of `picard/sam/markduplicates/ElcIdenticalBasesDuplicatesFinder.java` (owner: T16).
#![allow(non_snake_case)]
use super::elc_duplicates_finder::{DuplicateSearch, ElcDuplicatesFinder, Groups, bounds, failure};
use super::estimate_library_complexity::PairedReadSequence;
use super::util::optical_duplicate_finder::OpticalDuplicateFinder;
use rupicard_jdk::java::lang::throwable::JResult;

pub struct ElcIdenticalBasesDuplicatesFinder<'a> {
    base: ElcDuplicatesFinder<'a>,
    use_barcodes: bool,
}
impl<'a> ElcIdenticalBasesDuplicatesFinder<'a> {
    pub fn new(
        rate: f64,
        limit: i32,
        prefix: i32,
        use_barcodes: bool,
        finder: Option<&'a OpticalDuplicateFinder>,
    ) -> Self {
        Self {
            base: ElcDuplicatesFinder::new(rate, limit, prefix, finder),
            use_barcodes,
        }
    }
    fn matches(
        &self,
        lhs: &PairedReadSequence,
        rhs: &PairedReadSequence,
        rate: f64,
        barcodes: bool,
    ) -> JResult<bool> {
        let (a, b) = (lhs.reads()?, rhs.reads()?);
        let lengths = [
            self.base.minLength(a[0], b[0]),
            self.base.minLength(a[1], b[1]),
        ];
        let max_errors = (f64::from(lengths[0].wrapping_add(lengths[1])) * rate).floor() as i32;
        if barcodes {
            let (Some(x), Some(y)) = (lhs.barcodes, rhs.barcodes) else {
                return Err(failure("java.lang.ClassCastException"));
            };
            if x != y {
                return Ok(false);
            }
        }
        let mut errors = 0i32;
        let start = usize::try_from(self.base.min_identical_bases).map_err(|_| bounds())?;
        for mate in 0..2 {
            let stop = lengths[mate] as usize;
            if start >= stop {
                continue;
            }
            for (x, y) in a[mate][start..stop].iter().zip(&b[mate][start..stop]) {
                if x != y {
                    errors = errors.wrapping_add(1);
                    if errors > max_errors {
                        return Ok(false);
                    }
                }
            }
        }
        Ok(true)
    }
}
impl DuplicateSearch for ElcIdenticalBasesDuplicatesFinder<'_> {
    fn searchDuplicates(
        &mut self,
        rows: &mut [PairedReadSequence],
        slots: &mut [Option<usize>],
        hist: &mut Groups,
    ) -> JResult<()> {
        for i in 0..slots.len() {
            let Some(lhs) = slots[i] else { continue };
            let mut dupes = Vec::new();
            let left = rows.get(lhs).ok_or_else(bounds)?;
            for slot in &mut slots[i + 1..] {
                let Some(rhs) = *slot else { continue };
                if self.matches(
                    left,
                    rows.get(rhs).ok_or_else(bounds)?,
                    self.base.max_diff_rate,
                    self.use_barcodes,
                )? {
                    dupes.push(rhs);
                    *slot = None;
                }
            }
            self.base.fillHistogram(hist, rows, lhs, &mut dupes)?;
        }
        Ok(())
    }
}
