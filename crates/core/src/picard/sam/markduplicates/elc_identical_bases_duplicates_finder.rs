//! Port of `picard/sam/markduplicates/ElcIdenticalBasesDuplicatesFinder.java` (owner: T16).
#![allow(non_snake_case)]
use super::elc_duplicates_finder::{DuplicateSearch, ElcDuplicatesFinder, Groups, bounds};
use super::estimate_library_complexity::PairedReadSequence;
use super::util::optical_duplicate_finder::OpticalDuplicateFinder;
use crate::helpers::exceptions::without_message;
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
                return Err(without_message("java.lang.ClassCastException"));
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
            // Picard compares the number of errors after each of them. It only grows, and without
            // an error the pairs match even if the limit is negative.
            for (x, y) in a[mate][start..stop]
                .chunks(16)
                .zip(b[mate][start..stop].chunks(16))
            {
                errors = errors.wrapping_add(different(x, y));
                if errors > max_errors.max(0) {
                    return Ok(false);
                }
            }
        }
        Ok(true)
    }
}
/// The number of places where two reads differ.
fn different(a: &[u8], b: &[u8]) -> i32 {
    a.iter().zip(b).map(|(x, y)| i32::from(x != y)).sum()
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

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn errors_are_limited_like_one_by_one() {
        let mut random = 9_u32;
        let mut below = |n: u32| {
            random = random.wrapping_mul(1_103_515_245).wrapping_add(12345);
            (random >> 16) % n
        };
        let mut matching = 0;
        for round in 0..20_000 {
            let mut left = [Vec::new(), Vec::new()];
            let mut right = left.clone();
            let share = [2, 20, 60][round % 3];
            for (a, b) in left.iter_mut().zip(&mut right) {
                for _ in 0..below(70) {
                    a.push(b"ACGT"[below(4) as usize]);
                    b.push(if below(share) == 0 {
                        b'N'
                    } else {
                        a[a.len() - 1]
                    });
                }
                b.truncate(b.len() - (below(3) as usize).min(b.len()));
            }
            let rate = [-0.5, 0.0, 0.03, 0.1, 1.0][below(5) as usize];
            let (limit, prefix) = ([0, 20][below(2) as usize], 1 + below(6) as i32);
            let pair = |bases: &[Vec<u8>; 2]| {
                PairedReadSequence::new(bases.clone().map(Some), Some([0; 3]))
            };
            let finder = ElcIdenticalBasesDuplicatesFinder::new(rate, limit, prefix, false, None);
            let found = finder.matches(&pair(&left), &pair(&right), rate, true);
            // Picard's loop.
            let length = |i: usize| {
                let n = left[i].len().min(right[i].len()) as i32;
                if limit > 0 { n.min(limit) } else { n }
            };
            let most = (f64::from(length(0) + length(1)) * rate).floor() as i32;
            let mut errors = 0;
            let mut expected = true;
            'pair: for mate in 0..2 {
                for i in prefix as usize..length(mate).max(prefix) as usize {
                    if left[mate][i] != right[mate][i] {
                        errors += 1;
                        if errors > most {
                            expected = false;
                            break 'pair;
                        }
                    }
                }
            }
            assert_eq!(
                found.unwrap(),
                expected,
                "{left:?} {right:?} {rate} {limit} {prefix}"
            );
            matching += usize::from(expected);
        }
        assert!((4_000..16_000).contains(&matching), "{matching}");
    }
}
