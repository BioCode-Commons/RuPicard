//! Port of `picard/util/SingleBarcodeDistanceMetric.java` (owner: T33C).

use super::clipping_utility::bases_equal;
use crate::helpers::exceptions::error;
use ruhtsjdk::htsjdk::samtools::util::SequenceUtil;
use rupicard_jdk::java::lang::throwable::{JResult, JavaException};
use std::borrow::Cow;

#[derive(Debug)]
pub struct SingleBarcodeDistanceMetric<'a> {
    barcode_bases: &'a [u8],
    read_bases: &'a [u8],
    read_qualities: Option<&'a [u8]>,
    minimum_base_quality: i32,
    maximal_interesting_distance: i32,
}

fn bounds(index: usize, length: usize) -> JavaException {
    error(
        "java.lang.ArrayIndexOutOfBoundsException",
        format!("Index {index} out of bounds for length {length}"),
    )
}

impl<'a> SingleBarcodeDistanceMetric<'a> {
    // Equivalence: EQP-READ-VALUES
    pub fn new(
        barcode_bases: &'a [u8],
        read_bases: &'a [u8],
        read_qualities: Option<&'a [u8]>,
        minimum_base_quality: i32,
        maximal_interesting_distance: i32,
    ) -> Self {
        Self {
            barcode_bases,
            read_bases,
            read_qualities,
            minimum_base_quality,
            maximal_interesting_distance,
        }
    }

    // Equivalence: EQP-BARCODE-DISTANCE
    /// Picard stops as soon as the count is greater than the limit. This counts
    /// all bases at once and then returns the same number.
    pub fn hamming_distance(&self) -> JResult<i32> {
        let limit = self.maximal_interesting_distance;
        if limit < 0 {
            return Ok(0);
        }
        // No count is greater than the largest limit.
        let most = limit.saturating_add(1);
        let n = self.barcode_bases.len().min(self.read_bases.len());
        let bases = self.barcode_bases.iter().zip(self.read_bases);
        let unequal = |(&expected, &actual)| !bases_equal(expected, actual);
        let called = |&(_, actual): &(&u8, &u8)| !SequenceUtil::isNoCall(*actual);
        let Some(qualities) = self.read_qualities else {
            let count = bases.filter(called).filter(|&pair| unequal(pair)).count() as i32;
            return Ok(count.min(most));
        };
        let low = |&quality: &u8| i32::from(quality as i8) < self.minimum_base_quality;
        let scored = bases.clone().zip(qualities);
        let count = scored
            .filter(|(pair, quality)| called(pair) & (unequal(*pair) | low(quality)))
            .count() as i32;
        let mut mismatches = count.min(most);
        // A short quality array only fails on a matching, called base.
        for (i, pair) in bases.enumerate().take(n).skip(qualities.len()) {
            if mismatches > limit {
                break;
            }
            if called(&pair) {
                if !unequal(pair) {
                    return Err(bounds(i, qualities.len()));
                }
                mismatches += 1;
            }
        }
        Ok(mismatches)
    }

    /// Picard retains this spelling for callers using its deprecated API.
    pub fn leniant_hamming_distance(&self) -> JResult<i32> {
        self.lenient_hamming_distance()
    }

    pub fn lenient_hamming_distance(&self) -> JResult<i32> {
        let mut mismatches = 0;
        for (&expected, &actual) in self.barcode_bases.iter().zip(&*self.mask_if_any_smaller()?) {
            if mismatches > self.maximal_interesting_distance {
                break;
            }
            if !SequenceUtil::isNoCall(actual) && !bases_equal(expected, actual) {
                mismatches += 1;
            }
        }
        Ok(mismatches)
    }

    fn any_smaller(values: Option<&[u8]>, min_value: i32) -> bool {
        values.is_some_and(|v| v.iter().any(|&q| i32::from(q as i8) < min_value))
    }

    /// The read itself unless a base has a low quality.
    fn mask_if_any_smaller(&self) -> JResult<Cow<'a, [u8]>> {
        if !Self::any_smaller(self.read_qualities, self.minimum_base_quality) {
            return Ok(Cow::Borrowed(self.read_bases));
        }
        let mut masked = self.read_bases.to_vec();
        let length = masked.len();
        for (i, &q) in self.read_qualities.unwrap_or_default().iter().enumerate() {
            if i32::from(q as i8) < self.minimum_base_quality {
                *masked.get_mut(i).ok_or_else(|| bounds(i, length))? = b'.';
            }
        }
        Ok(Cow::Owned(masked))
    }

    /// Banded edit distance with free initial gaps on the reversed inputs.
    /// The two cost rows keep the original signed Java arithmetic at the edges.
    pub fn free_distance(&self) -> JResult<i32> {
        let barcode = self.barcode_bases;
        let n = barcode.len();
        let read_len = self.read_bases.len();
        if n != read_len {
            return Err(error(
                "java.lang.IllegalArgumentException",
                format!(
                    "This version of freeDistance is specifically made for comparing strings of equal length. found {n} and {read_len}."
                ),
            ));
        }
        if n == 0 {
            return Ok(0);
        }
        let masked = self.mask_if_any_smaller()?;
        // Traverse both arrays backwards, as in SequenceUtil.reverseQualities,
        // without mutating the arrays shared with the caller.
        let limit = self.maximal_interesting_distance;
        let columns = i32::try_from(n)
            .ok()
            .and_then(|x| x.checked_add(1))
            .ok_or_else(|| error("java.lang.NegativeArraySizeException", i32::MIN.to_string()))?;
        let boundary = (columns - 1).min(limit) + 1;
        if boundary < 0 {
            // Arrays.fill(previousCost, boundary, previousCost.length, MAX_VALUE).
            return Err(error(
                "java.lang.ArrayIndexOutOfBoundsException",
                format!("Array index out of range: {boundary}"),
            ));
        }
        let mut previous = vec![i32::MAX; n + 1];
        let mut cost = vec![i32::MAX; n + 1];
        previous[..boundary as usize].fill(0);
        let mut reversed_read = masked.iter().rev();
        for j in 1..columns {
            let read_j = *reversed_read
                .next()
                .ok_or_else(|| bounds(j as usize - 1, masked.len()))?;
            cost[0] = 0;
            let min = j.wrapping_sub(limit).max(1);
            let max = if j > i32::MAX.wrapping_sub(limit) {
                columns - 1
            } else {
                j.wrapping_add(limit).min(columns - 1)
            };
            if min > 1 {
                cost[(min - 1) as usize] = i32::MAX.wrapping_sub(limit);
            }
            let mut min_cost = i32::MAX;
            for i in min..=max {
                let k = i as usize;
                // FREE compares raw bytes, unlike both Hamming variants.
                cost[k] = if barcode[n - k] == read_j || SequenceUtil::isNoCall(read_j) {
                    previous[k - 1]
                } else {
                    previous[k - 1]
                        .min(cost[k - 1])
                        .min(previous[k])
                        .wrapping_add(1)
                };
                min_cost = min_cost.min(cost[k].wrapping_add((i - j).abs()));
            }
            if min_cost > limit {
                return Ok(limit.wrapping_add(1));
            }
            std::mem::swap(&mut previous, &mut cost);
        }
        Ok(if previous[n] > limit {
            limit.wrapping_add(1)
        } else {
            previous[n]
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The loop of SingleBarcodeDistanceMetric.hammingDistance.
    fn reference(
        q: Option<&[u8]>,
        barcode: &[u8],
        read: &[u8],
        min: i32,
        limit: i32,
    ) -> Option<i32> {
        let mut mismatches = 0;
        for (i, (&b, &r)) in barcode.iter().zip(read).enumerate() {
            if mismatches > limit {
                break;
            }
            if SequenceUtil::isNoCall(r) {
                continue;
            }
            if !SequenceUtil::basesEqual(b, r) {
                mismatches += 1;
            } else if let Some(q) = q
                && i32::from(*q.get(i)? as i8) < min
            {
                mismatches += 1;
            }
        }
        Some(mismatches)
    }

    #[test]
    fn hamming_distance_stops_and_fails_like_the_loop() {
        let mut state = 7_u32;
        let mut random = |n: usize| {
            state = state.wrapping_mul(1_103_515_245).wrapping_add(12345);
            (state >> 16) as usize % n
        };
        for _ in 0..20_000 {
            let mut text = |n: usize, letters: &[u8]| -> Vec<u8> {
                (0..n).map(|_| letters[random(letters.len())]).collect()
            };
            let (barcode, read) = (text(6, b"AACc"), text(6, b"AACaN."));
            let qualities = text(8, &[2, 20, 30, 255]);
            let length = random(9);
            let (barcode, read) = (&barcode[..random(7)], &read[..random(7)]);
            let limit = match random(8) {
                6 => i32::MAX - 1,
                7 => i32::MAX,
                small => small as i32 - 1,
            };
            let scores = (length < 8).then(|| &qualities[..length]);
            let metric = SingleBarcodeDistanceMetric::new(barcode, read, scores, 20, limit);
            assert_eq!(
                metric.hamming_distance().ok(),
                reference(scores, barcode, read, 20, limit)
            );
        }
    }
}
