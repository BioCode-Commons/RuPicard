//! Port of `picard/util/SingleBarcodeDistanceMetric.java` (owner: T33C).

use std::cell::{Ref, RefCell};
use std::rc::Rc;

pub use crate::picard::illumina::parser::read_data::SharedBytes;
use ruhtsjdk::htsjdk::samtools::util::SequenceUtil;
use rupicard_jdk::java::lang::throwable::{JResult, JavaException};

#[derive(Debug)]
pub struct SingleBarcodeDistanceMetric {
    barcode_bases: Option<SharedBytes>,
    read_bases: Option<SharedBytes>,
    read_qualities: Option<SharedBytes>,
    minimum_base_quality: i32,
    maximal_interesting_distance: i32,
    masked_bases: Option<SharedBytes>,
}

fn exception(class: &'static str, message: String) -> JavaException {
    JavaException {
        class,
        message: Some(message.into()),
    }
}

fn bounds(index: usize, length: usize) -> JavaException {
    exception(
        "java.lang.ArrayIndexOutOfBoundsException",
        format!("Index {index} out of bounds for length {length}"),
    )
}

fn required<'a>(bases: Option<&'a SharedBytes>, name: &str) -> JResult<Ref<'a, Vec<u8>>> {
    bases.map(|array| array.borrow()).ok_or_else(|| {
        exception(
            "java.lang.NullPointerException",
            format!("Cannot read the array length because \"{name}\" is null"),
        )
    })
}

impl SingleBarcodeDistanceMetric {
    pub fn new(
        barcode_bases: Option<SharedBytes>,
        read_bases: Option<SharedBytes>,
        read_qualities: Option<SharedBytes>,
        minimum_base_quality: i32,
        maximal_interesting_distance: i32,
    ) -> JResult<Self> {
        let masked_bases = Self::mask_if_any_smaller(
            read_bases.as_ref(),
            read_qualities.as_ref(),
            minimum_base_quality,
        )?;
        Ok(Self {
            barcode_bases,
            read_bases,
            read_qualities,
            minimum_base_quality,
            maximal_interesting_distance,
            masked_bases,
        })
    }

    pub fn hamming_distance(&self) -> JResult<i32> {
        let barcode = required(self.barcode_bases.as_ref(), "this.barcodeBases")?;
        if barcode.is_empty() {
            return Ok(0);
        }
        let read = required(self.read_bases.as_ref(), "this.readBases")?;
        let qualities = self.read_qualities.as_ref().map(|q| q.borrow());
        let mut mismatches = 0;
        for (i, (&expected, &actual)) in barcode.iter().zip(read.iter()).enumerate() {
            if mismatches > self.maximal_interesting_distance {
                break;
            }
            if SequenceUtil::isNoCall(actual) {
                continue;
            }
            if !SequenceUtil::basesEqual(expected, actual) {
                mismatches += 1;
                continue;
            }
            // A short quality array can only fail on a matching, called base.
            if let Some(q) = &qualities {
                let score = *q.get(i).ok_or_else(|| bounds(i, q.len()))?;
                if i32::from(score as i8) < self.minimum_base_quality {
                    mismatches += 1;
                }
            }
        }
        Ok(mismatches)
    }

    /// Picard retains this spelling for callers using its deprecated API.
    pub fn leniant_hamming_distance(&self) -> JResult<i32> {
        self.lenient_hamming_distance()
    }

    pub fn lenient_hamming_distance(&self) -> JResult<i32> {
        let barcode = required(self.barcode_bases.as_ref(), "this.barcodeBases")?;
        if barcode.is_empty() {
            return Ok(0);
        }
        let masked = required(self.masked_bases.as_ref(), "this.maskedBases")?;
        let mut mismatches = 0;
        for (&expected, &actual) in barcode.iter().zip(masked.iter()) {
            if mismatches > self.maximal_interesting_distance {
                break;
            }
            if !SequenceUtil::isNoCall(actual) && !SequenceUtil::basesEqual(expected, actual) {
                mismatches += 1;
            }
        }
        Ok(mismatches)
    }

    fn any_smaller(values: Option<&[u8]>, min_value: i32) -> bool {
        values.is_some_and(|v| v.iter().any(|&q| i32::from(q as i8) < min_value))
    }

    /// Only the presence of a low-quality base takes a snapshot. Otherwise
    /// subsequent changes to the original read are visible through both views.
    fn mask_if_any_smaller(
        read_bases: Option<&SharedBytes>,
        read_qualities: Option<&SharedBytes>,
        minimum_base_quality: i32,
    ) -> JResult<Option<SharedBytes>> {
        let scores = read_qualities.map(|q| q.borrow());
        let values = scores.as_ref().map(|q| q.as_slice());
        if !Self::any_smaller(values, minimum_base_quality) {
            return Ok(read_bases.cloned());
        }
        let mut masked = required(read_bases, "readBases")?.clone();
        let length = masked.len();
        for (i, &q) in values.unwrap_or_default().iter().enumerate() {
            if i32::from(q as i8) < minimum_base_quality {
                *masked.get_mut(i).ok_or_else(|| bounds(i, length))? = b'.';
            }
        }
        Ok(Some(Rc::new(RefCell::new(masked))))
    }

    /// Banded edit distance with free initial gaps on the reversed inputs.
    /// The two cost rows keep the original signed Java arithmetic at the edges.
    pub fn free_distance(&self) -> JResult<i32> {
        let barcode = required(self.barcode_bases.as_ref(), "this.barcodeBases")?;
        let n = barcode.len();
        let read_len = required(self.read_bases.as_ref(), "this.readBases")?.len();
        if n != read_len {
            return Err(exception(
                "java.lang.IllegalArgumentException",
                format!(
                    "This version of freeDistance is specifically made for comparing strings of equal length. found {n} and {read_len}."
                ),
            ));
        }
        if n == 0 {
            return Ok(0);
        }
        let masked = required(self.masked_bases.as_ref(), "this.maskedBases")?;
        // Traverse both arrays backwards, as in SequenceUtil.reverseQualities,
        // without mutating the arrays shared with the caller.
        let limit = self.maximal_interesting_distance;
        let columns = i32::try_from(n)
            .ok()
            .and_then(|x| x.checked_add(1))
            .ok_or_else(|| {
                exception("java.lang.NegativeArraySizeException", i32::MIN.to_string())
            })?;
        let boundary = (columns - 1).min(limit) + 1;
        if boundary < 0 {
            // Arrays.fill(previousCost, boundary, previousCost.length, MAX_VALUE).
            return Err(exception(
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
