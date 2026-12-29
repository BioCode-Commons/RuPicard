//! Port of picard/analysis/HistogramGenerator.java.
#![allow(non_snake_case)]

use super::single_pass_sam_program::ReadError;
use crate::helpers::exceptions::{bounds, error, null, record_error};
use ruhtsjdk::htsjdk::samtools::{
    SAMRecord,
    util::{Histogram, QualityUtil},
};
pub use rupicard_jdk::java::lang::throwable::{JResult, JavaException};
use std::ops::{Deref, DerefMut};

// Keep the two command-level generators compact when held inline by the
// multiple-metrics collector. Each generator has its own independent arrays.
#[derive(Clone, Default)]
pub struct HistogramGenerator(Box<CycleArrays>);

#[derive(Clone)]
pub struct CycleArrays {
    pub useOriginalQualities: bool,
    pub maxLengthSoFar: i32,
    pub firstReadTotalsByCycle: Vec<f64>,
    pub firstReadTotalProbsByCycle: Vec<f64>,
    pub firstReadCountsByCycle: Vec<i64>,
    pub secondReadTotalsByCycle: Vec<f64>,
    pub secondReadTotalProbsByCycle: Vec<f64>,
    pub secondReadCountsByCycle: Vec<i64>,
    pub recordsCount: i32,
    pub skipBases: i32,
    pub minimalCount: i32,
}
impl Default for CycleArrays {
    fn default() -> Self {
        Self {
            useOriginalQualities: false,
            maxLengthSoFar: 0,
            firstReadTotalsByCycle: vec![],
            firstReadTotalProbsByCycle: vec![],
            firstReadCountsByCycle: vec![],
            secondReadTotalsByCycle: vec![],
            secondReadTotalProbsByCycle: vec![],
            secondReadCountsByCycle: vec![],
            recordsCount: 0,
            skipBases: 10,
            minimalCount: 25,
        }
    }
}
impl Deref for HistogramGenerator {
    type Target = CycleArrays;
    fn deref(&self) -> &Self::Target {
        &self.0
    }
}
impl DerefMut for HistogramGenerator {
    fn deref_mut(&mut self) -> &mut Self::Target {
        &mut self.0
    }
}
fn value<T: Copy>(xs: &[T], index: usize) -> JResult<T> {
    xs.get(index)
        .copied()
        .ok_or_else(|| bounds(index as i32, xs.len()))
}
fn slot<T>(xs: &mut [T], index: usize) -> JResult<&mut T> {
    let len = xs.len();
    xs.get_mut(index).ok_or_else(|| bounds(index as i32, len))
}
fn probability(score: i32) -> JResult<f64> {
    QualityUtil::getErrorProbabilityFromPhredScore(score)
        .map_err(|s| error("java.lang.ArrayIndexOutOfBoundsException", s))
}
fn copied<T: Clone>(xs: Option<&[T]>, name: &str, kind: char) -> JResult<Vec<T>> {
    Ok(xs
        .ok_or_else(|| {
            null(format!(
                r#"Cannot invoke "[{kind}.clone()" because "{name}" is null"#
            ))
        })?
        .to_vec())
}
fn unbox_double(value: Option<f64>) -> JResult<f64> {
    value.ok_or_else(||null(r#"Cannot invoke "java.lang.Double.doubleValue()" because the return value of "java.util.List.get(int)" is null"#))
}

impl HistogramGenerator {
    pub fn new(useOriginalQualities: bool) -> Self {
        Self(Box::new(CycleArrays {
            useOriginalQualities,
            ..CycleArrays::default()
        }))
    }

    pub fn with_arrays(
        firstReadTotalsByCycle: Option<&[f64]>,
        firstReadTotalProbsByCycle: Option<&[f64]>,
        firstReadCountsByCycle: Option<&[i64]>,
        secondReadTotalsByCycle: Option<&[f64]>,
        secondReadTotalProbsByCycle: Option<&[f64]>,
        secondReadCountsByCycle: Option<&[i64]>,
        nRecords: i32,
    ) -> JResult<Self> {
        // The clone order determines which null argument fails first. The
        // Java constructor deliberately leaves maxLengthSoFar at zero.
        Ok(Self(Box::new(CycleArrays {
            firstReadCountsByCycle: copied(firstReadCountsByCycle, "firstReadCountsByCycle", 'J')?,
            firstReadTotalsByCycle: copied(firstReadTotalsByCycle, "firstReadTotalsByCycle", 'D')?,
            firstReadTotalProbsByCycle: copied(
                firstReadTotalProbsByCycle,
                "firstReadTotalProbsByCycle",
                'D',
            )?,
            secondReadCountsByCycle: copied(
                secondReadCountsByCycle,
                "secondReadCountsByCycle",
                'J',
            )?,
            secondReadTotalsByCycle: copied(
                secondReadTotalsByCycle,
                "secondReadTotalsByCycle",
                'D',
            )?,
            secondReadTotalProbsByCycle: copied(
                secondReadTotalProbsByCycle,
                "secondReadTotalProbsByCycle",
                'D',
            )?,
            recordsCount: nRecords,
            ..CycleArrays::default()
        })))
    }

    pub fn addRecord(&mut self, rec: &SAMRecord) -> JResult<()> {
        self.add_record_nullable(Some(rec))
    }

    pub fn add_record_nullable(&mut self, rec: Option<&SAMRecord>) -> JResult<()> {
        let rec = rec.ok_or_else(|| {
            let method = if self.useOriginalQualities {
                "getOriginalBaseQualities"
            } else {
                "getBaseQualities"
            };
            null(format!(
                r#"Cannot invoke "htsjdk.samtools.SAMRecord.{method}()" because "rec" is null"#
            ))
        })?;
        self.record_qualities::<false>(rec)
    }

    /// `addRecord`. With `MEAN_ONLY` the sums of error probabilities are not updated. Only
    /// MeanQualityByCycle uses this, on two generators of its own, and it reads only
    /// `getMeanQualityHistogram` and `isEmpty`, which do not depend on these sums.
    pub(super) fn record_qualities<const MEAN_ONLY: bool>(
        &mut self,
        rec: &SAMRecord,
    ) -> JResult<()> {
        let original;
        let quals = if self.useOriginalQualities {
            original = rec.getOriginalBaseQualities().map_err(record_error)?;
            original.as_deref()
        } else {
            rec.tryGetBaseQualities().map_err(record_error)?
        };
        let Some(quals) = quals else { return Ok(()) };
        self.add::<MEAN_ONLY>(rec, quals).map_err(|e| match e {
            ReadError::Record(e) => record_error(e),
            ReadError::Bounds(i, n) => bounds(i, n),
        })
    }

    // Equivalence: EQP-MEAN-QUALITY
    /// Existing collectors select the quality stream before calling add.
    fn add<const MEAN_ONLY: bool>(
        &mut self,
        rec: &SAMRecord,
        qualities: &[u8],
    ) -> Result<(), ReadError> {
        self.recordsCount = self.recordsCount.wrapping_add(1);
        let len = qualities.len();
        let reverse = rec.getReadNegativeStrandFlag();
        self.ensureArraysBigEnough((len as i32).wrapping_add(1))
            .map_err(|_| ReadError::Bounds(len as i32, i32::MAX as usize))?;
        let second = len != 0 && rec.getReadPairedFlag() && rec.getSecondOfPairFlag()?;
        let a = &mut *self.0;
        let (totals, probs, counts) = if second {
            (
                &mut a.secondReadTotalsByCycle,
                &mut a.secondReadTotalProbsByCycle,
                &mut a.secondReadCountsByCycle,
            )
        } else {
            (
                &mut a.firstReadTotalsByCycle,
                &mut a.firstReadTotalProbsByCycle,
                &mut a.firstReadCountsByCycle,
            )
        };
        if MEAN_ONLY
            && len < totals.len()
            && len < probs.len()
            && len < counts.len()
            && qualities.iter().copied().max().unwrap_or(0) <= 100
        {
            // Under these conditions no array access of the loop below can fail: 100 is the last
            // index of the table of error probabilities, and a negative byte is above 127 here.
            // Each cycle occurs once per read, so its sum gets the same terms in the same order.
            let sums = &mut totals[1..=len];
            let hits = &mut counts[1..=len];
            if reverse {
                for (sum, &q) in sums.iter_mut().zip(qualities.iter().rev()) {
                    *sum += f64::from(q);
                }
            } else {
                for (sum, &q) in sums.iter_mut().zip(qualities) {
                    *sum += f64::from(q);
                }
            }
            for hit in hits {
                *hit = hit.wrapping_add(1);
            }
            return Ok(());
        }
        for (i, &q) in qualities.iter().enumerate() {
            let cycle = if reverse { len - i } else { i + 1 };
            let score = i32::from(q as i8);
            let fail = |len| ReadError::Bounds(cycle as i32, len);
            let n = totals.len();
            *totals.get_mut(cycle).ok_or_else(|| fail(n))? += f64::from(score);
            let n = probs.len();
            let p = probs.get_mut(cycle).ok_or_else(|| fail(n))?;
            *p += QualityUtil::getErrorProbabilityFromPhredScore(score)
                .map_err(|_| ReadError::Bounds(score, 101))?;
            let n = counts.len();
            let count = counts.get_mut(cycle).ok_or_else(|| fail(n))?;
            *count = count.wrapping_add(1);
        }
        Ok(())
    }

    pub fn addOtherHistogramGenerator(&mut self, other: Option<&Self>) -> JResult<()> {
        let Some(other) = other else { return Ok(()) };
        self.ensureArraysBigEnough(other.maxLengthSoFar)?;
        for i in 0..self.maxLengthSoFar as usize {
            // The six operations can fail independently. Preserve all writes
            // before an out-of-bounds access in a shorter source histogram.
            let first = slot(&mut self.firstReadCountsByCycle, i)?;
            *first = first.wrapping_add(value(&other.firstReadCountsByCycle, i)?);
            let second = slot(&mut self.secondReadCountsByCycle, i)?;
            *second = second.wrapping_add(value(&other.secondReadCountsByCycle, i)?);
            *slot(&mut self.firstReadTotalsByCycle, i)? += value(&other.firstReadTotalsByCycle, i)?;
            *slot(&mut self.secondReadTotalsByCycle, i)? +=
                value(&other.secondReadTotalsByCycle, i)?;
            *slot(&mut self.firstReadTotalProbsByCycle, i)? +=
                value(&other.firstReadTotalProbsByCycle, i)?;
            *slot(&mut self.secondReadTotalProbsByCycle, i)? +=
                value(&other.secondReadTotalProbsByCycle, i)?;
        }
        self.recordsCount = self.recordsCount.wrapping_add(other.recordsCount);
        Ok(())
    }

    pub fn calculateLQ(
        &self,
        threshold: i32,
        readInPair: i32,
        spanningWindowLength: i32,
    ) -> JResult<i32> {
        let threshold = probability(threshold)?;
        let (accumulator, counts) = if readInPair == 1 {
            (
                &self.firstReadTotalProbsByCycle,
                &self.firstReadCountsByCycle,
            )
        } else {
            (
                &self.secondReadTotalProbsByCycle,
                &self.secondReadCountsByCycle,
            )
        };
        let mut result = Vec::new();
        let mut weights = Vec::new();
        for (i, &v) in accumulator.iter().enumerate().skip(self.skipBases as usize) {
            let count = value(counts, i)?;
            if count < i64::from(self.minimalCount) {
                break;
            }
            result.push(Some(v / count as f64));
            weights.push(Some(count));
        }
        self.applySpanningWindowMean(Some(&mut result), Some(&weights), spanningWindowLength)?;
        self.longestHighQuality(Some(&result), threshold)
    }

    #[doc(hidden)]
    pub fn applySpanningWindowMean(
        &self,
        vector: Option<&mut [Option<f64>]>,
        weights: Option<&[Option<i64>]>,
        spanLength: i32,
    ) -> JResult<()> {
        let vector = vector.ok_or_else(|| {
            null(r#"Cannot invoke "java.util.Collection.toArray()" because "<parameter1>" is null"#)
        })?;
        let tmp = vector.to_vec();
        for (i, out) in vector.iter_mut().enumerate() {
            let i = i as i32;
            let start = i.wrapping_sub(spanLength).max(0);
            let end = i
                .wrapping_add(spanLength)
                .wrapping_add(1)
                .min(tmp.len() as i32);
            let mut error_sum = 0.;
            let mut weight = 0i64;
            for j in start..end {
                let v = unbox_double(tmp[j as usize])?;
                let weights = weights.ok_or_else(|| {
                    null(r#"Cannot invoke "java.util.List.get(int)" because "weights" is null"#)
                })?;
                let w=weights.get(j as usize).ok_or_else(||error("java.lang.IndexOutOfBoundsException",format!("Index {j} out of bounds for length {}",weights.len())))?
                    .ok_or_else(||null(r#"Cannot invoke "java.lang.Long.longValue()" because the return value of "java.util.List.get(int)" is null"#))?;
                error_sum += v * (w as f64);
                weight = weight.wrapping_add(w);
            }
            *out = Some(error_sum / weight as f64);
        }
        Ok(())
    }

    #[doc(hidden)]
    pub fn longestHighQuality(
        &self,
        averageErrorProbabilities: Option<&[Option<f64>]>,
        errorProbThreshold: f64,
    ) -> JResult<i32> {
        let data=averageErrorProbabilities.ok_or_else(||null(r#"Cannot invoke "java.util.List.size()" because "averageErrorProbabilities" is null"#))?;
        let (mut current, mut best) = (0, 0);
        for &v in data {
            if unbox_double(v)? <= errorProbThreshold {
                current += 1;
                best = best.max(current);
            } else {
                current = 0;
            }
        }
        Ok(best)
    }

    pub fn isEmpty(&self) -> bool {
        self.maxLengthSoFar == 0
    }

    #[doc(hidden)]
    pub fn ensureArraysBigEnough(&mut self, length: i32) -> JResult<()> {
        if length > self.maxLengthSoFar {
            if length > i32::MAX - 2 {
                return Err(error(
                    "java.lang.OutOfMemoryError",
                    "Requested array size exceeds VM limit",
                ));
            }
            let n = length as usize;
            self.firstReadTotalsByCycle.resize(n, 0.);
            self.firstReadTotalProbsByCycle.resize(n, 0.);
            self.firstReadCountsByCycle.resize(n, 0);
            self.secondReadTotalsByCycle.resize(n, 0.);
            self.secondReadTotalProbsByCycle.resize(n, 0.);
            self.secondReadCountsByCycle.resize(n, 0);
            self.maxLengthSoFar = length;
        }
        Ok(())
    }

    pub fn getMeanQualityHistogram(&self) -> JResult<Histogram<i32>> {
        self.histogram(false)
    }
    pub fn getMeanErrorProbHistogram(&self) -> JResult<Histogram<i32>> {
        self.histogram(true)
    }

    fn histogram(&self, probabilities: bool) -> JResult<Histogram<i32>> {
        let label = match (self.useOriginalQualities, probabilities) {
            (true, true) => "MEAN_ORIGINAL_ERROR_PROB",
            (true, false) => "MEAN_ORIGINAL_QUALITY",
            (false, true) => "MEAN_ERROR_PROB",
            (false, false) => "MEAN_QUALITY",
        };
        let mut h = Histogram::withLabels("CYCLE", label);
        let mut first = 0;
        for (i, &total) in self.firstReadTotalsByCycle.iter().enumerate() {
            if total > 0.0 {
                let v = if probabilities {
                    value(&self.firstReadTotalProbsByCycle, i)?
                } else {
                    total
                };
                h.incrementBy(i as i32, v / value(&self.firstReadCountsByCycle, i)? as f64);
                first = i as i32;
            }
        }
        for (i, &total) in self.secondReadTotalsByCycle.iter().enumerate() {
            let count = value(&self.secondReadCountsByCycle, i)?;
            if count > 0 {
                let v = if probabilities {
                    value(&self.secondReadTotalProbsByCycle, i)?
                } else {
                    total
                };
                h.incrementBy(first.wrapping_add(i as i32), v / count as f64);
            }
        }
        Ok(h)
    }
}

#[cfg(test)]
#[test]
fn the_sums_of_whole_reads_are_those_of_the_general_loop() {
    let mut state = 7u32;
    let mut random = |n: u32| {
        state = state.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
        (state >> 8) % n
    };
    let (mut fast, mut general) = (
        HistogramGenerator::new(false),
        HistogramGenerator::new(false),
    );
    for round in 0..3000 {
        let mut rec = SAMRecord::new(None);
        rec.setFlags([0, 0x10, 0x41, 0x51, 0x81, 0x91][random(6) as usize]);
        // Now and then a quality without an error probability, or a negative one.
        let limit = if round % 50 == 49 { 256 } else { 101 };
        let len = random(300);
        rec.setBaseQualities((0..len).map(|_| random(limit) as u8).collect::<Vec<_>>());
        let a = fast
            .record_qualities::<true>(&rec)
            .map_err(|e| e.to_string());
        let b = general
            .record_qualities::<false>(&rec)
            .map_err(|e| e.to_string());
        assert_eq!(a, b);
        assert_eq!(fast.recordsCount, general.recordsCount);
        assert_eq!(fast.firstReadCountsByCycle, general.firstReadCountsByCycle);
        assert_eq!(
            fast.secondReadCountsByCycle,
            general.secondReadCountsByCycle
        );
        let bits = |v: &[f64]| v.iter().map(|x| x.to_bits()).collect::<Vec<_>>();
        assert_eq!(
            bits(&fast.firstReadTotalsByCycle),
            bits(&general.firstReadTotalsByCycle)
        );
        assert_eq!(
            bits(&fast.secondReadTotalsByCycle),
            bits(&general.secondReadTotalsByCycle)
        );
        assert_eq!(fast.isEmpty(), general.isEmpty());
    }
}
