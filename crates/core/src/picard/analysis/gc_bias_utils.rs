//! Port of picard/analysis/GcBiasUtils.java.
#![allow(non_snake_case)]

use crate::helpers::exceptions::{bounds, error, null};
use ruhtsjdk::htsjdk::samtools::{
    SAMException,
    reference::ReferenceSequenceFileFactory,
    util::{SequenceUtil, StringUtil},
};
use rupicard_jdk::java::lang::throwable::{JResult, JavaException};
use std::path::Path;

pub struct GcBiasUtils;

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct CalculateGcState {
    pub init: bool,
    pub nCount: i32,
    pub gcCount: i32,
    pub priorBase: i8,
}

impl Default for CalculateGcState {
    fn default() -> Self {
        Self {
            init: true,
            nCount: 0,
            gcCount: 0,
            priorBase: 0,
        }
    }
}

fn reference_error(e: SAMException) -> JavaException {
    JavaException {
        class: e.getClassName(),
        message: e.getMessage().map(Into::into),
    }
}

// Compute the complete byte comparisons at compile time using the pinned
// HTSJDK implementation. In particular, '.' and 'n' still compare equal
// to N only in the branches where Picard calls basesEqual.
const fn build_table(c: u8) -> [bool; 256] {
    let mut table = [false; 256];
    let mut i = 0;
    while i < 256 {
        table[i] = SequenceUtil::basesEqual(i as u8, c);
        i += 1;
    }
    table
}

#[inline]
const fn equal<const C: u8>(b: u8) -> bool {
    let table = &const { build_table(C) };
    table[b as usize]
}

#[inline]
const fn gc(base: u8) -> bool {
    equal::<b'G'>(base) || equal::<b'C'>(base)
}

impl GcBiasUtils {
    #[inline]
    pub fn calculateGc(
        bases: &[u8],
        startIndex: i32,
        endIndex: i32,
        state: &mut CalculateGcState,
    ) -> JResult<i32> {
        Self::calculate_gc_nullable(Some(bases), startIndex, endIndex, Some(state))
    }

    #[inline]
    pub fn calculate_gc_nullable(
        bases: Option<&[u8]>,
        startIndex: i32,
        endIndex: i32,
        state: Option<&mut CalculateGcState>,
    ) -> JResult<i32> {
        let state =
            state.ok_or_else(|| null(r#"Cannot read field "init" because "state" is null"#))?;
        let at = |index: i32| -> JResult<u8> {
            let bases = bases.ok_or_else(|| {
                null(r#"Cannot load from byte/boolean array because "bases" is null"#)
            })?;
            bases
                .get(index as usize)
                .copied()
                .ok_or_else(|| bounds(index, bases.len()))
        };
        // Java mutates fields as it visits the bases. A failed access must
        // expose all earlier increments, even on the very first invocation.
        if state.init {
            state.init = false;
            state.gcCount = 0;
            state.nCount = 0;
            for i in startIndex..endIndex {
                let base = at(i)?;
                if gc(base) {
                    state.gcCount = state.gcCount.wrapping_add(1);
                } else if equal::<b'N'>(base) {
                    state.nCount = state.nCount.wrapping_add(1);
                }
            }
        } else {
            let newBase = at(endIndex.wrapping_sub(1))?;
            if gc(newBase) {
                state.gcCount = state.gcCount.wrapping_add(1);
            } else if newBase == b'N' {
                // Only this branch compares the literal upper-case byte.
                state.nCount = state.nCount.wrapping_add(1);
            }
            if gc(state.priorBase as u8) {
                state.gcCount = state.gcCount.wrapping_sub(1);
            } else if equal::<b'N'>(state.priorBase as u8) {
                state.nCount = state.nCount.wrapping_sub(1);
            }
        }
        state.priorBase = at(startIndex)? as i8;
        if state.nCount > 4 {
            return Ok(-1);
        }
        let width = endIndex.wrapping_sub(startIndex);
        if width == 0 {
            return Err(error("java.lang.ArithmeticException", "/ by zero"));
        }
        Ok(state.gcCount.wrapping_mul(100).wrapping_div(width))
    }

    pub fn calculateRefWindowsByGc(
        windows: i32,
        referenceSequence: &Path,
        windowSize: i32,
    ) -> JResult<Vec<i32>> {
        Self::calculate_ref_windows_by_gc_nullable(windows, Some(referenceSequence), windowSize)
    }

    pub fn calculate_ref_windows_by_gc_nullable(
        windows: i32,
        referenceSequence: Option<&Path>,
        windowSize: i32,
    ) -> JResult<Vec<i32>> {
        let path = referenceSequence.ok_or_else(|| {
            null(r#"Cannot invoke "java.nio.file.Path.toUri()" because "path" is null"#)
        })?;
        let mut file = ReferenceSequenceFileFactory::getReferenceSequenceFile(path)
            .map_err(reference_error)?;
        // Open the reference before allocating the array, as in Java.
        if windows < 0 {
            return Err(error(
                "java.lang.NegativeArraySizeException",
                windows.to_string(),
            ));
        }
        if windows > i32::MAX - 2 {
            return Err(error(
                "java.lang.OutOfMemoryError",
                "Requested array size exceeds VM limit",
            ));
        }
        let mut bins = vec![0i32; windows as usize];
        while let Some(mut reference) = file.nextSequence().map_err(reference_error)? {
            let bases = reference.getBasesMut();
            StringUtil::toUpperCaseInPlace(bases);
            let last = (bases.len() as i32).wrapping_sub(windowSize);
            visit(bases, last, windowSize, |_, bin| {
                if bin != -1 {
                    let value = bins
                        .get_mut(bin as usize)
                        .ok_or_else(|| bounds(bin, windows as usize))?;
                    *value = value.wrapping_add(1);
                }
                Ok(())
            })?;
        }
        Ok(bins)
    }

    pub fn calculateAllGcs(
        refBases: &[u8],
        lastWindowStart: i32,
        windowSize: i32,
    ) -> JResult<Vec<i8>> {
        Self::calculate_all_gcs_nullable(Some(refBases), lastWindowStart, windowSize)
    }

    pub fn calculate_all_gcs_nullable(
        refBases: Option<&[u8]>,
        lastWindowStart: i32,
        windowSize: i32,
    ) -> JResult<Vec<i8>> {
        let bases = refBases
            .ok_or_else(|| null(r#"Cannot read the array length because "refBases" is null"#))?;
        let len = bases.len() + 1;
        let mut values = vec![0; len];
        visit(bases, lastWindowStart, windowSize, |i, value| {
            *values.get_mut(i as usize).ok_or_else(|| bounds(i, len))? = value as i8;
            Ok(())
        })?;
        Ok(values)
    }
}

// Equivalence: EQP-GC-WINDOWS
/// `calculateGc` for the windows `[i, i + width)` with `i` in `1..last`, in this order.
///
/// If all these windows lie in the sequence and are at most `MAX_TABLE` bases wide, `slide`
/// does it with the same rules and without checks in the loop. No access of `calculateGc` can
/// then fail, and the divisor is not zero. In the other cases it is called for each window.
fn visit(
    bases: &[u8],
    last: i32,
    width: i32,
    mut emit: impl FnMut(i32, i32) -> JResult<()>,
) -> JResult<()> {
    const MAX_TABLE: i32 = 100_000;
    let end = i64::from(last) - 1 + i64::from(width);
    if last > 1 && (1..=MAX_TABLE).contains(&width) && end <= bases.len() as i64 {
        return slide(&bases[1..end as usize], width as usize, emit);
    }
    let mut state = CalculateGcState::default();
    for i in 1..last {
        let value = GcBiasUtils::calculateGc(bases, i, i.wrapping_add(width), &mut state)?;
        emit(i, value)?;
    }
    Ok(())
}

// Equivalence: EQP-GC-WINDOWS
/// The part of `visit` for `bases` that hold exactly the windows, the first at 0. It keeps the
/// counters of `CalculateGcState`. `gcCount` is the number of G and C in the window, since a base
/// adds and removes the same amount. `nCount` is not that for N, since a base that enters counts
/// only if it is the byte `N`, and the first window and a base that leaves use `basesEqual`.
fn slide(bases: &[u8], width: usize, mut emit: impl FnMut(i32, i32) -> JResult<()>) -> JResult<()> {
    let percent: Vec<i32> = (0..=width as i32)
        .map(|gc| gc * 100 / width as i32)
        .collect();
    let value = |gc: usize, n: i32| if n > 4 { -1 } else { percent[gc] };
    // Classify each byte once, preserving the precedence of GC over N.
    // Only the entering base below compares with a literal upper-case N.
    const COUNTS: [(bool, bool); 256] = {
        let mut counts = [(false, false); 256];
        let mut i = 0;
        while i < counts.len() {
            let base = i as u8;
            counts[i] = (gc(base), !gc(base) && equal::<b'N'>(base));
            i += 1;
        }
        counts
    };
    let is_gc = |base: u8| COUNTS[base as usize].0;
    let is_n = |base: u8| COUNTS[base as usize].1;
    let first = &bases[..width];
    let mut gc_count = first.iter().filter(|&&base| is_gc(base)).count();
    let mut n_count = first.iter().filter(|&&base| is_n(base)).count() as i32;
    emit(1, value(gc_count, n_count))?;
    for ((&entering, &leaving), i) in bases[width..].iter().zip(bases).zip(2..) {
        gc_count = gc_count + usize::from(is_gc(entering)) - usize::from(is_gc(leaving));
        n_count += i32::from(entering == b'N') - i32::from(is_n(leaving));
        emit(i, value(gc_count, n_count))?;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn sliding_windows_equal_calculate_gc_for_each_window() {
        let alphabet = b"ACGTNacgtn.RYSK=\x80";
        let mut seed = 1_u32;
        let mut random = |n: usize| {
            seed = seed.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
            (seed >> 8) as usize % n
        };
        for round in 0..3000 {
            let letters = if round % 2 == 0 { 5 } else { alphabet.len() };
            let bases: Vec<u8> = (0..random(60)).map(|_| alphabet[random(letters)]).collect();
            let width = random(20) as i32 - 1;
            let last = bases.len() as i32 - width + random(4) as i32 - 2;
            let mut expected = Vec::new();
            let mut state = CalculateGcState::default();
            let result = (1..last).try_for_each(|i| {
                expected.push((
                    i,
                    GcBiasUtils::calculateGc(&bases, i, i + width, &mut state)?,
                ));
                Ok(())
            });
            let mut seen = Vec::new();
            let actual = visit(&bases, last, width, |i, value| {
                seen.push((i, value));
                Ok(())
            });
            assert_eq!(seen, expected, "{bases:?} {last} {width}");
            assert_eq!(actual, result);
        }
    }

    #[test]
    fn sliding_counts_match_the_single_window_steps_for_every_byte() {
        let bases: Vec<_> = (0..=255).chain(0..=255).collect();
        for width in [1, 5, 100, 256] {
            let mut state = CalculateGcState::default();
            slide(&bases, width, |i, bin| {
                let start = i - 1;
                assert_eq!(
                    bin,
                    GcBiasUtils::calculateGc(&bases, start, start + width as i32, &mut state)?
                );
                Ok(())
            })
            .unwrap();
        }
    }

    #[test]
    fn cached_base_comparisons_match_every_htsjdk_input_byte() {
        for b in u8::MIN..=u8::MAX {
            assert_eq!(equal::<b'C'>(b), SequenceUtil::basesEqual(b, b'C'));
            assert_eq!(equal::<b'G'>(b), SequenceUtil::basesEqual(b, b'G'));
            assert_eq!(equal::<b'N'>(b), SequenceUtil::basesEqual(b, b'N'));
        }
    }
}
