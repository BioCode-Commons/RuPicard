//! Port of picard/analysis/GcBiasUtils.java.
#![allow(non_snake_case)]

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

fn error(class: &'static str, message: impl Into<String>) -> JavaException {
    JavaException {
        class,
        message: Some(message.into().into()),
    }
}

fn null(message: &str) -> JavaException {
    error("java.lang.NullPointerException", message)
}

fn bounds(index: i32, length: usize) -> JavaException {
    error(
        "java.lang.ArrayIndexOutOfBoundsException",
        format!("Index {index} out of bounds for length {length}"),
    )
}

fn reference_error(e: SAMException) -> JavaException {
    JavaException {
        class: e.getClassName(),
        message: e.getMessage().map(Into::into),
    }
}

// HTSJDK 5.0.0's File overload reports these open errors differently from
// RuHTSJDK 8ff85f6. Preserve errors during nextSequence() unchanged.
fn open_error(e: SAMException, path: &Path) -> JavaException {
    if e.getClassName() == "htsjdk.samtools.SAMException"
        && let Some(message) = e.getMessage()
    {
        if message.starts_with("File is not a supported reference file type: ") {
            return error("java.lang.IllegalArgumentException", message);
        }
        if message == format!("Cannot open file: {}", path.display()) {
            return error(
                e.getClassName(),
                format!("Error opening file: {}", path.display()),
            );
        }
    }
    reference_error(e)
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
fn equal<const C: u8>(b: u8) -> bool {
    let table = &const { build_table(C) };
    table[b as usize]
}

#[inline]
fn gc(base: u8) -> bool {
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
            .map_err(|e| open_error(e, path))?;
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

fn visit(
    bases: &[u8],
    last: i32,
    width: i32,
    mut emit: impl FnMut(i32, i32) -> JResult<()>,
) -> JResult<()> {
    let mut state = CalculateGcState::default();
    for i in 1..last {
        let value = GcBiasUtils::calculateGc(bases, i, i.wrapping_add(width), &mut state)?;
        emit(i, value)?;
    }
    Ok(())
}

// The existing collector has already checked the width. Share the same
// sliding calculation while it streams bins into its two accumulators.
pub(super) fn windows(bases: &[u8], width: usize, mut emit: impl FnMut(usize, i8)) {
    if width == 0 || width >= bases.len() {
        return;
    }
    visit(
        bases,
        (bases.len() - width) as i32,
        width as i32,
        |i, bin| {
            emit(i as usize, bin as i8);
            Ok(())
        },
    )
    .expect("validated collector window");
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn cached_base_comparisons_match_every_htsjdk_input_byte() {
        for b in u8::MIN..=u8::MAX {
            assert_eq!(equal::<b'C'>(b), SequenceUtil::basesEqual(b, b'C'));
            assert_eq!(equal::<b'G'>(b), SequenceUtil::basesEqual(b, b'G'));
            assert_eq!(equal::<b'N'>(b), SequenceUtil::basesEqual(b, b'N'));
        }
    }
}
