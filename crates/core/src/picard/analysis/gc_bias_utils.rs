//! Port of `picard/analysis/GcBiasUtils.java` (owner: T12).

use ruhtsjdk::htsjdk::samtools::util::SequenceUtil;

/// Picard leaves index zero and the last window starts at their initial
/// value, and excludes windows with more than four no-calls.
pub(super) fn windows(bases: &[u8], width: usize, mut emit: impl FnMut(usize, i8)) {
    let mut gc = 0i32;
    let mut ns = 0i32;
    let update = |x: u8, d: i32, gc: &mut i32, ns: &mut i32| {
        if SequenceUtil::basesEqual(x, b'G') || SequenceUtil::basesEqual(x, b'C') {
            *gc += d;
        } else if SequenceUtil::basesEqual(x, b'N') {
            *ns += d;
        }
    };
    for i in 1..bases.len().saturating_sub(width) {
        if i == 1 {
            for &x in &bases[i..i + width] {
                update(x, 1, &mut gc, &mut ns);
            }
        } else {
            update(bases[i + width - 1], 1, &mut gc, &mut ns);
            update(bases[i - 1], -1, &mut gc, &mut ns);
        }
        emit(
            i,
            if ns > 4 {
                -1
            } else {
                (gc * 100 / width as i32) as i8
            },
        );
    }
}
