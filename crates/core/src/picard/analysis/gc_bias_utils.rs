//! Port of `picard/analysis/GcBiasUtils.java` (owner: T12).

use ruhtsjdk::htsjdk::samtools::util::SequenceUtil;

/// Picard leaves index zero and the last window starts at their initial
/// value, and excludes windows with more than four no-calls.
pub(super) fn windows(bases: &[u8], width: usize, mut emit: impl FnMut(usize, i8)) {
    let mut gc = 0i32;
    let mut ns = 0i32;
    // Classify with HTSJDK once for each byte, including ambiguity codes
    // and the '.' no-call. Both ends of the sliding window reuse the table.
    let classes: [(i32, i32); 256] = std::array::from_fn(|i| {
        let x = i as u8;
        let gc = SequenceUtil::basesEqual(x, b'G') || SequenceUtil::basesEqual(x, b'C');
        (
            i32::from(gc),
            i32::from(!gc && SequenceUtil::basesEqual(x, b'N')),
        )
    });
    for i in 1..bases.len().saturating_sub(width) {
        if i == 1 {
            for &x in &bases[i..i + width] {
                let (g, n) = classes[x as usize];
                gc += g;
                ns += n;
            }
        } else {
            let enter = classes[bases[i + width - 1] as usize];
            let leave = classes[bases[i - 1] as usize];
            gc += enter.0 - leave.0;
            ns += enter.1 - leave.1;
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
