//! DLAMRG, Reference-LAPACK/lapack 6ec7f2bc4ecf. See LICENSE.txt.

/// Merge two adjacent sorted runs by returning a one-based permutation.
/// Each stride is +1 for an ascending run or -1 for a descending run.
/// The first run wins ties, including ties between positive and negative zero.
pub fn dlamrg(
    n1: usize,
    n2: usize,
    a: &[f64],
    dtrd1: i32,
    dtrd2: i32,
    index: &mut [usize],
) -> Result<(), &'static str> {
    let n = n1
        .checked_add(n2)
        .filter(|&n| n <= i32::MAX as usize)
        .ok_or("DLAMRG length exceeds the LAPACK integer range.")?;
    if a.len() < n || index.len() < n {
        return Err("DLAMRG requires N1 + N2 entries in A and INDEX.");
    }
    if !matches!(dtrd1, 1 | -1) || !matches!(dtrd2, 1 | -1) {
        return Err("DLAMRG requires strides of 1 or -1.");
    }
    let mut ind1 = if dtrd1 > 0 { 1 } else { n1 };
    let mut ind2 = if dtrd2 > 0 { n1 + 1 } else { n };
    let (mut left, mut right) = (n1, n2);
    for entry in &mut index[..n] {
        if left != 0 && (right == 0 || a[ind1 - 1] <= a[ind2 - 1]) {
            *entry = ind1;
            if dtrd1 > 0 {
                ind1 += 1;
            } else {
                ind1 -= 1;
            }
            left -= 1;
        } else {
            *entry = ind2;
            if dtrd2 > 0 {
                ind2 += 1;
            } else {
                ind2 -= 1;
            }
            right -= 1;
        }
    }
    Ok(())
}
