//! DLASD0, upper bidiagonal divide-and-conquer with explicit vectors.
//! Reference-LAPACK/lapack 6ec7f2bc4ecf, SRC/dlasd0.f. See LICENSE.txt.
use crate::{
    dlasd1::{check_work, dlasd1},
    dlasdq::{check, dlasdq, solve},
    dlasdt::{DlasdTree, dlasdt},
};

/// Compute the SVD of an N-by-(N+SQRE) upper bidiagonal matrix. Initialize
/// U and VT as identity matrices. D is in merge order, before the final
/// selection in DBDSDC. IWORK holds 8*N integers and WORK holds 3*M*M+2*M
/// floats for the largest merge. Returns the first nonzero LAPACK INFO.
#[expect(
    clippy::too_many_arguments,
    reason = "Keep the DLASD0 driver and its caller-owned workspace in LAPACK order"
)]
pub fn dlasd0(
    sqre: bool,
    d: &mut [f64],
    e: &mut [f64],
    u: &mut [f64],
    ldu: usize,
    vt: &mut [f64],
    ldvt: usize,
    smlsiz: usize,
    iwork: &mut [usize],
    work: &mut [f64],
) -> Result<i32, &'static str> {
    let n = d.len();
    check(sqre, n, e.len(), u.len(), ldu, vt.len(), ldvt)?;
    if smlsiz < 3 || smlsiz > i32::MAX as usize {
        return Err("DLASD0 requires SMLSIZ >= 3 within the LAPACK integer range.");
    }
    if n <= smlsiz {
        return solve(sqre, d, e, u, ldu, vt, ldvt);
    }
    if n.checked_mul(8).is_none_or(|count| count > iwork.len()) {
        return Err("DLASD0 requires 8*N integer workspace entries.");
    }
    let (tree, rest) = iwork.split_at_mut(3 * n);
    let (idxq, scratch) = rest.split_at_mut(n);
    check_work(n, n + usize::from(sqre), scratch.len(), work.len())?;
    let (inode, rest) = tree.split_at_mut(n);
    let (ndiml, ndimr) = rest.split_at_mut(n);
    let (levels, nd) = crate::dlasdt::in_place(n, smlsiz, inode, ndiml, ndimr)?;
    let mut block = Block {
        d,
        e,
        u,
        ldu,
        vt,
        ldvt,
    };
    for i in nd / 2..nd {
        let info = block.leaves(inode[i] - 1, ndiml[i], ndimr[i], sqre || i + 1 < nd, idxq)?;
        if info != 0 {
            return Ok(info);
        }
    }
    // Visit each level left to right, from the leaf parents to the root.
    // Only the final node on a level inherits SQRE from the full problem.
    for level in (0..levels).rev() {
        let first = (1usize << level) - 1;
        let last = 2 * first;
        for i in first..=last {
            let ic = inode[i] - 1;
            let start = ic - ndiml[i];
            let end = ic + ndimr[i] + 1;
            let mut alpha = block.d[ic];
            let mut beta = block.e[ic];
            let info = dlasd1(
                ndiml[i],
                ndimr[i],
                sqre || i < last,
                &mut block.d[start..end],
                &mut alpha,
                &mut beta,
                &mut block.u[start * (ldu + 1)..],
                ldu,
                &mut block.vt[start * (ldvt + 1)..],
                ldvt,
                &mut idxq[start..end],
                scratch,
                work,
            )?;
            if info != 0 {
                return Ok(info);
            }
        }
    }
    Ok(0)
}

/// Solve the independent leaves of an upper bidiagonal matrix in place.
/// Initialize U and VT to identities of orders N and N+SQRE. The leading
/// dimensions may exceed the block orders. IDXQ receives one-based local
/// permutations for the solved leaves. Separator positions in D, E and
/// IDXQ remain untouched for subsequent merges.
///
/// An empty tree means the direct DLASDQ path completed the problem and
/// did not use IDXQ. A nonempty tree still requires the DLASD1 merges.
#[expect(
    clippy::too_many_arguments,
    reason = "Keep DLASD0's workspace and leading dimensions explicit"
)]
pub fn dlasd0_leaves(
    sqre: bool,
    d: &mut [f64],
    e: &mut [f64],
    u: &mut [f64],
    ldu: usize,
    vt: &mut [f64],
    ldvt: usize,
    smlsiz: usize,
    idxq: &mut [usize],
) -> Result<DlasdTree, &'static str> {
    let n = d.len();
    if smlsiz < 3 || smlsiz > i32::MAX as usize {
        return Err("DLASD0 requires SMLSIZ >= 3 within the LAPACK integer range.");
    }
    if n <= smlsiz {
        dlasdq(sqre, d, e, u, ldu, vt, ldvt)?;
        return Ok(DlasdTree {
            levels: 0,
            nodes: Vec::new(),
        });
    }
    check(sqre, n, e.len(), u.len(), ldu, vt.len(), ldvt)?;
    if idxq.len() < n {
        return Err("DLASD0 requires N entries for IDXQ.");
    }
    let tree = dlasdt(n, smlsiz)?;
    let nd = tree.nodes.len();
    let mut block = Block {
        d,
        e,
        u,
        ldu,
        vt,
        ldvt,
    };
    for (i, node) in tree.nodes.iter().enumerate().skip(nd / 2) {
        let info = block.leaves(
            node.inode - 1,
            node.ndiml,
            node.ndimr,
            sqre || i + 1 < nd,
            idxq,
        )?;
        if info != 0 {
            return Err("DBDSQR did not converge.");
        }
    }
    Ok(tree)
}

struct Block<'a> {
    d: &'a mut [f64],
    e: &'a mut [f64],
    u: &'a mut [f64],
    ldu: usize,
    vt: &'a mut [f64],
    ldvt: usize,
}

impl Block<'_> {
    fn leaves(
        &mut self,
        ic: usize,
        nl: usize,
        nr: usize,
        sqre: bool,
        idxq: &mut [usize],
    ) -> Result<i32, &'static str> {
        for (start, size, wide) in [(ic - nl, nl, true), (ic + 1, nr, sqre)] {
            let end = start + size;
            let edges = size - 1 + usize::from(wide);
            let info = solve(
                wide,
                &mut self.d[start..end],
                &mut self.e[start..start + edges],
                &mut self.u[start * (self.ldu + 1)..],
                self.ldu,
                &mut self.vt[start * (self.ldvt + 1)..],
                self.ldvt,
            )?;
            if info != 0 {
                return Ok(info);
            }
            for (j, entry) in idxq[start..end].iter_mut().enumerate() {
                *entry = j + 1;
            }
        }
        Ok(0)
    }
}
