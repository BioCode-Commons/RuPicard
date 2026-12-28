//! DLASD0 through the bottom-level solves, before the DLASD1 merge loop.
//! Reference-LAPACK/lapack 6ec7f2bc4ecf, SRC/dlasd0.f. See LICENSE.txt.
use crate::{
    dlasdq::{check, dlasdq},
    dlasdt::{DlasdTree, dlasdt},
};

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
    for (i, node) in tree.nodes.iter().enumerate().skip(nd / 2) {
        let ic = node.inode - 1;
        // All but the rightmost leaf have one extra column. The last
        // leaf inherits SQRE from the whole problem.
        for (start, size, wide) in [
            (ic - node.ndiml, node.ndiml, true),
            (ic + 1, node.ndimr, i + 1 < nd || sqre),
        ] {
            let end = start + size;
            let edges = size - 1 + usize::from(wide);
            dlasdq(
                wide,
                &mut d[start..end],
                &mut e[start..start + edges],
                &mut u[start * (ldu + 1)..],
                ldu,
                &mut vt[start * (ldvt + 1)..],
                ldvt,
            )?;
            for (j, entry) in idxq[start..end].iter_mut().enumerate() {
                *entry = j + 1;
            }
        }
    }
    Ok(tree)
}
