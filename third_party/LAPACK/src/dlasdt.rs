//! DLASDT, the breadth-first split tree used by LAPACK 3.12.1 DLASD0.
//! Reference-LAPACK/lapack 6ec7f2bc4ecf, SRC/dlasdt.f. See LICENSE.txt.

/// A separator and the numbers of rows on either side of it.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub struct DlasdNode {
    /// One-based index in D and E, just as in LAPACK's INODE array.
    pub inode: usize,
    pub ndiml: usize,
    pub ndimr: usize,
}

#[derive(Debug, Eq, PartialEq)]
pub struct DlasdTree {
    pub levels: usize,
    /// INODE, NDIML and NDIMR together, starting with the root.
    pub nodes: Vec<DlasdNode>,
}

/// Construct the split tree of a problem large enough to require DLASD0's
/// divide-and-conquer path. DLASD0 bypasses DLASDT for n <= msub.
pub fn dlasdt(n: usize, msub: usize) -> Result<DlasdTree, &'static str> {
    let (levels, nd, root) = shape(n, msub)?;
    let mut nodes = Vec::new();
    nodes
        .try_reserve_exact(nd)
        .map_err(|_| "DLASDT tree allocation failed.")?;
    nodes.push(root);
    for i in 0..nd / 2 {
        nodes.extend(children(nodes[i]));
    }
    Ok(DlasdTree { levels, nodes })
}

/// Store DLASDT's three arrays directly in DLASD0's integer workspace.
pub(super) fn in_place(
    n: usize,
    msub: usize,
    inode: &mut [usize],
    ndiml: &mut [usize],
    ndimr: &mut [usize],
) -> Result<(usize, usize), &'static str> {
    let (levels, nd, root) = shape(n, msub)?;
    inode[0] = root.inode;
    ndiml[0] = root.ndiml;
    ndimr[0] = root.ndimr;
    for i in 0..nd / 2 {
        let parent = DlasdNode {
            inode: inode[i],
            ndiml: ndiml[i],
            ndimr: ndimr[i],
        };
        for (offset, child) in children(parent).into_iter().enumerate() {
            let j = 2 * i + 1 + offset;
            inode[j] = child.inode;
            ndiml[j] = child.ndiml;
            ndimr[j] = child.ndimr;
        }
    }
    Ok((levels, nd))
}

fn shape(n: usize, msub: usize) -> Result<(usize, usize, DlasdNode), &'static str> {
    if msub < 3 || n <= msub || n > i32::MAX as usize {
        return Err("DLASDT requires 3 <= MSUB < N within the LAPACK integer range.");
    }
    // Preserve LOG(x) / LOG(2) and INT, including rounding at level boundaries.
    let temp = (n as f64 / (msub + 1) as f64).ln() / 2.0_f64.ln();
    let levels = temp as usize + 1;
    let nd = (1usize << levels) - 1;
    let half = n / 2;
    let root = DlasdNode {
        inode: half + 1,
        ndiml: half,
        ndimr: n - half - 1,
    };
    Ok((levels, nd, root))
}

fn children(node: DlasdNode) -> [DlasdNode; 2] {
    let nl = node.ndiml / 2;
    let nr = node.ndiml - nl - 1;
    let left = DlasdNode {
        inode: node.inode - nr - 1,
        ndiml: nl,
        ndimr: nr,
    };
    let nl = node.ndimr / 2;
    let right = DlasdNode {
        inode: node.inode + nl + 1,
        ndiml: nl,
        ndimr: node.ndimr - nl - 1,
    };
    [left, right]
}
