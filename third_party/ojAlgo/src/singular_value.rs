//! Real, compact SingularValue.make and getInverse used by GATK.
//! Derived from ojAlgo 44.0.0, Copyright 1997-2017 Optimatika. See ../LICENSE.txt.

type Matrix = Vec<Vec<f64>>;

pub(crate) struct Bidiagonal {
    pub s: Vec<f64>,
    pub e: Vec<f64>,
    pub ut: Matrix,
    pub vt: Matrix,
}

pub struct SingularValue {
    q1: Matrix,
    s: Vec<f64>,
    q2: Matrix,
    inverse: Matrix,
}

pub(crate) fn transpose(input: &[Vec<f64>]) -> Matrix {
    let mut result = vec![vec![0.0; input.len()]; input[0].len()];
    for (j, row) in input.iter().enumerate() {
        for (col, &x) in result.iter_mut().zip(row) {
            col[j] = x;
        }
    }
    result
}

impl SingularValue {
    /// Compact real factors in input orientation, with the pseudoinverse
    /// calculated before releasing the column-major workspace.
    pub fn compute(input: &[Vec<f64>]) -> Result<Self, &'static str> {
        let rows = input.len();
        let cols = input.first().map_or(0, Vec::len);
        if cols == 0 || input.iter().any(|r| r.len() != cols) {
            return Err("Expected a nonempty rectangular matrix");
        }
        if !input.iter().flatten().all(|x| x.is_finite()) {
            return Err("Expected finite matrix entries");
        }
        let primitive = cols > 1024 && rows.saturating_mul(cols) <= 2_147_483_639;
        let mut b = if primitive {
            crate::primitive::bidiagonal(input)
        } else {
            crate::raw_singular_value::doDecompose(input)
        };
        if primitive {
            b.toDiagonal::<false>()?;
        } else {
            b.toDiagonal::<true>()?;
        }
        if rows < cols {
            std::mem::swap(&mut b.ut, &mut b.vt);
        }
        let q1 = transpose(&b.ut);
        let q2 = transpose(&b.vt);
        let inverse = b.getInverse(rows, cols, primitive);
        Ok(Self {
            q1,
            s: b.s,
            q2,
            inverse,
        })
    }

    pub fn getQ1(&self) -> &[Vec<f64>] {
        &self.q1
    }
    pub fn getQ2(&self) -> &[Vec<f64>] {
        &self.q2
    }
    pub fn getSingularValues(&self) -> &[f64] {
        &self.s
    }
    pub fn getInverse(&self) -> &[Vec<f64>] {
        &self.inverse
    }
    pub fn into_factors(self) -> (Matrix, Vec<f64>, Matrix, Matrix) {
        (self.q1, self.s, self.q2, self.inverse)
    }
}

impl Bidiagonal {
    fn getInverse(&mut self, rows: usize, cols: usize, primitive: bool) -> Matrix {
        // The two implementations divide different factors and have distinct
        // rank criteria. A shared reciprocal would change the last bits.
        let n = if primitive {
            let tolerance = self.s[0] * (rows.max(cols) as f64 * f64::EPSILON);
            let rank = self.s.iter().take_while(|&&x| x > tolerance).count();
            for (column, &sigma) in self.vt[..rank].iter_mut().zip(&self.s) {
                for x in column {
                    *x /= sigma;
                }
            }
            rank
        } else {
            let eps = self.s[0] * f64::EPSILON * self.s.len() as f64;
            for (column, &sigma) in self.ut.iter_mut().zip(&self.s) {
                // PrimitiveScalar.isSmall uses NumberContext DECIMAL64.
                let small = if eps <= f64::MIN_POSITIVE {
                    sigma.abs() <= f64::MIN_POSITIVE
                } else {
                    (sigma / eps).abs() <= 1.0e-15
                };
                if small {
                    column.fill(0.0);
                } else {
                    for x in column {
                        *x /= sigma;
                    }
                }
            }
            self.s.len()
        };
        let mut inverse = vec![vec![0.0; rows]; cols];
        for k in 0..n {
            for (dest, &v) in inverse.iter_mut().zip(&self.vt[k]) {
                for (x, &u) in dest.iter_mut().zip(&self.ut[k]) {
                    *x += v * u;
                }
            }
        }
        inverse
    }
}
