// Imported from BioCode-Commons/RuGATK 5ad05b3 staging/j2; relicensed MIT by the owner for RuPicard.
//! `java.util.Random`, from the algorithms the Java SE 17 Javadoc specifies ("implemented by class
//! Random as if by"): the 48-bit linear congruential generator, `next(bits)`, `nextDouble`, and
//! `nextGaussian` (polar method with the cached second value, using `StrictMath.log` and
//! `StrictMath.sqrt`).
//!
//! Surface (B4J fix round, M3/M4): the J2 mapping rows `Random(long)`, `nextDouble()` and
//! `nextGaussian()`. This module is the only user of `StrictMath` (L19.1; enforced by
//! `src/test/jdk/checks/strict_math_callers.py`).

#![allow(non_snake_case)]

use crate::java::lang::strict_math as StrictMath;

const MULTIPLIER: i64 = 0x5DEECE66D;
const ADDEND: i64 = 0xB;
const MASK: i64 = (1i64 << 48) - 1;

#[derive(Clone, Debug)]
pub struct Random {
    seed: i64,
    nextNextGaussian: f64,
    haveNextNextGaussian: bool,
}

impl Random {
    /// `new Random(seed)`: the seed is scrambled (`(seed ^ 0x5DEECE66DL) & ((1L << 48) - 1)`) and
    /// no Gaussian is cached.
    pub fn new(seed: i64) -> Self {
        Random {
            seed: (seed ^ MULTIPLIER) & MASK,
            nextNextGaussian: 0.0,
            haveNextNextGaussian: false,
        }
    }

    /// `next(bits)` for `1 <= bits <= 32`.
    fn next(&mut self, bits: u32) -> i32 {
        self.seed = self.seed.wrapping_mul(MULTIPLIER).wrapping_add(ADDEND) & MASK;
        ((self.seed as u64) >> (48 - bits)) as i32
    }

    /// `nextDouble()`.
    pub fn nextDouble(&mut self) -> f64 {
        let hi = (self.next(26) as i64) << 27;
        let lo = self.next(27) as i64;
        (hi + lo) as f64 / (1i64 << 53) as f64
    }

    /// `nextGaussian()`.
    pub fn nextGaussian(&mut self) -> f64 {
        if self.haveNextNextGaussian {
            self.haveNextNextGaussian = false;
            return self.nextNextGaussian;
        }
        let (mut v1, mut v2, mut s);
        loop {
            v1 = 2.0 * self.nextDouble() - 1.0;
            v2 = 2.0 * self.nextDouble() - 1.0;
            s = v1 * v1 + v2 * v2;
            if !(s >= 1.0 || s == 0.0) {
                break;
            }
        }
        let multiplier = StrictMath::sqrt(-2.0 * StrictMath::log(s) / s);
        self.nextNextGaussian = v2 * multiplier;
        self.haveNextNextGaussian = true;
        v1 * multiplier
    }
}
