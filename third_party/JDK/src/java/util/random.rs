// Imported from BioCode-Commons/RuGATK 5ad05b3 staging/j2; relicensed MIT by the owner for RuPicard.
//! `java.util.Random`, from the algorithms the Java SE 17 Javadoc specifies ("implemented by class
//! Random as if by"): the 48-bit linear congruential generator, `next(bits)`, `nextDouble`, and
//! `nextGaussian` (polar method with the cached second value, using `StrictMath.log` and
//! `StrictMath.sqrt`).
//!
//! Surface (B4J fix round, M3/M4): the J2 mapping rows `Random(long)`, `nextDouble()` and
//! `nextGaussian()`.
//!
//! StrictMath (lead rulings L19.1, L25.1): `StrictMath.log` and `StrictMath.sqrt` exist only as
//! private functions of the frozen file `gaussian.rs`, which holds the whole `nextGaussian`
//! algorithm and exports nothing but `next_gaussian` (`pub(super)`). The compiler refuses any other
//! caller; the file's sha256 is pinned by the lead, and the verify worktree's
//! `rust-tests/jdk/checks/strict_math_callers.py` checks the pin and this structure.

#![allow(non_snake_case)]

const MULTIPLIER: i64 = 0x5DEECE66D;
const ADDEND: i64 = 0xB;
const MASK: i64 = (1i64 << 48) - 1;

#[derive(Clone, Debug)]
pub struct Random {
    seed: i64,
    // read and written by `super::gaussian::next_gaussian` (Java: fields of Random)
    pub(super) nextNextGaussian: f64,
    pub(super) haveNextNextGaussian: bool,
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

    pub fn nextInt(&mut self) -> i32 {
        self.next(32)
    }

    /// Draw the next floating-point sample.
    pub fn nextDouble(&mut self) -> f64 {
        let hi = (self.next(26) as i64) << 27;
        let lo = self.next(27) as i64;
        (hi + lo) as f64 / (1i64 << 53) as f64
    }

    /// `nextGaussian()`.
    pub fn nextGaussian(&mut self) -> f64 {
        super::gaussian::next_gaussian(self)
    }
}

impl Random {
    /// Java Random.nextInt(int). Invalid bounds leave the seed unchanged.
    pub fn nextIntBounded(&mut self, bound: i32) -> crate::java::lang::throwable::JResult<i32> {
        if bound <= 0 {
            return Err(crate::java::lang::throwable::JavaException {
                class: "java.lang.IllegalArgumentException",
                message: Some("bound must be positive".into()),
            });
        }
        let mask = bound - 1;
        let mut bits = self.next(31);
        if bound & mask == 0 {
            return Ok(((i64::from(bound) * i64::from(bits)) >> 31) as i32);
        }
        loop {
            let value = bits % bound;
            if bits.wrapping_sub(value).wrapping_add(mask) >= 0 {
                return Ok(value);
            }
            bits = self.next(31);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::Random;

    #[test]
    fn invalid_bounds_preserve_the_seed_and_singleton_still_draws() {
        let mut r = Random::new(1);
        for n in [i32::MIN, -1, 0] {
            assert_eq!(
                r.nextIntBounded(n).unwrap_err().class,
                "java.lang.IllegalArgumentException"
            );
        }
        assert_eq!(r.nextIntBounded(1).unwrap(), 0);
        assert_eq!(r.nextInt(), 431529176);
    }

    #[test]
    fn bounded_draws_are_reproducible_after_rejections() {
        let mut r = Random::new(1);
        assert_eq!(r.nextIntBounded(1_073_741_825).unwrap(), 215764588);
        assert_eq!(r.nextIntBounded(16).unwrap(), 6);
    }
}
