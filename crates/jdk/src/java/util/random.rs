// Imported from BioCode-Commons/RuGATK 5ad05b3 staging/j2; relicensed MIT by the owner for RuPicard.
//! `java.util.Random`, from the algorithms the Java SE 17 Javadoc specifies ("implemented by class
//! Random as if by"): the 48-bit linear congruential generator, `next(bits)`, `nextInt`,
//! `nextInt(bound)`, `nextLong`, `nextBoolean`, `nextFloat`, `nextDouble`, `nextBytes`,
//! `nextGaussian` (polar method with the cached second value, using `StrictMath.log` and
//! `StrictMath.sqrt`), and the `doubles` stream element rule for an origin and bound.
//!
//! `nextInt(int origin, int bound)` is inherited from `RandomGenerator`, whose Javadoc does not
//! give the exact algorithm, and the `ints(n, origin, bound)` stream does not follow the "as if"
//! code of the `Random` Javadoc for power-of-two ranges. Both were derived by black-box comparison
//! with candidate algorithms (docs/Random-model.md, docs/evidence/probe-random.txt) and are
//! verified against the JVM.
//!
//! GATK: `Utils.getRandomGenerator()` is one shared `new Random(47382911)`;
//! `Utils.resetRandomGenerator()` calls `setSeed(47382911)` on it (see [`GATK_RANDOM_SEED`]).

#![allow(non_snake_case)]

use crate::java::lang::strict_math as StrictMath;

const MULTIPLIER: i64 = 0x5DEECE66D;
const ADDEND: i64 = 0xB;
const MASK: i64 = (1i64 << 48) - 1;

/// `Utils.GATK_RANDOM_SEED`.
pub const GATK_RANDOM_SEED: i64 = 47382911;

/// `IllegalArgumentException` from a bounded method.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct IllegalArgumentException {
    pub message: &'static str,
}

#[derive(Clone, Debug)]
pub struct Random {
    seed: i64,
    nextNextGaussian: f64,
    haveNextNextGaussian: bool,
}

impl Random {
    /// `new Random(seed)`.
    pub fn new(seed: i64) -> Self {
        let mut r = Random {
            seed: 0,
            nextNextGaussian: 0.0,
            haveNextNextGaussian: false,
        };
        r.setSeed(seed);
        r
    }

    /// GATK's shared generator in its initial state (`new Random(47382911)`).
    pub fn gatk() -> Self {
        Self::new(GATK_RANDOM_SEED)
    }

    /// `setSeed(seed)`: scrambles the seed and clears the cached Gaussian.
    pub fn setSeed(&mut self, seed: i64) {
        self.seed = (seed ^ MULTIPLIER) & MASK;
        self.haveNextNextGaussian = false;
    }

    /// The current 48-bit internal state (diagnostics).
    pub fn internalState(&self) -> i64 {
        self.seed
    }

    /// `next(bits)` for `1 <= bits <= 32`.
    pub fn next(&mut self, bits: u32) -> i32 {
        self.seed = self.seed.wrapping_mul(MULTIPLIER).wrapping_add(ADDEND) & MASK;
        ((self.seed as u64) >> (48 - bits)) as i32
    }

    /// `nextInt()`.
    pub fn nextInt(&mut self) -> i32 {
        self.next(32)
    }

    /// `nextInt(int bound)`.
    pub fn nextIntBounded(&mut self, bound: i32) -> Result<i32, IllegalArgumentException> {
        if bound <= 0 {
            return Err(IllegalArgumentException {
                message: "bound must be positive",
            });
        }
        #[allow(clippy::manual_isolate_lowest_one)]
        if (bound & bound.wrapping_neg()) == bound {
            return Ok(((bound as i64 * self.next(31) as i64) >> 31) as i32);
        }
        loop {
            let bits = self.next(31);
            let val = bits % bound;
            if bits.wrapping_sub(val).wrapping_add(bound - 1) >= 0 {
                return Ok(val);
            }
        }
    }

    /// `nextInt(int origin, int bound)` (the `RandomGenerator` default, as Random inherits it).
    pub fn nextIntRange(
        &mut self,
        origin: i32,
        bound: i32,
    ) -> Result<i32, IllegalArgumentException> {
        if origin >= bound {
            return Err(IllegalArgumentException {
                message: "bound must be greater than origin",
            });
        }
        let mut r = self.nextInt();
        let n = bound.wrapping_sub(origin);
        let m = n.wrapping_sub(1);
        if n & m == 0 {
            // n is a power of two (or 2^31 as a negative int): mask
            return Ok((r & m).wrapping_add(origin));
        }
        if n > 0 {
            let mut u = ((r as u32) >> 1) as i32;
            loop {
                r = u % n;
                if u.wrapping_add(m).wrapping_sub(r) >= 0 {
                    break;
                }
                u = ((self.nextInt() as u32) >> 1) as i32;
            }
            return Ok(r.wrapping_add(origin));
        }
        while r < origin || r >= bound {
            r = self.nextInt();
        }
        Ok(r)
    }

    /// The element rule of `ints(streamSize, origin, bound)`. The `Random` Javadoc's "as if" code
    /// (`nextInt(bound - origin) + origin`) does not hold on Temurin 17 for power-of-two ranges:
    /// black-box comparison shows the stream draws exactly like [`Self::nextIntRange`] (the low
    /// bits of `nextInt()` are masked), see docs/evidence/probe-random.txt. For other ranges the
    /// two rules give identical values.
    pub fn streamNextInt(&mut self, origin: i32, bound: i32) -> i32 {
        match self.nextIntRange(origin, bound) {
            Ok(v) => v,
            Err(_) => unreachable!("callers pass origin < bound"),
        }
    }

    /// `ints(streamSize, origin, bound)`: the values, in order. Origin must be below bound.
    /// (Java builds the stream lazily; the values and the generator state afterwards are the same.)
    pub fn ints(&mut self, streamSize: usize, origin: i32, bound: i32) -> Vec<i32> {
        (0..streamSize)
            .map(|_| self.streamNextInt(origin, bound))
            .collect()
    }

    /// `ints(streamSize)`.
    pub fn intsUnbounded(&mut self, streamSize: usize) -> Vec<i32> {
        (0..streamSize).map(|_| self.nextInt()).collect()
    }

    /// The element rule of `doubles(streamSize, origin, bound)`.
    pub fn streamNextDouble(&mut self, origin: f64, bound: f64) -> f64 {
        let mut r = self.nextDouble();
        r = r * (bound - origin) + origin;
        if r >= bound {
            r = next_down(bound);
        }
        r
    }

    /// `doubles(streamSize, origin, bound)`.
    pub fn doubles(&mut self, streamSize: usize, origin: f64, bound: f64) -> Vec<f64> {
        (0..streamSize)
            .map(|_| self.streamNextDouble(origin, bound))
            .collect()
    }

    /// `doubles(streamSize)`.
    pub fn doublesUnbounded(&mut self, streamSize: usize) -> Vec<f64> {
        (0..streamSize).map(|_| self.nextDouble()).collect()
    }

    /// `nextLong()`.
    pub fn nextLong(&mut self) -> i64 {
        ((self.next(32) as i64) << 32).wrapping_add(self.next(32) as i64)
    }

    /// `nextBoolean()`.
    pub fn nextBoolean(&mut self) -> bool {
        self.next(1) != 0
    }

    /// `nextFloat()`.
    pub fn nextFloat(&mut self) -> f32 {
        self.next(24) as f32 / (1i32 << 24) as f32
    }

    /// `nextDouble()`.
    pub fn nextDouble(&mut self) -> f64 {
        let hi = (self.next(26) as i64) << 27;
        let lo = self.next(27) as i64;
        (hi + lo) as f64 / (1i64 << 53) as f64
    }

    /// `nextBytes(bytes)`.
    pub fn nextBytes(&mut self, bytes: &mut [u8]) {
        let mut i = 0;
        let len = bytes.len();
        while i < len {
            let mut rnd = self.nextInt();
            let mut n = (len - i).min(4);
            while n > 0 {
                bytes[i] = rnd as u8;
                i += 1;
                rnd >>= 8;
                n -= 1;
            }
        }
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

/// `Math.nextDown(double)`.
fn next_down(d: f64) -> f64 {
    if d.is_nan() || d == f64::NEG_INFINITY {
        d
    } else if d == 0.0 {
        -f64::from_bits(1)
    } else {
        let bits = d.to_bits() as i64;
        f64::from_bits((bits + if d > 0.0 { -1 } else { 1 }) as u64)
    }
}
