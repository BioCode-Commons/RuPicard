// Imported from BioCode-Commons/RuGATK 5ad05b3 staging/j2; relicensed MIT by the owner for RuPicard.
//! `java.util.Random`, from the algorithms the Java SE 17 Javadoc specifies ("implemented by class
//! Random as if by"): the 48-bit linear congruential generator, `next(bits)`, `nextDouble`, and
//! `nextGaussian` (polar method with the cached second value, using `StrictMath.log` and
//! `StrictMath.sqrt`).
//!
//! Surface (B4J fix round, M3/M4): the J2 mapping rows `Random(long)`, `nextDouble()` and
//! `nextGaussian()`.
//!
//! StrictMath (lead ruling L19.1, B4J fix round 2): `StrictMath.log` and `StrictMath.sqrt` exist
//! only inside the private module `gaussian` below, which holds the whole `nextGaussian` algorithm
//! and exports nothing but its entry point (`pub(super)`). The compiler therefore refuses any other
//! caller, `nextDouble` included, and any re-export; the verify worktree's
//! `rust-tests/jdk/checks/strict_math_callers.py` checks that this structure stays as it is.

#![allow(non_snake_case)]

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
        gaussian::next_gaussian(self)
    }
}

/// `Random.nextGaussian` and the two `java.lang.StrictMath` functions its Javadoc algorithm calls.
///
/// The Java SE 17 Javadoc of `StrictMath` requires its results to equal those of fdlibm 5.3
/// ("the Freely Distributable Math Library"). `strict_log` below is a Rust rendering of fdlibm's
/// `__ieee754_log` (e_log.c), which carries this notice:
///
/// ```text
/// Copyright (C) 1993 by Sun Microsystems, Inc. All rights reserved.
///
/// Developed at SunPro, a Sun Microsystems, Inc. business.
/// Permission to use, copy, modify, and distribute this
/// software is freely granted, provided that this notice
/// is preserved.
/// ```
///
/// It is verified bit for bit against `StrictMath.log` on the reference JVM. `strict_sqrt` is IEEE
/// 754 correctly rounded in both Java and Rust. Imported from RuGATK staging/j2 `StrictMath.rs`
/// (moved here from `java/lang/strict_math.rs` in B4J fix round 2).
mod gaussian {
    use super::Random;

    /// `nextGaussian()`: the polar method with the cached second value (Javadoc).
    pub(super) fn next_gaussian(r: &mut Random) -> f64 {
        if r.haveNextNextGaussian {
            r.haveNextNextGaussian = false;
            return r.nextNextGaussian;
        }
        let (mut v1, mut v2, mut s);
        loop {
            v1 = 2.0 * r.nextDouble() - 1.0;
            v2 = 2.0 * r.nextDouble() - 1.0;
            s = v1 * v1 + v2 * v2;
            if !(s >= 1.0 || s == 0.0) {
                break;
            }
        }
        let multiplier = strict_sqrt(-2.0 * strict_log(s) / s);
        r.nextNextGaussian = v2 * multiplier;
        r.haveNextNextGaussian = true;
        v1 * multiplier
    }

    /// `StrictMath.sqrt(double)`.
    fn strict_sqrt(x: f64) -> f64 {
        x.sqrt()
    }

    const LN2_HI: f64 = f64::from_bits(0x3fe62e42_fee00000);
    const LN2_LO: f64 = f64::from_bits(0x3dea39ef_35793c76);
    const TWO54: f64 = f64::from_bits(0x43500000_00000000);
    const LG1: f64 = f64::from_bits(0x3FE55555_55555593);
    const LG2: f64 = f64::from_bits(0x3FD99999_9997FA04);
    const LG3: f64 = f64::from_bits(0x3FD24924_94229359);
    const LG4: f64 = f64::from_bits(0x3FCC71C5_1D8E78AF);
    const LG5: f64 = f64::from_bits(0x3FC74664_96CB03DE);
    const LG6: f64 = f64::from_bits(0x3FC39A09_D078C69F);
    const LG7: f64 = f64::from_bits(0x3FC2F112_DF3E5244);
    const ONE_THIRD: f64 = f64::from_bits(0x3FD55555_55555555);

    #[inline]
    fn hi(x: f64) -> i32 {
        (x.to_bits() >> 32) as i32
    }
    #[inline]
    fn lo(x: f64) -> u32 {
        x.to_bits() as u32
    }
    #[inline]
    fn with_hi(x: f64, h: i32) -> f64 {
        f64::from_bits(((h as u32 as u64) << 32) | (x.to_bits() & 0xffff_ffff))
    }

    /// `StrictMath.log(double)` (fdlibm `__ieee754_log`).
    fn strict_log(mut x: f64) -> f64 {
        let mut hx = hi(x);
        let lx = lo(x);
        let mut k: i32 = 0;
        if hx < 0x0010_0000 {
            // x < 2^-1022
            if ((hx & 0x7fff_ffff) as u32 | lx) == 0 {
                return f64::NEG_INFINITY; // log(+-0) = -inf
            }
            if hx < 0 {
                // log(-#) = (x-x)/0: on the x86-64 reference platform that is the "indefinite" NaN.
                return f64::from_bits(0xfff8_0000_0000_0000);
            }
            k -= 54;
            x *= TWO54; // subnormal: scale up
            hx = hi(x);
        }
        if hx >= 0x7ff0_0000 {
            return x + x;
        }
        k += (hx >> 20) - 1023;
        hx &= 0x000f_ffff;
        let i = (hx + 0x95f64) & 0x10_0000;
        x = with_hi(x, hx | (i ^ 0x3ff0_0000)); // normalize x or x/2
        k += i >> 20;
        let f = x - 1.0;
        if (0x000f_ffff & (2 + hx)) < 3 {
            // |f| < 2^-20
            if f == 0.0 {
                if k == 0 {
                    return 0.0;
                }
                let dk = k as f64;
                return dk * LN2_HI + dk * LN2_LO;
            }
            let r = f * f * (0.5 - ONE_THIRD * f);
            if k == 0 {
                return f - r;
            }
            let dk = k as f64;
            return dk * LN2_HI - ((r - dk * LN2_LO) - f);
        }
        let s = f / (2.0 + f);
        let dk = k as f64;
        let z = s * s;
        let mut i = hx - 0x6147a;
        let w = z * z;
        let j = 0x6b851 - hx;
        let t1 = w * (LG2 + w * (LG4 + w * LG6));
        let t2 = z * (LG1 + w * (LG3 + w * (LG5 + w * LG7)));
        i |= j;
        let r = t2 + t1;
        if i > 0 {
            let hfsq = 0.5 * f * f;
            if k == 0 {
                f - (hfsq - s * (hfsq + r))
            } else {
                dk * LN2_HI - ((hfsq - (s * (hfsq + r) + dk * LN2_LO)) - f)
            }
        } else if k == 0 {
            f - s * (f - r)
        } else {
            dk * LN2_HI - ((s * (f - r) - dk * LN2_LO) - f)
        }
    }
}
