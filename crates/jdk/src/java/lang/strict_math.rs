// Imported from BioCode-Commons/RuGATK 5ad05b3 staging/j2; relicensed MIT by the owner for RuPicard.
//! `java.lang.StrictMath` functions that `java.util.Random` needs.
//!
//! The Java SE 17 Javadoc of `StrictMath` requires its results to equal those of fdlibm 5.3
//! ("the Freely Distributable Math Library"). `log` below is a Rust rendering of fdlibm's
//! `__ieee754_log` (e_log.c), which carries this notice:
//!
//! ```text
//! Copyright (C) 1993 by Sun Microsystems, Inc. All rights reserved.
//!
//! Developed at SunPro, a Sun Microsystems, Inc. business.
//! Permission to use, copy, modify, and distribute this
//! software is freely granted, provided that this notice
//! is preserved.
//! ```
//!
//! It is verified bit for bit against `StrictMath.log` on the reference JVM. `sqrt` is IEEE 754
//! correctly rounded in both Java and Rust.
//!
//! RuPicard (B4J, lead ruling L19.1): both functions are crate-private. Their only user is
//! `java.util.Random.nextGaussian` (util/random.rs), a J2 member of the Phase 1a mapping, whose
//! Javadoc algorithm calls `StrictMath.log` and `StrictMath.sqrt`. The verify worktree's
//! `rust-tests/jdk/checks/strict_math_callers.py` (a B4J gate check, with a negative control)
//! fails on any other use, and nextGaussian has oracle vectors over 10^5 seeds x 100 consecutive
//! draws. Picard's own `Math.log`, `exp` and `pow` calls are evaluated by the JVM (B4); no
//! StrictMath member is mapped to J1 or J2.
#![allow(non_snake_case)]

/// `StrictMath.sqrt(double)`.
pub(crate) fn sqrt(x: f64) -> f64 {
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
pub(crate) fn log(mut x: f64) -> f64 {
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
