//! Binary64 logarithms for use with an x86 reciprocal estimate. See the range
//! reduction described in the OpenJDK 17 x86 Math.log10 algorithm notes:
//! https://github.com/openjdk/jdk17u/blob/master/src/hotspot/cpu/x86/macroAssembler_x86_log10.cpp#L32-L46
//! https://github.com/openjdk/jdk17u/blob/master/src/hotspot/cpu/x86/macroAssembler_x86_log.cpp#L35-L49
//! The grid here is generated at compile time from rational arguments.
//! The caller supplies the processor's reciprocal estimate, keeping the
//! architecture-specific instruction outside this safe Rust crate.

const SCALE: f64 = 111.0 / 256.0;
const PRECISION: u32 = 108;
const ONE: i128 = 1 << PRECISION;

// For 1 <= a/b <= 2, ln(a/b) = 2 atanh((a-b)/(a+b)). All products,
// including those for the last grid entry, fit in a signed 128-bit word.
const fn ln_ratio(a: i128, b: i128) -> i128 {
    let mut term = ONE * (a - b) / (a + b);
    let mut sum = 0;
    let mut divisor = 1;
    while term != 0 {
        sum += term / divisor;
        term = term * (a - b) / (a + b);
        term = term * (a - b) / (a + b);
        divisor += 2;
    }
    2 * sum
}

const LN_10: i128 = 3 * ln_ratio(2, 1) + ln_ratio(5, 4);

// Split ln(256/k) on a 2^-43 grid. The high terms in the integer
// exponent product and table sum then add exactly for normal inputs.
const NATURAL: [(f64, f64); 129] = {
    let mut entries = [(0.0, 0.0); 129];
    let mut i = 0;
    let step = 1i128 << (PRECISION - 43);
    while i < entries.len() {
        let y = ln_ratio(256, 128 + i as i128);
        let high = (y + step / 2) / step * step;
        entries[i] = (high as f64 / ONE as f64, (y - high) as f64 / ONE as f64);
        i += 1;
    }
    entries
};

/// Math.log using the Java 17 x86-64 reciprocal grid. The input to the
/// estimator is the truncated binary32 mantissa, always in [1, 2).
#[inline]
pub fn log_with_reciprocal(x: f64, reciprocal: impl FnOnce(f32) -> f32) -> f64 {
    if x == 1.0 {
        return 0.0;
    }
    if x == 0.0 {
        return f64::NEG_INFINITY;
    }
    if x < 0.0 {
        return f64::NAN;
    }
    if !x.is_finite() {
        return x + x;
    }
    let (bits, bias) = if x < f64::MIN_POSITIVE {
        ((x * (1u64 << 54) as f64).to_bits(), 1023 + 54)
    } else {
        (x.to_bits(), 1023)
    };
    let exponent = ((bits >> 52) as i32 - bias) as f64;
    let fraction = bits & ((1u64 << 52) - 1);
    let m = f64::from_bits(1.0f64.to_bits() | fraction);
    let short = f32::from_bits(1.0f32.to_bits() | (fraction >> 29) as u32);
    let k = (reciprocal(short) * 256.0 + 0.5).clamp(128.0, 256.0) as usize;
    let (hi, lo) = NATURAL[k - 128];
    let r = m.mul_add(k as f64 / 256.0, -1.0);
    let base = exponent * NATURAL[0].0 + hi;
    let head = base + r;
    let carry = (base - head) + r;
    let tail = exponent * NATURAL[0].1 + lo;
    // Seventh-degree log1p on the reduced interval. Keep the terms of
    // orders 2..4 and 5..7 separate until the final compensated sum.
    let square = r * r;
    let fourth = square * square;
    let low = (r * (1.0 / 3.0) - 0.5) - square * 0.25;
    let high = (0.2 - r * 0.16666772842235003) * r + (r * (1.0 / 7.0)) * square;
    head + (((carry + tail) + high * fourth) + low * square)
}

const fn split_log10(a: i128, b: i128) -> (f64, f64) {
    split_log(a, b, LN_10, 44)
}

// For ratios from one to the base, split log_base(a/b) after the
// requested number of binary fractional places.
const fn split_log(a: i128, b: i128, denominator: i128, places: u32) -> (f64, f64) {
    let mut rem = ln_ratio(a, b);
    if rem == denominator {
        return (1.0, 0.0);
    }
    let mut q = 0i128;
    let mut i = 0;
    while i < PRECISION {
        rem <<= 1;
        q <<= 1;
        if rem >= denominator {
            rem -= denominator;
            q += 1;
        }
        i += 1;
    }
    // A multiple of 2^-44 keeps the leading exponent product exact.
    let step = 1i128 << (PRECISION - places);
    let upper = (q + step / 2) / step * step;
    (upper as f64 / ONE as f64, (q - upper) as f64 / ONE as f64)
}

const LOG_TWO: (f64, f64) = split_log10(2, 1);
static GRID: [(f64, f64); 129] = {
    let mut entries = [(0.0, 0.0); 129];
    let mut i = 0;
    while i < entries.len() {
        let cell = (94 + i) as i128;
        entries[i] = if cell < 128 {
            split_log10(444, cell + 128)
        } else {
            split_log10(222, cell)
        };
        i += 1;
    }
    entries
};

/// Math.log10 with the candidate grid chosen by an RCPSS-compatible estimate
/// of 1/m for a positive binary32 mantissa in [1, 2).
#[inline]
pub fn log10_with_reciprocal(x: f64, reciprocal: impl FnOnce(f32) -> f32) -> f64 {
    if x == 1.0 {
        return 0.0;
    }
    if x == 0.0 {
        return f64::NEG_INFINITY;
    }
    if x < 0.0 {
        return f64::NAN;
    }
    if !x.is_finite() {
        return x + x;
    }
    let (bits, bias) = if x < f64::MIN_POSITIVE {
        ((x * (1u64 << 54) as f64).to_bits(), 1023 + 54)
    } else {
        (x.to_bits(), 1023)
    };
    let exponent = ((bits >> 52) as i32 - bias) as f64;
    let fraction = bits & ((1u64 << 52) - 1);
    let mantissa = f64::from_bits(1.0f64.to_bits() | fraction);
    let short = f32::from_bits(1.0f32.to_bits() | (fraction >> 29) as u32);
    let approx = reciprocal(short) * SCALE as f32;
    let cell = ((approx.to_bits().wrapping_add(1 << 15)) >> 16).clamp(0x3e5e, 0x3ede);
    let multiplier = f32::from_bits(cell << 16) as f64;
    let (grid_hi, grid_lo) = GRID[(cell - 0x3e5e) as usize];

    // Compute m * multiplier - SCALE with a single rounding.
    let r = mantissa.mul_add(multiplier, -SCALE);
    let base = exponent * LOG_TWO.0 + grid_hi;
    let head = base + r;
    let carry = (base - head) + r;
    let tail = exponent * LOG_TWO.1 + grid_lo;

    // log10(1 + r/SCALE). The linear term is split around 1. Coefficients
    // from the log series have a sixth-order correction on this grid.
    let square = r * r;
    let fourth = square * square;
    let low = (-1.1550167667401798 + r * 1.7758816353482645) - square * 3.071795261142944;
    let high = (5.667600625964639 - r * 10.892755279966737) * r + (21.5330315618641 * r) * square;
    let correction = (carry + r * 0.0016161024074997105) + tail;
    head + ((correction + high * fourth) + low * square)
}

/// Build log2(LH / b) from the exact rational b = rounded(LH / m).
/// The reciprocal grid changes spacing at 1.0. Its normalized endpoints
/// are LH / 2 and LH with LH = 185 / 128.
static POW_LOG_GRID: [(f64, f64); 513] = {
    let mut entries = [(0.0, 0.0); 513];
    let log_two = ln_ratio(2, 1);
    let mut i = 0;
    while i < entries.len() {
        let cell = i as i128;
        entries[i] = if cell < 284 {
            split_log(1480, 740 + cell, log_two, 24)
        } else {
            split_log(740, 228 + cell, log_two, 24)
        };
        i += 1;
    }
    entries
};

/// Math.pow(x, -n/2) for positive normal covariance determinants and
/// Gaussian normalizing factors. The JDK uses sqrt for +0.5 only.
/// Algorithm and coefficient reference: OpenJDK 17 x86 pow, main path.
/// https://github.com/openjdk/jdk17u/blob/master/src/hotspot/cpu/x86/macroAssembler_x86_pow.cpp
pub fn pow_negative_halves_with_reciprocal(
    x: f64,
    n: usize,
    reciprocal: impl FnOnce(f32) -> f32,
) -> f64 {
    let y = -(n as f64) * 0.5;
    if !x.is_normal() || x <= 0. || n == 0 || n >= 8192 {
        return x.powf(y);
    }
    let bits = x.to_bits();
    let k = (bits >> 52) as i32 - 1023;
    let order = (k.unsigned_abs() + 1).ilog2();
    if order + n.ilog2() >= 9 {
        return x.powf(y);
    }
    let fraction = bits & ((1 << 52) - 1);
    let m = 1.0f64.to_bits() | fraction;
    let mantissa = f32::from_bits(1.0f32.to_bits() | ((fraction >> 29) as u32));
    const LH: f64 = 185. / 128.;
    let grid = (reciprocal(mantissa) * LH as f32)
        .to_bits()
        .wrapping_add(1 << 13)
        >> 14;
    let offset = grid.wrapping_sub(0x3f390000 >> 14) as usize;
    let Some(&(lead, tail)) = POW_LOG_GRID.get(offset) else {
        return x.powf(y);
    };
    let b = f32::from_bits(grid << 14) as f64;
    let bump = if (0.96875..1.0625).contains(&x) {
        1 << 31
    } else {
        0
    };
    let high = f64::from_bits((m + bump) >> (32 + order) << (32 + order));
    let low = f64::from_bits(m) - high;
    let r0 = high * b - LH;
    let r1 = low * b;
    let r = r0 + r1;
    let r2 = r * r;
    let r3 = r * r2;
    let r4 = r2 * r2;
    // Pair adjacent powers. The linear coefficient excludes the unit
    // term already absorbed into the two parts of the table lookup.
    let first = r * (-0.0018109987362847776 - r * 0.345319438275015);
    let third = r3 * (0.15928247963676367 - r * 0.08265469213583412);
    let fifth = r4 * (r * (0.04575048905248332 - r * 0.026378660354584978));
    let seventh = r4 * (r3 * (0.015643869615692096 - r * 0.009470883226797375));
    let upper = ((r0 + lead) + f64::from(k)) * y;
    let lower = ((first + fifth) + (seventh + (third + (r1 + tail)))) * y;
    let cell = (upper * 256.).round_ties_even() as i32;
    let rest = lower + (upper - f64::from(cell) / 256.);
    super::math_exp::pow_two_reduced(cell, rest)
}
