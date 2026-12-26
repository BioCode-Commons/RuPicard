//! Scalar exponential using the x86 Java 17 reduction for normal values.
//! Algorithm and polynomial reference:
//! https://github.com/openjdk/jdk17u/blob/master/src/hotspot/cpu/x86/macroAssembler_x86_exp.cpp

// Generate 2^(j/64) from six square roots of two at compile time.
// Each operand is in [1, 2] with 112 fractional bits, held in two
// 56-bit limbs. The largest intermediate has fewer than 116 bits.
const ONE: i128 = 1 << 112;
const fn product(a: i128, b: i128) -> i128 {
    let mask = (1 << 56) - 1;
    let (x, y) = (a >> 56, a & mask);
    let (z, w) = (b >> 56, b & mask);
    x * z + ((x * w + y * z + ((y * w) >> 56)) >> 56)
}

const fn sqrt_floor(x: i128) -> i128 {
    let mut left = ONE;
    let mut right = ONE * 2;
    while right > left + 1 {
        let mid = (left + right) >> 1;
        if product(mid, mid) <= x {
            left = mid;
        } else {
            right = mid;
        }
    }
    left
}

static GRID: [(f64, f64); 64] = {
    let mut step = 2 * ONE;
    let mut k = 0;
    while k < 6 {
        step = sqrt_floor(step);
        k += 1;
    }
    let mut result = [(0.0, 0.0); 64];
    let mut value = ONE;
    let mut j = 0;
    while j < result.len() {
        // Truncate the leading significand so the correction stays positive.
        let rounded = (value >> 60 << 60) as f64;
        let residual = value - rounded as i128;
        result[j] = (rounded / ONE as f64, residual as f64 / rounded);
        value = product(value, step);
        j += 1;
    }
    result
};

/// Preserve the multiply and add order when reconstructing exp(x).
/// The platform handles the extreme range, including subnormal results.
#[inline]
pub fn exp_f64(x: f64) -> f64 {
    if !(-708.0..=708.0).contains(&x) {
        return x.exp();
    }
    let m = (x * (64.0 * std::f64::consts::LOG2_E)).round_ties_even();
    let k = m as i32;
    let (base, tail) = GRID[(k & 63) as usize];
    // Split ln(2)/64 to keep the first reduction exact.
    let r = (x - m * 0.010830424696223417) - m * 2.572804622327669e-14;
    let square = r * r;
    let cube = r * square;
    let high = (cube * square) * (0.008333368243348653 + r * 0.001388874731341548);
    let mid = cube * (0.16666666666523347 + r * 0.04166666666952449);
    let correction = (((r + tail) + high) + mid) + square * 0.4999999999999999;
    // Normalize before scaling so even a tiny correction is not rounded
    // into the subnormal range when x is close to the lower limit.
    let normalized = base * correction + base;
    normalized * f64::from_bits((((k >> 6) + 1023) as u64) << 52)
}

// 2^(j/256), built independently at compile time using the same fixed-point
// square-root and product operations as the exp grid. Here we use the nearest
// leading significand and an additive (signed) residual.
static POW_TWO_GRID: [(f64, f64); 256] = {
    let mut step = 2 * ONE;
    let mut i = 0;
    while i < 8 {
        step = sqrt_floor(step);
        i += 1;
    }
    let mut table = [(0.0, 0.0); 256];
    let mut value = ONE;
    let mut j = 0;
    while j < table.len() {
        let leading = value as f64;
        let remainder = value - leading as i128;
        table[j] = (leading / ONE as f64, remainder as f64 / ONE as f64);
        value = product(value, step);
        j += 1;
    }
    table
};

/// Base-two specialization of Math.pow for normal copy-ratio values.
/// Write x = exponent + j/256 + r. The five coefficients are ln(2)^k/k!,
/// k = 1..5 rounded individually to binary64. At |r| <= 1/512, the omitted
/// series tail is less than 9e-21. Preserve operation order near half-ULP ties.
#[inline]
pub fn pow_two_f64(x: f64) -> f64 {
    if !(-1022.0..1024.0).contains(&x) {
        return x.exp2();
    }
    let n = (x * 256.0).round_ties_even() as i32;
    let r = x - f64::from(n) / 256.0;
    pow_two_reduced(n, r)
}

/// Common final step of the normal-range Java 17 x86 pow specializations.
#[inline]
pub(super) fn pow_two_reduced(n: i32, r: f64) -> f64 {
    let exponent = n >> 8;
    let (base, remainder) = POW_TWO_GRID[(n & 255) as usize];
    // Group degrees 2/3 and 4/5 separately so the small table correction
    // is applied to the linear term before either pair is accumulated.
    let square = r * r;
    let linear = (std::f64::consts::LN_2 * r) * base + remainder;
    let low = (0.24022650695910072 + r * 0.05550410866482158) * square * base;
    let high = (0.009618129107628477 + r * 0.0013333558146428443) * (square * square) * base;
    let normalized = base + ((linear + high) + low);
    if exponent == 1024 {
        (normalized * 2.0) * f64::from_bits(2046_u64 << 52)
    } else {
        normalized * f64::from_bits(((exponent + 1023) as u64) << 52)
    }
}
