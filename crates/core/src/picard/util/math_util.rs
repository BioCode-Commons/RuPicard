//! Native translation of picard.util.MathUtil.
use commons_math::random::RandomGenerator;
use rupicard_jdk::java::lang::math;
use rupicard_jdk::java::lang::throwable::JavaException;
use rupicard_jdk::java::util::{arrays, random::Random};
use std::borrow::Cow;

fn illegal_argument(message: &str) -> JavaException {
    JavaException {
        class: "java.lang.IllegalArgumentException",
        message: Some(message.into()),
    }
}

fn null_pointer(action: &str, var: &str) -> JavaException {
    JavaException {
        class: "java.lang.NullPointerException",
        message: Some(format!("Cannot {action} because \"{var}\" is null").into()),
    }
}

/// The element types of Java's arrays, as the JVM names them in its messages.
trait Element: Copy {
    const KIND: &'static str;
}

impl Element for f64 {
    const KIND: &'static str = "double";
}
impl Element for i64 {
    const KIND: &'static str = "long";
}
impl Element for i32 {
    const KIND: &'static str = "int";
}
impl Element for i16 {
    const KIND: &'static str = "short";
}
impl Element for i8 {
    const KIND: &'static str = "byte/boolean";
}

/// `arr.length`, and the array now known not to be null; `var` is what the JVM calls it.
fn array<'a, T>(arr: Option<&'a [T]>, var: &str) -> Result<&'a [T], JavaException> {
    arr.ok_or_else(|| null_pointer("read the array length", var))
}

/// `arr[i]`.
fn load<T: Element>(arr: Option<&[T]>, i: i32, var: &str) -> Result<T, JavaException> {
    let arr = arr.ok_or_else(|| null_pointer(&format!("load from {} array", T::KIND), var))?;
    usize::try_from(i)
        .ok()
        .and_then(|at| arr.get(at))
        .copied()
        .ok_or_else(|| JavaException {
            class: "java.lang.ArrayIndexOutOfBoundsException",
            message: Some(format!("Index {i} out of bounds for length {}", arr.len()).into()),
        })
}

/// The double value closest to one but still less than one.
pub const MAX_PROB_BELOW_ONE: f64 = 0.9999999999999999;

/// `mean(double[], int, int)`: the mean of `[start, stop)`.
pub fn mean_range<'a>(
    r#in: impl Into<Option<&'a [f64]>>,
    start: i32,
    stop: i32,
) -> Result<f64, JavaException> {
    let r#in = r#in.into();
    let mut total = 0.0;
    for i in start..stop {
        total += load(r#in, i, "in")?;
    }
    Ok(total / f64::from(stop.wrapping_sub(start)))
}

/// `mean(double[])`.
pub fn mean<'a>(r#in: impl Into<Option<&'a [f64]>>) -> Result<f64, JavaException> {
    let r#in = array(r#in.into(), "in")?;
    mean_range(r#in, 0, r#in.len() as i32)
}

/// `stddev(double[], int, int)`: of `[start, stop)`.
pub fn stddev_range<'a>(
    r#in: impl Into<Option<&'a [f64]>>,
    start: i32,
    stop: i32,
) -> Result<f64, JavaException> {
    let r#in = r#in.into();
    stddev_range_mean(r#in, start, stop, mean_range(r#in, start, stop)?)
}

/// `stddev(double[], int, int, double)`.
pub fn stddev_range_mean<'a>(
    r#in: impl Into<Option<&'a [f64]>>,
    start: i32,
    stop: i32,
    mean: f64,
) -> Result<f64, JavaException> {
    let r#in = r#in.into();
    let mut total = 0.0;
    for i in start..stop {
        let x = load(r#in, i, "in")?;
        total += x * x;
    }
    Ok(math::sqrt(
        total / f64::from(stop.wrapping_sub(start)) - mean * mean,
    ))
}

/// `stddev(double[], double)`.
pub fn stddev<'a>(r#in: impl Into<Option<&'a [f64]>>, mean: f64) -> Result<f64, JavaException> {
    let r#in = array(r#in.into(), "in")?;
    stddev_range_mean(r#in, 0, r#in.len() as i32, mean)
}

/// `compare(int, int)`.
pub fn compare(v1: i32, v2: i32) -> i32 {
    match v1.cmp(&v2) {
        std::cmp::Ordering::Less => -1,
        std::cmp::Ordering::Equal => 0,
        std::cmp::Ordering::Greater => 1,
    }
}

/// `median(double...)`.
pub fn median<'a>(r#in: impl Into<Option<&'a [f64]>>) -> Result<f64, JavaException> {
    let mut data = array(r#in.into(), "in")?.to_vec();
    if data.is_empty() {
        return Err(illegal_argument(
            "Attempting to find the median of an empty array",
        ));
    }
    arrays::sort_f64(&mut data);
    let middle = data.len() / 2;
    Ok(if data.len() % 2 == 1 {
        data[middle]
    } else {
        (data[middle - 1] + data[middle]) / 2.0
    })
}

/// `percentageOrNull(Long, Long)`: a ratio, not a percentage; null when an argument is null or the
/// denominator is zero.
pub fn percentage_or_null(numerator: Option<i64>, denominator: Option<i64>) -> Option<f64> {
    match (numerator, denominator) {
        (Some(n), Some(d)) if d != 0 => Some(n as f64 / d as f64),
        _ => None,
    }
}

/// `divide(double, double)`: 0.0 when the denominator is within 0.000001 of zero, or NaN.
pub fn divide(numerator: f64, denominator: f64) -> f64 {
    if math::abs_f64(0.0 - denominator) > 0.000001 {
        numerator / denominator
    } else {
        0.0
    }
}

/// `capFromBelow(double[], double)`.
pub fn cap_from_below<'a>(
    nums: impl Into<Option<&'a [f64]>>,
    floor: f64,
) -> Result<Vec<f64>, JavaException> {
    let nums = array(nums.into(), "nums")?;
    Ok(nums.iter().map(|&n| math::max_f64(n, floor)).collect())
}

/// `capFromAbove(double[], double)`.
pub fn cap_from_above<'a>(
    nums: impl Into<Option<&'a [f64]>>,
    top: f64,
) -> Result<Vec<f64>, JavaException> {
    let nums = array(nums.into(), "nums")?;
    Ok(nums.iter().map(|&n| math::min_f64(n, top)).collect())
}

/// The index of the first element that `better` prefers to all before it. A NaN is never better,
/// and nothing is better than a NaN at index 0.
fn index_of_best<T: Element>(
    nums: Option<&[T]>,
    better: impl Fn(&T, &T) -> bool,
) -> Result<i32, JavaException> {
    let mut best = load(nums, 0, "nums")?;
    let mut index = 0;
    for (i, next) in nums.unwrap_or_default().iter().enumerate().skip(1) {
        if better(next, &best) {
            best = *next;
            index = i as i32;
        }
    }
    Ok(index)
}

/// `indexOfMax(double[])`.
pub fn index_of_max<'a>(nums: impl Into<Option<&'a [f64]>>) -> Result<i32, JavaException> {
    index_of_best(nums.into(), f64::gt)
}

/// `indexOfMax(long[])`.
pub fn index_of_max_i64<'a>(nums: impl Into<Option<&'a [i64]>>) -> Result<i32, JavaException> {
    index_of_best(nums.into(), i64::gt)
}

/// `indexOfMin(double[])`.
pub fn index_of_min<'a>(nums: impl Into<Option<&'a [f64]>>) -> Result<i32, JavaException> {
    index_of_best(nums.into(), f64::lt)
}

/// `indexOfMin(int[])`.
pub fn index_of_min_i32<'a>(nums: impl Into<Option<&'a [i32]>>) -> Result<i32, JavaException> {
    index_of_best(nums.into(), i32::lt)
}

/// `max(double[])`.
pub fn max<'a>(nums: impl Into<Option<&'a [f64]>>) -> Result<f64, JavaException> {
    let nums = nums.into();
    load(nums, index_of_max(nums)?, "nums")
}

/// `max(long[])`.
pub fn max_i64<'a>(nums: impl Into<Option<&'a [i64]>>) -> Result<i64, JavaException> {
    let nums = nums.into();
    load(nums, index_of_max_i64(nums)?, "nums")
}

/// `min(double[])`.
pub fn min<'a>(nums: impl Into<Option<&'a [f64]>>) -> Result<f64, JavaException> {
    let nums = nums.into();
    load(nums, index_of_min(nums)?, "nums")
}

/// `min(int[])`.
pub fn min_i32<'a>(nums: impl Into<Option<&'a [i32]>>) -> Result<i32, JavaException> {
    let nums = nums.into();
    load(nums, index_of_min_i32(nums)?, "nums")
}

/// `min(short[])`.
pub fn min_i16<'a>(nums: impl Into<Option<&'a [i16]>>) -> Result<i16, JavaException> {
    let nums = nums.into();
    load(nums, index_of_best(nums, i16::lt)?, "nums")
}

/// `min(byte[])`.
pub fn min_i8<'a>(nums: impl Into<Option<&'a [i8]>>) -> Result<i8, JavaException> {
    let nums = nums.into();
    load(nums, index_of_best(nums, i8::lt)?, "nums")
}

/// `subtractMax(double[])`: adds the negated maximum to every element.
pub fn subtract_max<'a>(
    log_likelihoods: impl Into<Option<&'a [f64]>>,
) -> Result<Vec<f64>, JavaException> {
    let log_likelihoods = log_likelihoods.into();
    let max = max(log_likelihoods)?;
    sum_scalar(log_likelihoods, -max)
}

/// `promote(int[])`.
pub fn promote<'a>(is: impl Into<Option<&'a [i32]>>) -> Result<Vec<f64>, JavaException> {
    Ok(array(is.into(), "is")?.iter().map(|&i| i.into()).collect())
}

/// `op` on two arrays, element by element; `names` are their parameter names.
fn pairwise(
    lhs: Option<&[f64]>,
    rhs: Option<&[f64]>,
    names: [&str; 2],
    op: impl Fn(f64, f64) -> f64,
) -> Result<Vec<f64>, JavaException> {
    let lhs = array(lhs, names[0])?;
    let rhs = array(rhs, names[1])?;
    if lhs.len() != rhs.len() {
        return Err(illegal_argument("Arrays must be of same length."));
    }
    Ok(lhs.iter().zip(rhs).map(|(&l, &r)| op(l, r)).collect())
}

/// `divide(double[], double[])`.
pub fn divide_arrays<'a, 'b>(
    numerators: impl Into<Option<&'a [f64]>>,
    denominators: impl Into<Option<&'b [f64]>>,
) -> Result<Vec<f64>, JavaException> {
    pairwise(
        numerators.into(),
        denominators.into(),
        ["numerators", "denominators"],
        |n, d| n / d,
    )
}

/// `multiply(double[], double[])`.
pub fn multiply<'a, 'b>(
    lhs: impl Into<Option<&'a [f64]>>,
    rhs: impl Into<Option<&'b [f64]>>,
) -> Result<Vec<f64>, JavaException> {
    pairwise(lhs.into(), rhs.into(), ["lhs", "rhs"], |l, r| l * r)
}

/// `sum(double[], double[])`.
pub fn sum_arrays<'a, 'b>(
    lhs: impl Into<Option<&'a [f64]>>,
    rhs: impl Into<Option<&'b [f64]>>,
) -> Result<Vec<f64>, JavaException> {
    pairwise(lhs.into(), rhs.into(), ["lhs", "rhs"], |l, r| l + r)
}

/// `sum(double[], double)`.
pub fn sum_scalar<'a>(
    lhs: impl Into<Option<&'a [f64]>>,
    rhs: f64,
) -> Result<Vec<f64>, JavaException> {
    Ok(array(lhs.into(), "lhs")?.iter().map(|l| l + rhs).collect())
}

/// `sum(double[])`. The for-each loop's copy of the array has no name in the class file.
pub fn sum<'a>(arr: impl Into<Option<&'a [f64]>>) -> Result<f64, JavaException> {
    let mut result = 0.0;
    for next in array(arr.into(), "<local3>")? {
        result += next;
    }
    Ok(result)
}

/// `sum(long[], int, int)`: the sum of `[start, stop)`, which wraps.
pub fn sum_range<'a>(
    arr: impl Into<Option<&'a [i64]>>,
    start: i32,
    stop: i32,
) -> Result<i64, JavaException> {
    let arr = arr.into();
    let mut result = 0i64;
    for i in start..stop {
        result = result.wrapping_add(load(arr, i, "arr")?);
    }
    Ok(result)
}

/// `pNormalizeVector(double[])`: each element's share of the total, kept within
/// `[(1 - MAX_PROB_BELOW_ONE) / (length - 1), MAX_PROB_BELOW_ONE]`. For one element the lower
/// limit is infinite, so a share that is not above the upper limit becomes infinite.
pub fn p_normalize_vector<'a>(
    p_posterior: impl Into<Option<&'a [f64]>>,
) -> Result<Vec<f64>, JavaException> {
    let p_posterior = array(p_posterior.into(), "pPosterior")?;
    let total = sum(p_posterior)?;
    Ok(shares(p_posterior, total))
}

fn shares(values: &[f64], total: f64) -> Vec<f64> {
    let max_p = MAX_PROB_BELOW_ONE;
    let min_p = (1.0 - MAX_PROB_BELOW_ONE) / f64::from(values.len() as i32 - 1);
    values
        .iter()
        .map(|p| {
            let share = p / total;
            if share > max_p {
                max_p
            } else if share < min_p {
                min_p
            } else {
                share
            }
        })
        .collect()
}

/// `round(double...)`: `Math.round` of each element.
pub fn round<'a>(input: impl Into<Option<&'a [f64]>>) -> Result<Vec<i64>, JavaException> {
    let input = array(input.into(), "input")?;
    Ok(input.iter().map(|&d| math::round_f64(d)).collect())
}

/// `randomSublist(List, int, Random)`: `n` elements in their order in the list, or, when it has no
/// more than `n`, the list itself (borrowed).
pub fn random_sublist<'a, T: Clone>(
    list: impl Into<Option<&'a [T]>>,
    n: i32,
    random: Option<&mut Random>,
) -> Result<Cow<'a, [T]>, JavaException> {
    let list = list
        .into()
        .ok_or_else(|| null_pointer("invoke \"java.util.List.size()\"", "list"))?;
    let mut available_elements = list.len() as i32;
    if available_elements <= n {
        return Ok(Cow::Borrowed(list));
    }
    if n < 0 {
        return Err(illegal_argument(&format!("Illegal Capacity: {n}")));
    }
    let random =
        random.ok_or_else(|| null_pointer("invoke \"java.util.Random.nextDouble()\"", "random"))?;
    let mut still_needed = n;
    let mut short_list = Vec::with_capacity(n as usize);
    for element in list {
        if random.nextDouble() < f64::from(still_needed) / f64::from(available_elements) {
            short_list.push(element.clone());
            still_needed -= 1;
        }
        if still_needed == 0 {
            break;
        }
        available_elements -= 1;
    }
    Ok(Cow::Owned(short_list))
}

/// The original static utility class has a no-op constructor.
#[derive(Default)]
pub struct MathUtil;
impl MathUtil {
    pub fn new() -> Self {
        Self
    }
}

fn error(class: &'static str, message: impl Into<String>) -> JavaException {
    let message: String = message.into();
    JavaException {
        class,
        message: Some(message.into()),
    }
}
fn decimal_input(x: f64) -> Result<(), JavaException> {
    if x.is_finite() {
        Ok(())
    } else {
        Err(error("java.lang.NumberFormatException", "Infinite or NaN"))
    }
}
/// BigDecimal(double) preserves the exact binary input. Even the smallest
/// subnormal has at most 1074 fractional decimal places. Round the magnitude
/// half up and convert the scaled integer back with a single binary rounding.
pub fn round_precision(num: f64, precision: i32) -> Result<f64, JavaException> {
    decimal_input(num)?;
    if num == 0.0 {
        return Ok(0.0);
    }
    let text = format!("{:.1074}", num.abs());
    let (whole, frac) = text.split_once('.').unwrap();
    let scale = frac.trim_end_matches('0').len() as i64;
    let p = i64::from(precision);
    let drop = scale - p;
    if drop > i64::from(i32::MAX) {
        return Err(error("java.lang.ArithmeticException", "Underflow"));
    }
    // BigInteger stores the magnitude in at most i32::MAX bits.
    if drop.abs() > 646_456_992
        || (p > scale
            && num.abs().log2() + p as f64 * std::f64::consts::LOG2_10 >= f64::from(i32::MAX))
    {
        return Err(error(
            "java.lang.ArithmeticException",
            "BigInteger would overflow supported range",
        ));
    }
    if p >= scale {
        return Ok(num);
    }
    let Ok(cut) = usize::try_from(whole.len() as i64 + p) else {
        return Ok(0.0);
    };
    let mut digits: Vec<_> = whole.bytes().chain(frac.bytes()).collect();
    let mut carry = digits[cut] >= b'5';
    digits.truncate(cut);
    if carry {
        for d in digits.iter_mut().rev() {
            if *d != b'9' {
                *d += 1;
                carry = false;
                break;
            }
            *d = b'0';
        }
        if carry {
            digits.insert(0, b'1')
        }
    }
    if digits.iter().all(|d| *d == b'0') {
        return Ok(0.0);
    }
    let coefficient = std::str::from_utf8(&digits).unwrap();
    Ok(format!("{coefficient}e{}", -p)
        .parse::<f64>()
        .unwrap()
        .copysign(num))
}
/// Repeated exact decimal addition is equivalent to one rounding of from + i * by.
pub fn seq(from: f64, to: f64, by: f64) -> Result<Vec<f64>, JavaException> {
    if (from < to && by <= 0.0) || (from > to && by >= 0.0) {
        return Ok(Vec::new());
    }
    let n = (((to - from) / by).floor() as i32).wrapping_add(1);
    let len = usize::try_from(n)
        .map_err(|_| error("java.lang.NegativeArraySizeException", n.to_string()))?;
    if n >= i32::MAX - 1 {
        return Err(error(
            "java.lang.OutOfMemoryError",
            "Requested array size exceeds VM limit",
        ));
    }
    let mut results = Vec::new();
    results
        .try_reserve_exact(len)
        .map_err(|_| error("java.lang.OutOfMemoryError", "Java heap space"))?;
    decimal_input(from)?;
    decimal_input(by)?;
    for i in 0..n {
        let value = by.mul_add(f64::from(i), from);
        results.push(if value == 0.0 { 0.0 } else { value });
    }
    Ok(results)
}

pub const LOG_4_BASE_E: f64 = 2.0 * std::f64::consts::LN_2;
pub fn log10_1p(x: f64) -> f64 {
    x.ln_1p() / LOG_10_MATH.log_of_base
}

pub fn log_likelihoods_to_probs<'a>(
    likelihoods: impl Into<Option<&'a [f64]>>,
) -> Result<Vec<f64>, JavaException> {
    p_normalize_log_probability(likelihoods)
}
pub fn get_probability_from_log<'a>(
    likelihood: impl Into<Option<&'a [f64]>>,
) -> Result<Vec<f64>, JavaException> {
    let values = likelihood.into();
    let largest = max(values)?;
    if largest < -300.0 {
        let value = if largest.is_infinite() {
            "-Infinity".to_owned()
        } else {
            format!("{largest:.6}")
        };
        return Err(error(
            "picard.PicardException",
            format!("Underflow detected, needed to calculate pow(10,x) with x={value}."),
        ));
    }
    Ok(values.unwrap().iter().map(|&x| 10.0f64.powf(x)).collect())
}
pub fn get_log_from_probability<'a>(
    likelihood: impl Into<Option<&'a [f64]>>,
) -> Result<Vec<f64>, JavaException> {
    LOG_10_MATH.get_log_values(array(likelihood.into(), "likelihood")?)
}
pub fn p_normalize_log_probability<'a>(
    posterior: impl Into<Option<&'a [f64]>>,
) -> Result<Vec<f64>, JavaException> {
    let values = array(posterior.into(), "lPosterior")?;
    if values.is_empty() {
        return Ok(Vec::new());
    }
    let bump = 300.0 - max(values)?;
    let tmp: Vec<_> = values.iter().map(|&x| 10.0f64.powf(x + bump)).collect();
    Ok(shares(&tmp, sum(tmp.as_slice())?))
}
pub fn kl_divergance<'a, 'b>(
    measured: impl Into<Option<&'a [f64]>>,
    distribution: impl Into<Option<&'b [f64]>>,
) -> Result<f64, JavaException> {
    let m = array(measured.into(), "measured")?;
    let d = array(distribution.into(), "distribution")?;
    if m.len() != d.len() {
        return Err(illegal_argument(&format!(
            "length of measuered and distribution differ. Found {} and {}.",
            m.len(),
            d.len()
        )));
    }
    let nm = p_normalize_vector(m)?;
    let nd = p_normalize_vector(d)?;
    let div = divide_arrays(nd.as_slice(), nm.as_slice())?;
    let log = NATURAL_LOG_MATH.get_log_values(div.as_slice())?;
    let products = multiply(nm.as_slice(), log.as_slice())?;
    Ok(-sum(products.as_slice())?)
}
pub fn permute<'a>(
    values: impl Into<Option<&'a [f64]>>,
    rdg: Option<&mut dyn RandomGenerator>,
) -> Result<Vec<f64>, JavaException> {
    let values = array(values.into(), "array")?;
    let n = values.len() as i32;
    let rng=rdg.ok_or_else(||null_pointer("invoke \"org.apache.commons.math3.random.RandomDataGenerator.nextPermutation(int, int)\"","rdg"))?;
    let indices = rng.next_permutation(n, n).map_err(|_| {
        error(
            "org.apache.commons.math3.exception.NotStrictlyPositiveException",
            "permutation size (0)",
        )
    })?;
    Ok(indices.into_iter().map(|i| values[i as usize]).collect())
}

#[derive(Clone, Copy)]
enum LogKind {
    Generic,
    Natural,
    Decimal,
}
#[derive(Clone, Copy)]
pub struct LogMath {
    base: f64,
    log_of_base: f64,
    kind: LogKind,
}
pub const LOG_2_MATH: LogMath = LogMath {
    base: 2.0,
    log_of_base: std::f64::consts::LN_2,
    kind: LogKind::Generic,
};
pub const NATURAL_LOG_MATH: LogMath = LogMath {
    base: std::f64::consts::E,
    log_of_base: 1.0,
    kind: LogKind::Natural,
};
pub const LOG_10_MATH: LogMath = LogMath {
    base: 10.0,
    log_of_base: std::f64::consts::LN_10,
    kind: LogKind::Decimal,
};
/// Implementations of the two anonymous getLogValue overrides.
pub struct NaturalLog;
impl NaturalLog {
    pub fn get_log_value(value: f64) -> f64 {
        commons_math::special::natural_log(value)
    }
}
pub struct Log10;
impl Log10 {
    pub fn get_log_value(value: f64) -> f64 {
        commons_math::special::log10(value)
    }
}
impl LogMath {
    pub fn new(base: f64) -> Self {
        Self {
            base,
            log_of_base: base.ln(),
            kind: LogKind::Generic,
        }
    }
    pub fn get_log_of_base(&self) -> f64 {
        self.log_of_base
    }
    pub fn get_non_log_value(&self, value: f64) -> f64 {
        if value.is_nan() || (value.is_infinite() && self.base.abs() == 1.0) {
            f64::NAN
        } else {
            self.base.powf(value)
        }
    }
    pub fn get_log_value(&self, value: f64) -> f64 {
        match self.kind {
            LogKind::Generic => value.ln() / self.log_of_base,
            LogKind::Natural => NaturalLog::get_log_value(value),
            LogKind::Decimal => Log10::get_log_value(value),
        }
    }
    pub fn get_log_values<'a>(
        &self,
        values: impl Into<Option<&'a [f64]>>,
    ) -> Result<Vec<f64>, JavaException> {
        Ok(array(values.into(), "nonLogArray")?
            .iter()
            .map(|&v| self.get_log_value(v))
            .collect())
    }
    pub fn mean<'a>(&self, values: impl Into<Option<&'a [f64]>>) -> Result<f64, JavaException> {
        let values = values.into();
        Ok(self.sum(values)? - self.get_log_value(values.unwrap().len() as f64))
    }
    pub fn sum<'a>(&self, values: impl Into<Option<&'a [f64]>>) -> Result<f64, JavaException> {
        let values = values.into();
        let scale = max(values)?;
        let mut accumulated = 0.0;
        for &v in values.unwrap() {
            accumulated += self.get_non_log_value(v - scale)
        }
        Ok(self.get_log_value(accumulated) + scale)
    }
    pub fn product<'a>(&self, values: impl Into<Option<&'a [f64]>>) -> Result<f64, JavaException> {
        sum(values)
    }
}
