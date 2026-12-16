//! Port of `picard/util/MathUtil.java` (owner: U-BASE).
//!
//! Waiting for the B4 service: `log10_1p`, `logLikelihoodsToProbs`, `getProbabilityFromLog`,
//! `getLogFromProbability`, `pNormalizeLogProbability`, `klDivergance`, `permute`, `LOG_4_BASE_E`
//! and everything of `LogMath`. `round(double, int)` and `seq` have no caller.
//!
//! What a method throws is a [`JavaException`]; a tool raises it with
//! [`throwable`](crate::picard::picard_exception::throwable).
//!
//! An overload has its parameter types in its name. An array argument may be null, as in Java.
//! Arithmetic is in stock's order: sums run from the first element to the last, starting at 0.0.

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
    let max_p = MAX_PROB_BELOW_ONE;
    let min_p = (1.0 - MAX_PROB_BELOW_ONE) / f64::from(p_posterior.len() as i32 - 1);
    Ok(p_posterior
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
        .collect())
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
