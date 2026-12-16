//! Port of `picard/util/MathUtil.java` (owner: U-BASE).
//!
//! `round(double, int)` and `seq` have no caller and are not ported.
//!
//! What a method throws is a [`JavaException`]; a tool raises it with
//! [`throwable`](crate::picard::picard_exception::throwable). A method that needs `java.lang.Math`
//! asks Java (service family 4), a whole array at a time, and raises what it throws itself.
//!
//! An overload has its parameter types in its name. An array argument may be null, as in Java.
//! Arithmetic is in stock's order: sums run from the first element to the last, starting at 0.0.

use crate::picard::picard_exception::{picard_exception, throwable};
use rupicard_boundary::batch::Caps;
use rupicard_boundary::channel::{Channel, Fault, Transport};
use rupicard_boundary::value::Value;
use rupicard_boundary::wire::JavaString;
use rupicard_jdk::java::lang::math;
use rupicard_jdk::java::lang::throwable::JavaException;
use rupicard_jdk::java::util::{arrays, random::Random};
use rupicard_spi::functions::{self, Function, Permutations};
use rupicard_spi::runtime;
use std::borrow::Cow;
use std::sync::OnceLock;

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

/// Raises in Java what the arithmetic above threw.
fn raise<T: Transport, R>(
    ch: &mut Channel<T>,
    result: Result<R, JavaException>,
) -> Result<R, Fault> {
    result.map_err(|e| {
        let message = e.message.map(|m| JavaString(m.into_units()));
        throwable(ch, e.class, message.as_ref(), None)
    })
}

/// `function(x)` of one value.
fn math_of<T: Transport>(
    ch: &mut Channel<T>,
    caps: &Caps,
    function: Function,
    x: f64,
) -> Result<f64, Fault> {
    only(functions::math(ch, caps, function, &[x])?)
}

fn only(values: Vec<f64>) -> Result<f64, Fault> {
    match values[..] {
        [v] => Ok(v),
        _ => Err(Fault::Internal("not one value for one argument".into())),
    }
}

/// What the class initializer computes. Nobody can see when stock does, so it is asked for once, at
/// the first use.
#[derive(Clone, Copy)]
struct Constants {
    log_4: f64,
    e: f64,
    log_2: f64,
    log_e: f64,
    log_10: f64,
}

fn constants<T: Transport>(ch: &mut Channel<T>, caps: &Caps) -> Result<Constants, Fault> {
    static CONSTANTS: OnceLock<Constants> = OnceLock::new();
    if let Some(c) = CONSTANTS.get() {
        return Ok(*c);
    }
    let e = math_of(ch, caps, Function::Exp, 1.0)?;
    let logs = functions::math(ch, caps, Function::Log, &[4.0, 2.0, e, 10.0])?;
    let [log_4, log_2, log_e, log_10] = logs[..] else {
        return Err(Fault::Internal("not four values for four arguments".into()));
    };
    Ok(*CONSTANTS.get_or_init(|| Constants {
        log_4,
        e,
        log_2,
        log_e,
        log_10,
    }))
}

/// `LOG_4_BASE_E`: converts between the natural base and 4.
pub fn log_4_base_e<T: Transport>(ch: &mut Channel<T>, caps: &Caps) -> Result<f64, Fault> {
    Ok(constants(ch, caps)?.log_4)
}

/// `log10_1p(double)`.
pub fn log10_1p<T: Transport>(ch: &mut Channel<T>, caps: &Caps, x: f64) -> Result<f64, Fault> {
    Ok(math_of(ch, caps, Function::Log1p, x)? / constants(ch, caps)?.log_10)
}

/// `logLikelihoodsToProbs(double[])`, the old name of [`p_normalize_log_probability`].
pub fn log_likelihoods_to_probs<'a, T: Transport>(
    ch: &mut Channel<T>,
    caps: &Caps,
    likelihoods: impl Into<Option<&'a [f64]>>,
) -> Result<Vec<f64>, Fault> {
    p_normalize_log_probability(ch, caps, likelihoods)
}

/// `getProbabilityFromLog(double[])`.
pub fn get_probability_from_log<'a, T: Transport>(
    ch: &mut Channel<T>,
    caps: &Caps,
    l_likelihood: impl Into<Option<&'a [f64]>>,
) -> Result<Vec<f64>, Fault> {
    let l_likelihood = l_likelihood.into();
    let max_likelihood = raise(ch, max(l_likelihood))?;
    if max_likelihood < -300.0 {
        let message = runtime::format(
            ch,
            "Underflow detected, needed to calculate pow(10,x) with x=%f.",
            &[Value::Double(max_likelihood.to_bits())],
        )?;
        return Err(picard_exception(ch, &message));
    }
    let l_likelihood = raise(ch, array(l_likelihood, "lLikelihood"))?;
    functions::pow_of(ch, caps, 10.0, l_likelihood)
}

/// `getLogFromProbability(double[])`.
pub fn get_log_from_probability<'a, T: Transport>(
    ch: &mut Channel<T>,
    caps: &Caps,
    likelihood: impl Into<Option<&'a [f64]>>,
) -> Result<Vec<f64>, Fault> {
    let likelihood = raise(ch, array(likelihood.into(), "likelihood"))?;
    functions::math(ch, caps, Function::Log10, likelihood)
}

/// `pNormalizeLogProbability(double[])`.
pub fn p_normalize_log_probability<'a, T: Transport>(
    ch: &mut Channel<T>,
    caps: &Caps,
    l_posterior: impl Into<Option<&'a [f64]>>,
) -> Result<Vec<f64>, Fault> {
    let l_posterior = raise(ch, array(l_posterior.into(), "lPosterior"))?;
    if l_posterior.is_empty() {
        return Ok(Vec::new());
    }
    let bump = 300.0 - raise(ch, max(l_posterior))?;
    let bumped: Vec<f64> = l_posterior.iter().map(|l| l + bump).collect();
    let tmp = functions::pow_of(ch, caps, 10.0, &bumped)?;
    let total = raise(ch, sum(&tmp[..]))?;
    Ok(shares(&tmp, total))
}

/// `klDivergance(double[], double[])`: from `measured` to `distribution`.
pub fn kl_divergance<'a, 'b, T: Transport>(
    ch: &mut Channel<T>,
    caps: &Caps,
    measured: impl Into<Option<&'a [f64]>>,
    distribution: impl Into<Option<&'b [f64]>>,
) -> Result<f64, Fault> {
    let measured = raise(ch, array(measured.into(), "measured"))?;
    let distribution = raise(ch, array(distribution.into(), "distribution"))?;
    if measured.len() != distribution.len() {
        let message = format!(
            "length of measuered and distribution differ. Found {} and {}.",
            measured.len(),
            distribution.len()
        );
        let message = JavaString::of(&message);
        return Err(functions::validate_arg_failure(ch, Some(&message)));
    }
    let measured = raise(ch, p_normalize_vector(measured))?;
    let distribution = raise(ch, p_normalize_vector(distribution))?;
    let ratios = raise(ch, divide_arrays(&distribution[..], &measured[..]))?;
    let logs = LogMath::natural(ch, caps)?.get_log_values(ch, caps, &ratios[..])?;
    let products = raise(ch, multiply(&measured[..], &logs[..]))?;
    Ok(-raise(ch, sum(&products[..]))?)
}

/// `permute(double[], RandomDataGenerator)`: the array in a random order.
pub fn permute<'a, T: Transport>(
    ch: &mut Channel<T>,
    caps: &Caps,
    array: impl Into<Option<&'a [f64]>>,
    rdg: Option<&mut Permutations>,
) -> Result<Vec<f64>, Fault> {
    let values = raise(ch, self::array(array.into(), "array"))?;
    let n = values.len() as i32;
    let Some(rdg) = rdg else {
        let call = "org.apache.commons.math3.random.RandomDataGenerator.nextPermutation(int, int)";
        let thrown = null_pointer(&format!("invoke \"{call}\""), "rdg");
        return raise(ch, Err(thrown));
    };
    let drawn = rdg.next(ch, caps, (n, n), 1)?;
    drawn
        .iter()
        .flatten()
        .map(|&i| raise(ch, load(Some(values), i, "array")))
        .collect()
}

/// `MathUtil.LogMath`: sums and products of values that are kept as logarithms.
#[derive(Clone, Copy, Debug)]
pub struct LogMath {
    base: f64,
    log_of_base: f64,
    /// The function of `Math` that an instance has in place of a division by `log_of_base`.
    own: Option<Function>,
}

impl LogMath {
    /// `LOG_2_MATH`.
    pub fn log_2<T: Transport>(ch: &mut Channel<T>, caps: &Caps) -> Result<LogMath, Fault> {
        Ok(LogMath {
            base: 2.0,
            log_of_base: constants(ch, caps)?.log_2,
            own: None,
        })
    }

    /// `NATURAL_LOG_MATH`.
    pub fn natural<T: Transport>(ch: &mut Channel<T>, caps: &Caps) -> Result<LogMath, Fault> {
        let c = constants(ch, caps)?;
        Ok(LogMath {
            base: c.e,
            log_of_base: c.log_e,
            own: Some(Function::Log),
        })
    }

    /// `LOG_10_MATH`.
    pub fn log_10<T: Transport>(ch: &mut Channel<T>, caps: &Caps) -> Result<LogMath, Fault> {
        Ok(LogMath {
            base: 10.0,
            log_of_base: constants(ch, caps)?.log_10,
            own: Some(Function::Log10),
        })
    }

    /// `getLog_of_base()`.
    pub fn get_log_of_base(&self) -> f64 {
        self.log_of_base
    }

    /// `getNonLogValue(double)`.
    pub fn get_non_log_value<T: Transport>(
        &self,
        ch: &mut Channel<T>,
        caps: &Caps,
        log_value: f64,
    ) -> Result<f64, Fault> {
        only(functions::pow_of(ch, caps, self.base, &[log_value])?)
    }

    /// `getLogValue(double)`.
    pub fn get_log_value<T: Transport>(
        &self,
        ch: &mut Channel<T>,
        caps: &Caps,
        non_log_value: f64,
    ) -> Result<f64, Fault> {
        only(self.get_log_values(ch, caps, &[non_log_value][..])?)
    }

    /// `getLogValue(double[])`.
    pub fn get_log_values<'a, T: Transport>(
        &self,
        ch: &mut Channel<T>,
        caps: &Caps,
        non_log_array: impl Into<Option<&'a [f64]>>,
    ) -> Result<Vec<f64>, Fault> {
        let values = raise(ch, array(non_log_array.into(), "nonLogArray"))?;
        if let Some(function) = self.own {
            return functions::math(ch, caps, function, values);
        }
        let mut logs = functions::math(ch, caps, Function::Log, values)?;
        logs.iter_mut().for_each(|l| *l /= self.log_of_base);
        Ok(logs)
    }

    /// `mean(double...)`.
    pub fn mean<'a, T: Transport>(
        &self,
        ch: &mut Channel<T>,
        caps: &Caps,
        log_values: impl Into<Option<&'a [f64]>>,
    ) -> Result<f64, Fault> {
        let log_values = log_values.into();
        let sum = self.sum(ch, caps, log_values)?;
        let n = raise(ch, array(log_values, "logValues"))?.len() as i32;
        Ok(sum - self.get_log_value(ch, caps, n.into())?)
    }

    /// `sum(double...)`.
    pub fn sum<'a, T: Transport>(
        &self,
        ch: &mut Channel<T>,
        caps: &Caps,
        log_values: impl Into<Option<&'a [f64]>>,
    ) -> Result<f64, Fault> {
        let log_values = log_values.into();
        let scaling_factor = raise(ch, max(log_values))?;
        let values = raise(ch, array(log_values, "logValues"))?;
        let scaled: Vec<f64> = values.iter().map(|v| v - scaling_factor).collect();
        let mut simple_addition_result = 0.0;
        for v in functions::pow_of(ch, caps, self.base, &scaled)? {
            simple_addition_result += v;
        }
        Ok(self.get_log_value(ch, caps, simple_addition_result)? + scaling_factor)
    }

    /// `product(double...)`.
    pub fn product<'a>(
        &self,
        log_values: impl Into<Option<&'a [f64]>>,
    ) -> Result<f64, JavaException> {
        sum(log_values)
    }
}
