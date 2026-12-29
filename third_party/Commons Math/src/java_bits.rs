// Adapted in Rust from Apache Commons Math 3.6.1. See LICENSE.txt and NOTICE.txt.
//! Compare 54 operations with Java bit for bit, treating all NaNs as equal.
//!
//! A line of `java_bits.tsv` is a function, its arguments, `=` and the result of Java: a double
//! as the 16 digits of its bits, `nan` for every NaN, `err` for an exception. Longer results are
//! folded into one number. Names with `35` were run with the Commons Math 3.5 of GATK 4.7.0.0,
//! `jama` with the JAMA beside it, the others with the 3.6.1 of Picard 3.5.0, all on Java 17.
//! `JAVA_BITS` can name a longer table of this form.
#![cfg(test)]
use crate::random::{MersenneTwister, RandomGenerator, Well19937c};
use crate::{combinatorics, distribution as d, exponential, inference, integration, linear};
use crate::{logarithm, optim, special};
use std::fmt::Display;

#[test]
fn results_have_the_bits_of_java() {
    let short = concat!(env!("CARGO_MANIFEST_DIR"), "/src/java_bits.tsv");
    let path = std::env::var("JAVA_BITS").unwrap_or(short.into());
    let table = std::fs::read_to_string(path).expect("the table of results");
    let mut cases = std::collections::BTreeMap::new();
    let mut different = Vec::new();
    for line in table.lines().filter(|line| !line.starts_with('#')) {
        let (call, expected) = line.split_once(" = ").expect("a result");
        let arguments: Vec<&str> = call.split(' ').collect();
        *cases.entry(arguments[0]).or_insert(0) += 1;
        let actual = evaluate(&arguments);
        if actual != expected {
            different.push(format!("{call} = {actual}, Java {expected}"));
        }
    }
    assert!(different.is_empty(), "{}", different.join("\n"));
    assert_eq!(cases.len(), 54);
    assert!(cases.values().all(|&n| n >= 12), "{cases:?}");
}

fn f(s: &str) -> f64 {
    f64::from_bits(u64::from_str_radix(s, 16).expect("the bits of a double"))
}
fn i(s: &str) -> i32 {
    s.parse().expect("an int")
}
fn l(s: &str) -> i64 {
    s.parse().expect("a long")
}
fn h(x: f64) -> String {
    if x.is_nan() {
        "nan".into()
    } else {
        format!("{:016x}", x.to_bits())
    }
}
fn r<E>(x: Result<f64, E>) -> String {
    x.map_or("err".into(), h)
}
fn n<T: Display, E>(x: Result<T, E>) -> String {
    x.map_or("err".into(), |x| x.to_string())
}
fn join(values: impl Iterator<Item = String>) -> String {
    values.collect::<Vec<_>>().join(",")
}
const SEED: u64 = 0xcbf2_9ce4_8422_2325;
fn fold(h: u64, v: u64) -> u64 {
    (h ^ v).wrapping_mul(0x100_0000_01b3)
}
fn hash<'a>(rows: impl IntoIterator<Item = &'a [f64]>) -> String {
    let values = rows.into_iter().flatten();
    let sum = values.fold(SEED, |h, x| {
        fold(h, if x.is_nan() { u64::MAX } else { x.to_bits() })
    });
    format!("{sum:016x}")
}
fn hash_rows(m: &[Vec<f64>]) -> String {
    hash(m.iter().map(Vec::as_slice))
}

fn counts(a: &[&str]) -> (Vec<f64>, Vec<i64>) {
    let (expected, observed) = a[2..].split_at(i(a[1]) as usize);
    let expected = expected.iter().map(|s| f(s)).collect();
    (expected, observed.iter().map(|s| l(s)).collect())
}

/// `NAME seed rows columns kind`.
fn matrix(a: &[&str]) -> Vec<Vec<f64>> {
    let mut g = Well19937c::from_i64(l(a[1]));
    let (rows, columns, kind) = (i(a[2]) as usize, i(a[3]) as usize, i(a[4]));
    let mut m = vec![vec![0.0; columns]; rows];
    for j in 0..rows {
        for k in 0..columns {
            let x = g.next_double() - 0.5;
            m[j][k] = match kind {
                0 => x,
                1 => (x * 5.0).floor(),
                2 => x * 2.0_f64.powi(g.next_int(121).expect("a bound") - 60),
                _ if j > 1 => m[j - 2][k],
                _ => x,
            };
        }
    }
    m
}

fn stream(mut g: impl RandomGenerator, bounds: &[&str]) -> String {
    let mut sum = SEED;
    for _ in 0..700 {
        // Java folds the sign of the int into the upper half.
        sum = fold(sum, i64::from(g.next_u32() as i32) as u64);
    }
    for _ in 0..20 {
        sum = fold(sum, g.next_double().to_bits());
    }
    for bound in bounds {
        sum = fold(sum, g.next_int(i(bound)).expect("a bound") as u64);
    }
    format!("{sum:016x}")
}

fn jama(rows: &[Vec<f64>]) -> String {
    let mut a = linear::JamaMatrix::new(rows.len());
    for (j, row) in rows.iter().enumerate() {
        a[j].copy_from_slice(row);
    }
    let hash = |m: &linear::JamaMatrix| hash((0..rows.len()).map(|j| &m[j]));
    let lu = a.lu();
    let inverse = lu.inverse().map_or("err".into(), |m| hash(&m));
    let product = hash(&a.timesTranspose());
    a.timesEquals(3.7);
    format!("{},{inverse},{product},{}", h(lu.det()), hash(&a))
}

fn brent(a: &[&str]) -> String {
    let c: Vec<f64> = a[2..9].iter().map(|s| f(s)).collect();
    let objective = |x: f64| {
        let y = x - c[5];
        Ok::<_, ()>(match i(a[1]) {
            0 => -(y * y),
            1 => y * y * (c[6] - y),
            2 => -y.abs(),
            _ => (y * c[6]).floor(),
        })
    };
    let evaluations = i(a[9]) as usize;
    match optim::maximize(objective, c[0], c[1], c[2], c[3], c[4], evaluations) {
        Ok(best) => format!("{},{}", h(best.point), h(best.value)),
        Err(_) => "err".into(),
    }
}

fn evaluate(a: &[&str]) -> String {
    let binomial = || d::BinomialDistribution::new(i(a[1]), f(a[2]));
    let normal35 = || d::NormalDensity35::new(f(a[2]));
    let log_normal35 = || d::LogNormalDistribution35::new(f(a[1]), f(a[2]));
    let poisson35 = || d::PoissonDistribution35::new(f(a[1]));
    let numbers = |from: usize| a[from..].iter().map(|s| f(s)).collect::<Vec<_>>();
    match a[0] {
        "fexp" => h(exponential::fast_exp(f(a[1]))),
        "fexp35" => h(special::fast_exp_35(f(a[1]))),
        "fexpm135" => h(exponential::expm1_nonnegative_35(f(a[1]))),
        "flog" => h(logarithm::ln(f(a[1]))),
        "flog35" => h(special::fast_log_35(f(a[1]))),
        "flog1p" => h(logarithm::ln1p(f(a[1]))),
        "fhyp35" => h(special::fast_hypot_35(f(a[1]), f(a[2]))),
        "nlog" => h(logarithm::natural_log(f(a[1]))),
        "nlog10" => h(logarithm::log10(f(a[1]))),
        "erf35" => r(special::erf_35(f(a[1]))),
        "erfinv" => h(special::erf_inv(f(a[1]))),
        "digamma" => r(special::digamma(f(a[1]))),
        "lgamma" => h(special::log_gamma(f(a[1]))),
        "lbeta35" => h(special::log_beta_35(f(a[1]), f(a[2]))),
        "rb" => r(special::regularized_beta(
            f(a[1]),
            i(a[2]) as u32,
            i(a[3]) as u32,
        )),
        "rb35" => r(special::regularized_beta_35(
            f(a[1]),
            i(a[2]) as u32,
            i(a[3]) as u32,
        )),
        "chicdf35" => r(special::chi_square_cdf_35(i(a[1]) as usize, f(a[2]))),
        "chi135" => r(special::chi_square_one_cdf_35(f(a[1]))),
        "bc" => r(binomial().and_then(|b| b.cumulative_probability(i(a[3])))),
        "bi" => n(binomial().and_then(|b| b.inverse_cumulative_probability(f(a[3])))),
        "bs" => binomial().map_or("err".into(), |b| {
            let mut g = Well19937c::from_i64(l(a[3]));
            join((0..i(a[4])).map(|_| n(b.sample(&mut g))))
        }),
        "blp35" => r(binomial().map(|b| b.log_probability_35(i(a[3])))),
        "bp35" => r(binomial().map(|b| b.probability_35(i(a[3])))),
        "nicp" => d::NormalDistribution::new(f(a[1]), f(a[2])).map_or("err".into(), |normal| {
            r(normal.inverse_cumulative_probability(f(a[3])))
        }),
        "ndens35" => r(normal35().map(|x| x.density(f(a[1]), f(a[3])))),
        "nldens35" => r(normal35().map(|x| x.log_density(f(a[1]), f(a[3])))),
        "ncdf35" => normal35().map_or("err".into(), |x| {
            r(x.cumulative_probability(f(a[1]), f(a[3])))
        }),
        "lncdf35" => log_normal35().map_or("err".into(), |x| r(x.cumulative_probability(f(a[3])))),
        "lnmean35" => r(log_normal35().map(|x| x.numerical_mean())),
        "lnvar35" => r(log_normal35().map(|x| x.numerical_variance())),
        "pcdf35" => r(poisson35().and_then(|x| x.cumulative_probability(i(a[2])))),
        "picp35" => n(poisson35().and_then(|x| x.inverse_cumulative_probability(f(a[2])))),
        "hlp" => r(
            d::HypergeometricDistribution::new(i(a[1]), i(a[2]), i(a[3]))
                .map(|x| x.log_probability(i(a[4]))),
        ),
        "tcdf" => r(d::student_t_cumulative_probability(f(a[1]), i(a[2]))),
        "bld" => r(d::beta_log_density_unit_second_shape(f(a[1]), f(a[2]))),
        "ibeta35" => r(d::inverse_beta_35(f(a[1]), i(a[2]) as u32, i(a[3]) as u32)),
        "sexp" => {
            let mut g = Well19937c::from_i64(l(a[1]));
            let draws: Vec<f64> = (0..i(a[2]))
                .map(|_| d::sample_standard_exponential(|| g.next_double()))
                .collect();
            hash([draws.as_slice()])
        }
        "logfact" => h(combinatorics::factorial_log(i(a[1]) as u32)),
        "bcoef" => n(combinatorics::binomial_coefficient(i(a[1]), i(a[2]))),
        "bcoefl" => r(combinatorics::binomial_coefficient_log(i(a[1]), i(a[2]))),
        "chi" => {
            let (expected, observed) = counts(a);
            r(inference::chi_square_test(&expected, &observed))
        }
        "chistat" => {
            let (expected, observed) = counts(a);
            r(inference::chi_square(&expected, &observed))
        }
        "mean" => h(inference::Mean::evaluate(&numbers(1))),
        "var" => h(inference::Variance::evaluate(&numbers(1))),
        "perc" => {
            r(inference::Percentile::new(f(a[1])).and_then(|p| p.evaluate_sorted(&numbers(2))))
        }
        "well" => stream(Well19937c::from_i64(l(a[1])), &a[2..]),
        "welli" => stream(Well19937c::from_i32(i(a[1])), &a[2..]),
        "mt" => stream(MersenneTwister::from_i64(l(a[1])), &a[2..]),
        "mti" => stream(MersenneTwister::from_i32(i(a[1])), &a[2..]),
        "perm" => Well19937c::from_i64(l(a[1]))
            .next_permutation(i(a[2]), i(a[3]))
            .map_or("err".into(), |p| format!("{p:?}").replace(' ', "")),
        "svd35" => match linear::SingularValueDecomposition::new(matrix(a)) {
            Ok(svd) => [
                hash([svd.getSingularValues()]),
                hash_rows(svd.getU()),
                hash_rows(svd.getV()),
                hash_rows(&svd.getSolver().getInverse()),
            ]
            .join(","),
            Err(_) => "err".into(),
        },
        "jama" => jama(&matrix(a)),
        "gauss" => {
            static FACTORY: integration::GaussIntegratorFactory =
                integration::GaussIntegratorFactory::new();
            FACTORY
                .legendre(i(a[1]), f(a[2]), f(a[3]))
                .map_or("err".into(), |g| hash([g.points(), g.weights()]))
        }
        "brent" => brent(a),
        other => panic!("unknown function {other}"),
    }
}
