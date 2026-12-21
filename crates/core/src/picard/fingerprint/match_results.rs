//! Port of `picard/fingerprint/MatchResults.java` (owner: U-FP).

use super::{
    fingerprint::Fingerprint,
    haplotype_probabilities::{evaluate, log10, multiply, prior, sum},
    snp::Snp,
};
use crate::helpers::hts_wgs::caps;
use rupicard_boundary::channel::{Channel, Fault, Transport};

pub(super) struct Detail<'a> {
    pub snp: &'a Snp,
    pub expected: String,
    pub observed: String,
    pub lod: f64,
    pub counts: [i32; 2],
}

#[derive(Default)]
pub(super) struct Match<'a> {
    pub sample: f64,
    pub random: f64,
    pub details: Vec<Detail<'a>>,
}

impl Match<'_> {
    pub fn lod(&self) -> f64 {
        self.sample - self.random
    }
}

/// FingerprintChecker.calculateMatchResults for CheckFingerprint. The
/// tumor-aware scores are not consumed by either metrics file or the log.
pub(super) fn calculate<'a, T: Transport>(
    ch: &mut Channel<T>,
    observed: &Fingerprint<'a>,
    expected: &Fingerprint<'a>,
) -> Result<Match<'a>, Fault> {
    let mut result = Match::default();
    let pairs = expected
        .iter()
        .filter_map(|(key, e)| Some((observed.get(key)?, e, prior(e.maf))))
        .collect::<Vec<_>>();
    let rows = pairs
        .iter()
        .flat_map(|(o, e, p)| [(o.likelihood, *p), (e.likelihood, *p)])
        .collect::<Vec<_>>();
    let caps = caps(ch)?;
    let evaluated = evaluate(ch, &caps, &rows)?;
    let mut joint = Vec::new();
    for ((o, e, p), pair) in pairs.into_iter().zip(evaluated.as_chunks::<2>().0.iter()) {
        let (a, b) = (&pair[0], &pair[1]);
        result.details.push(Detail {
            snp: e.snp,
            expected: e.snp.genotype(b.best),
            observed: e.snp.genotype(a.best),
            lod: a.lod,
            counts: o.counts,
        });
        if a.evidence && b.evidence {
            let post = multiply(b.likelihood, p);
            joint.extend([
                sum(multiply(a.likelihood, post)),
                sum(multiply(a.likelihood, p)),
                sum(post),
            ]);
        }
    }
    for ll in log10(ch, &caps, &joint)?.as_chunks::<3>().0 {
        result.sample += ll[0];
        result.random += ll[1] + ll[2];
    }
    result.details.sort_by(|a, b| {
        a.snp
            .chrom
            .encode_utf16()
            .cmp(b.snp.chrom.encode_utf16())
            .then(a.snp.pos.cmp(&b.snp.pos))
    });
    Ok(result)
}

/*
 * The MIT License
 *
 * Copyright (c) 2010 The Broad Institute
 *
 * Permission is hereby granted, free of charge, to any person obtaining a copy
 * of this software and associated documentation files (the "Software"), to deal
 * in the Software without restriction, including without limitation the rights
 * to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
 * copies of the Software, and to permit persons to whom the Software is
 * furnished to do so, subject to the following conditions:
 *
 * The above copyright notice and this permission notice shall be included in
 * all copies or substantial portions of the Software.
 *
 * THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
 * IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
 * FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
 * AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
 * LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
 * OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN
 * THE SOFTWARE.
 */

use super::locus_result::LocusResult;
use crate::picard::nio::picard_hts_path::ResolvedPath;
use rupicard_jdk::java::lang::{
    j_str::JStr,
    throwable::{JResult, JavaException},
};
use rupicard_jdk::java::util::tree_set::{TreeElement, TreeSet};
use std::rc::Rc;

/// The collection constructor copies the container and shares the elements.
/// Natural sorted sets also preserve the order of a sorted bulk build.
pub enum LocusCollection<'a> {
    Values(&'a [Option<Rc<LocusResult>>]),
    Sorted(&'a TreeSet<LocusResult>),
}

pub struct MatchResults {
    fingerprint_file: Option<Rc<ResolvedPath>>,
    sample: Option<Rc<JStr>>,
    sample_likelihood: f64,
    population_likelihood: f64,
    lod: f64,
    lod_tn: f64,
    lod_nt: f64,
    locus_results: Option<TreeSet<LocusResult>>,
}
fn null(message: &str) -> JavaException {
    JavaException {
        class: "java.lang.NullPointerException",
        message: Some(message.into()),
    }
}
#[allow(non_snake_case)]
impl MatchResults {
    pub fn getLodNT(&self) -> f64 {
        self.lod_nt
    }
    pub fn getLodTN(&self) -> f64 {
        self.lod_tn
    }

    pub fn new(
        fingerprint_file: Option<Rc<ResolvedPath>>,
        sample: Option<Rc<JStr>>,
        sample_likelihood: f64,
        population_likelihood: f64,
        lod_tn: f64,
        lod_nt: f64,
        locus_results: Option<LocusCollection<'_>>,
    ) -> JResult<Self> {
        let lod = sample_likelihood - population_likelihood;
        let locus_results = match locus_results {
            None => None,
            Some(LocusCollection::Values(rows)) => {
                let set = TreeSet::new();
                for item in rows {
                    set.add(item.clone())?;
                }
                Some(set)
            }
            Some(LocusCollection::Sorted(set)) => Some(set.copy_sorted()),
        };
        Ok(Self {
            fingerprint_file,
            sample,
            sample_likelihood,
            population_likelihood,
            lod,
            lod_tn,
            lod_nt,
            locus_results,
        })
    }
    pub fn compareTo(&self, that: Option<&Self>) -> JResult<i32> {
        let that = that.ok_or_else(|| null(r#"Cannot read field "LOD" because "that" is null"#))?;
        // A NaN score compares larger even against itself. Equal signed
        // zeros fall through to the original UTF-16 sample comparison.
        if self.lod != that.lod {
            return Ok(if self.lod > that.lod { -1 } else { 1 });
        }
        let left = self.sample.as_ref().ok_or_else(|| {
            null(r#"Cannot invoke "String.compareTo(String)" because "this.sample" is null"#)
        })?;
        let right = that
            .sample
            .as_ref()
            .ok_or_else(|| null(r#"Cannot read field "value" because "anotherString" is null"#))?;
        for (&a, &b) in left.as_units().iter().zip(right.as_units()) {
            if a != b {
                return Ok(i32::from(a) - i32::from(b));
            }
        }
        Ok(left.length() - right.length())
    }
    pub fn getSample(&self) -> Option<Rc<JStr>> {
        self.sample.clone()
    }
    pub fn getSampleLikelihood(&self) -> f64 {
        self.sample_likelihood
    }
    pub fn getPopulationLikelihood(&self) -> f64 {
        self.population_likelihood
    }
    pub fn getLOD(&self) -> f64 {
        self.lod
    }
    pub fn getLocusResults(&self) -> Option<TreeSet<LocusResult>> {
        self.locus_results.clone()
    }
    pub fn getFingerprintFile(&self) -> Option<Rc<ResolvedPath>> {
        self.fingerprint_file.clone()
    }
}
impl TreeElement for MatchResults {
    fn compare_naturally(&self, other: &Self) -> JResult<i32> {
        self.compareTo(Some(other))
    }
}
impl TreeElement for LocusResult {
    fn compare_naturally(&self, other: &Self) -> JResult<i32> {
        self.compareTo(Some(other))
    }
}
#[cfg(test)]
mod native_match_tests {
    use super::*;
    fn result(sample: Option<&str>, score: f64) -> MatchResults {
        MatchResults::new(
            None,
            sample.map(|s| Rc::new(s.into())),
            score,
            0.,
            1.,
            -3.,
            None,
        )
        .unwrap()
    }
    #[test]
    fn null_samples_are_only_compared_on_score_ties() {
        let high = result(None, 2.);
        let low = result(None, -1.);
        assert_eq!(high.compareTo(Some(&low)).unwrap(), -1);
        assert_eq!(low.compareTo(Some(&high)).unwrap(), 1);
        assert!(low.compareTo(Some(&low)).is_err());
        assert!(high.getLocusResults().is_none());
    }
    #[test]
    fn nan_and_negative_zero_follow_picard_comparisons() {
        let x = result(None, f64::NAN);
        assert_eq!(x.compareTo(Some(&x)).unwrap(), 1);
        let a = result(Some("A"), -0.0);
        let b = result(Some("c"), 0.0);
        assert_eq!(a.compareTo(Some(&b)).unwrap(), -34);
        assert_eq!(a.getLOD().to_bits(), (-0.0f64).to_bits());
        assert_eq!(a.getLodNT(), -3.);
        assert_eq!(a.getLodTN(), 1.);
    }
    #[test]
    fn empty_locus_collection_has_an_independent_live_set() {
        let set = TreeSet::new();
        let m = MatchResults::new(
            None,
            None,
            1.,
            2.,
            0.,
            0.,
            Some(LocusCollection::Sorted(&set)),
        )
        .unwrap();
        let view = m.getLocusResults().unwrap();
        assert!(!view.same_instance(&set));
        assert!(view.same_instance(&m.getLocusResults().unwrap()));
        assert!(view.add(None).is_err());
        assert!(view.isEmpty());
    }
}
