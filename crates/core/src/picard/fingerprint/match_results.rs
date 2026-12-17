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
