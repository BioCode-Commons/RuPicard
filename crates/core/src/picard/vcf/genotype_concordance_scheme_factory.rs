//! Port of `picard/vcf/GenotypeConcordanceSchemeFactory.java` (owner: T26).

use super::{
    ga4_gh_scheme::GA4GHScheme,
    ga4_gh_scheme_with_missing_as_hom_ref::GA4GHSchemeWithMissingAsHomRef,
    genotype_concordance_scheme::GenotypeConcordanceScheme,
};

pub struct GenotypeConcordanceSchemeFactory;

#[allow(non_snake_case)]
impl GenotypeConcordanceSchemeFactory {
    pub fn getScheme(is_missing_hom_ref: bool) -> GenotypeConcordanceScheme {
        let result = if is_missing_hom_ref {
            GenotypeConcordanceScheme::new(GA4GHSchemeWithMissingAsHomRef)
        } else {
            GenotypeConcordanceScheme::new(GA4GHScheme)
        };
        // Both built-in schemes use fixed-size rows checked at compile time.
        result.expect("Invalid GA4GH scheme row width")
    }
}
