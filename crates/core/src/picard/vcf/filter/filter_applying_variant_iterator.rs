//! Port of `picard/vcf/filter/FilterApplyingVariantIterator.java` (owner: T28).

use crate::helpers::{hts_records::exception, hts_vcf::unmapped};
use ruhtsjdk::htsjdk::variant::variantcontext::{
    GenotypeBuilder, GenotypesContext, VariantContext, VariantContextBuilder,
};
use rupicard_boundary::channel::{Channel, Fault, Transport};
use std::collections::BTreeMap;

pub(super) struct Filters {
    pub min_ab: f64,
    pub min_dp: i32,
    pub min_gq: i32,
    pub max_fs: f64,
    pub min_qd: f64,
}

impl Filters {
    fn imbalance<T: Transport>(
        &self,
        ch: &mut Channel<T>,
        v: &VariantContext,
    ) -> Result<bool, Fault> {
        // Ordered allele pairs are separate groups even for unphased calls.
        let mut groups = BTreeMap::new();
        for gt in v.getGenotypesOrderedByName().map_err(unmapped)? {
            if !gt.isHet() {
                continue;
            }
            let Some(ad) = gt.getAD() else { continue };
            let indices = v.getAlleleIndices(gt.getAlleles());
            let depth = |ch: &mut Channel<T>, i: i32| {
                ad.get(i as usize).copied().ok_or_else(|| {
                    exception(
                        ch,
                        "java.lang.ArrayIndexOutOfBoundsException",
                        Some(format!("Index {i} out of bounds for length {}", ad.len())),
                    )
                })
            };
            let a = depth(ch, indices[0])?;
            let b = depth(ch, indices[1])?;
            let (x, y) = groups.entry(indices).or_insert((0i32, 0i32));
            *x = x.wrapping_add(a);
            *y = y.wrapping_add(b);
        }
        Ok(groups.values().any(|&(x, y)| {
            let n = x.wrapping_add(y);
            n > 0 && f64::from(x.min(y)) / f64::from(n) < self.min_ab
        }))
    }
    pub fn apply<T: Transport>(
        &self,
        ch: &mut Channel<T>,
        v: VariantContext,
    ) -> Result<VariantContext, Fault> {
        // Each possible filter is added once. The VCFEncoder sorts the names.
        let mut sites = Vec::new();
        if self.imbalance(ch, &v)? {
            sites.push("AlleleBalance");
        }
        let mut attribute = |key, default| {
            v.getAttributeAsDouble(key, default)
                .map_err(|e| exception(ch, e.className(), Some(e.getMessage().to_owned())))
        };
        if attribute("FS", 0.)? > self.max_fs {
            sites.push("StrandBias");
        }
        let qd = attribute("QD", -1.)?;
        if qd >= 0. && qd < self.min_qd {
            sites.push("LowQD");
        }
        let genotypes = v.getGenotypes().iterator().map_err(unmapped)?;
        let single = genotypes.len() == 1;
        let mut calls = Vec::new();
        let (mut variant, mut passed) = (false, false);
        for gt in genotypes {
            let mut labels = Vec::new();
            if gt.getGQ() < self.min_gq {
                labels.push("LowGQ");
            }
            if gt.getDP() < self.min_dp {
                labels.push("LowDP");
            }
            if gt.isCalled() && !gt.isHomRef() {
                variant = true;
                passed |= labels.is_empty();
            }
            // A decoded VCF call already refers to alleles in this record.
            // PASS clears genotype filters. For a sole call with none set,
            // both the site and the genotype are then unchanged.
            if single
                && labels.is_empty()
                && gt.getFilters().is_none()
                && sites.is_empty()
                && v.filtersWereApplied()
                && !v.isFiltered()
            {
                return Ok(v);
            }
            let mut builder = GenotypeBuilder::fromGenotype(gt);
            if labels.is_empty() {
                builder.filter("PASS");
            } else {
                builder.filters(labels);
            }
            calls.push(builder.make().into());
        }
        if variant && !passed {
            sites.push("AllGtsFiltered");
        }
        // All filter checks have run. A PASS site with no calls needs
        // neither replacement genotypes nor a copy of its INFO fields.
        if calls.is_empty() && sites.is_empty() && v.filtersWereApplied() && !v.isFiltered() {
            return Ok(v);
        }
        let mut builder = VariantContextBuilder::fromVariant(&v);
        if sites.is_empty() {
            builder.passFilters();
        } else {
            builder.filters(sites);
        }
        builder
            .noGenotypes()
            .genotypes(GenotypesContext::fromGenotypes(calls));
        builder.makeOwned().map_err(unmapped)
    }
}
