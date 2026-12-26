//! Port of `picard/vcf/filter/FilterApplyingVariantIterator.java` (owner: T28).
// Copyright (c) 2014 The Broad Institute. See licenses/picard-LICENSE.txt.

use super::{genotype_filter::GenotypeFilter, variant_filter::VariantFilter};
use crate::picard::cmdline::command_line_program::NativeResult;
use ruhtsjdk::htsjdk::{
    samtools::util::{IteratorError, ListMap},
    tribble::CloseableTribbleIterator,
    variant::variantcontext::{
        GenotypeBuilder, GenotypesContext, VariantContext, VariantContextBuilder,
    },
};
use rupicard_jdk::java::util::hash_set::HashSet as JavaHashSet;
use std::collections::HashSet;

pub struct FilterApplyingVariantIterator<'a> {
    cursor: Box<dyn CloseableTribbleIterator<VariantContext> + 'a>,
    filters: Vec<Box<dyn VariantFilter>>,
    gt_filters: Vec<Box<dyn GenotypeFilter>>,
}

#[allow(non_snake_case)]
impl<'a> FilterApplyingVariantIterator<'a> {
    pub const ALL_GTS_FILTERED: &'static str = "AllGtsFiltered";
    pub const PASS_FILTER: &'static str = "PASS";

    pub fn new(
        cursor: Box<dyn CloseableTribbleIterator<VariantContext> + 'a>,
        filters: Vec<Box<dyn VariantFilter>>,
        gt_filters: Vec<Box<dyn GenotypeFilter>>,
    ) -> Self {
        Self {
            cursor,
            filters,
            gt_filters,
        }
    }

    /// Every input record is returned, including those that fail filters.
    #[allow(clippy::should_implement_trait)]
    pub fn next(&mut self) -> NativeResult<VariantContext> {
        self.nextForWriter(false)
    }

    // The public iterator accepts arbitrary records, including repeated sample
    // names. Only the file writer with built-in filters can consume each
    // uniquely named input call immediately without exposing shared state.
    pub(super) fn nextForWriter(&mut self, unique_input: bool) -> NativeResult<VariantContext> {
        let ctx = self
            .cursor
            .next()
            .ok_or(IteratorError::NoSuchElementException)??;
        let mut filter_strings = JavaHashSet::new();
        for filter in &self.filters {
            if let Some(label) = filter.filter(&ctx)? {
                filter_strings.add(label)?;
            }
        }

        let (genotypes, all_filtered) = match self.gt_filters.as_slice() {
            [first, second] if unique_input => {
                Self::filterUniqueSamples(&ctx, first.as_ref(), second.as_ref())?
            }
            _ => {
                let (calls, all_filtered) = self.filterByName(&ctx)?;
                (Some(calls), all_filtered)
            }
        };
        if all_filtered {
            filter_strings.add(Self::ALL_GTS_FILTERED)?;
        }
        // Site filters replace the previous set. Traversal uses Java string
        // hashes while genotype filters are sorted by GenotypeBuilder.
        let mut builder = VariantContextBuilder::fromVariant(&ctx);
        if filter_strings.isEmpty()? {
            builder.passFilters();
        } else {
            builder.filters(filter_strings.iter()?.copied());
        }
        if let Some(calls) = genotypes {
            builder.genotypes(calls);
        }
        Ok(builder.makeOwned()?)
    }

    fn filterUniqueSamples(
        ctx: &VariantContext,
        first: &dyn GenotypeFilter,
        second: &dyn GenotypeFilter,
    ) -> NativeResult<(Option<GenotypesContext>, bool)> {
        let calls = ctx.getGenotypes().iterator()?.as_slice();
        let mut replacements = Vec::new();
        let mut pair = None;
        let mut joined = String::new();
        let mut any_variant = false;
        let mut all_filtered = true;
        for (index, gt) in calls.iter().enumerate() {
            // Evaluate both built-ins in their original order. Reuse the
            // UTF-16 ordered string when the same pair fails again.
            let label = match (first.filter(ctx, gt)?, second.filter(ctx, gt)?) {
                (None, None) => None,
                (Some(one), None) | (None, Some(one)) => Some(one),
                (Some(a), Some(b)) => {
                    if pair != Some((a, b)) {
                        pair = Some((a, b));
                        let (left, right) = if a.encode_utf16().cmp(b.encode_utf16()).is_gt() {
                            (b, a)
                        } else {
                            (a, b)
                        };
                        joined.clear();
                        joined.push_str(left);
                        joined.push(';');
                        joined.push_str(right);
                    }
                    Some(joined.as_str())
                }
            };
            if gt.isCalled() && !gt.isHomRef() {
                any_variant = true;
                all_filtered &= label.is_some();
            }
            if label == gt.getFilters() {
                if !replacements.is_empty() {
                    replacements.push(gt.clone());
                }
                continue;
            }
            if replacements.is_empty() {
                replacements.reserve_exact(calls.len());
                replacements.extend_from_slice(&calls[..index]);
            }
            let mut call = GenotypeBuilder::fromGenotype(gt);
            call.filter(label);
            replacements.push(call.make().into());
        }
        // fromVariant already shares the resolved calls and sample index.
        // Route invalid alleles back through the builder so validation still
        // fails in its original order, even when no filter changed.
        let genotypes = if !replacements.is_empty() {
            Some(GenotypesContext::fromGenotypes(replacements))
        } else if calls.iter().any(|gt| {
            gt.isAvailable()
                && gt
                    .getAlleles()
                    .iter()
                    .any(|a| !ctx.hasAllele(a) && a.isCalled())
        }) {
            Some(GenotypesContext::fromGenotypes(calls.to_vec()))
        } else {
            None
        };
        Ok((genotypes, any_variant && all_filtered))
    }

    fn filterByName(&self, ctx: &VariantContext) -> NativeResult<(GenotypesContext, bool)> {
        // All filters see the original record and original genotype. ListMap
        // preserves repeated labels, including labels for the same sample.
        let mut gt_filter_strings = ListMap::new();
        let mut variant_samples = HashSet::new();
        for gt in ctx.getGenotypes().iterator()? {
            if gt.isCalled() && !gt.isHomRef() {
                variant_samples.insert(gt.getSampleName());
            }
            for filter in &self.gt_filters {
                if let Some(label) = filter.filter(ctx, gt)? {
                    gt_filter_strings.add(gt.getSampleName(), label);
                }
            }
        }
        let all_filtered = !variant_samples.is_empty()
            && variant_samples
                .iter()
                .all(|name| gt_filter_strings.containsKey(name));
        let mut genotypes = Vec::with_capacity(ctx.getNSamples() as usize);
        for gt in ctx.getGenotypes().iterator()? {
            let mut call = GenotypeBuilder::fromGenotype(gt);
            match gt_filter_strings.get(&gt.getSampleName()) {
                Some(labels) if !labels.is_empty() => call.filters(labels.iter().copied()),
                _ => call.filter(Self::PASS_FILTER),
            };
            genotypes.push(call.make().into());
        }
        Ok((GenotypesContext::fromGenotypes(genotypes), all_filtered))
    }

    pub fn hasNext(&mut self) -> bool {
        self.cursor.hasNext()
    }

    pub fn close(&mut self) {
        self.cursor.close();
    }

    pub fn remove(&self) -> NativeResult<()> {
        Err(IteratorError::UnsupportedOperationException(Some(
            "remove() not supported by FilterApplyingVariantIterator.",
        ))
        .into())
    }
}
