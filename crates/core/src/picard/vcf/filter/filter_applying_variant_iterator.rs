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

        // All filters see the original record and original genotype. ListMap
        // preserves repeated labels, including labels for the same sample.
        let mut gt_filter_strings = ListMap::new();
        let mut variant_samples = HashSet::new();
        for gt in ctx.getGenotypes().iterator()? {
            if gt.isCalled() && !gt.isHomRef() {
                variant_samples.insert(gt.getSampleName());
            }
            for filter in &self.gt_filters {
                if let Some(label) = filter.filter(&ctx, gt)? {
                    gt_filter_strings.add(gt.getSampleName(), label);
                }
            }
        }
        if !variant_samples.is_empty()
            && variant_samples
                .iter()
                .all(|name| gt_filter_strings.containsKey(name))
        {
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
        builder.noGenotypes();
        let mut genotypes = Vec::with_capacity(ctx.getNSamples() as usize);
        for gt in ctx.getGenotypes().iterator()? {
            let mut call = GenotypeBuilder::fromGenotype(gt);
            match gt_filter_strings.get(&gt.getSampleName()) {
                Some(labels) if !labels.is_empty() => call.filters(labels.iter().copied()),
                _ => call.filter(Self::PASS_FILTER),
            };
            genotypes.push(call.make().into());
        }
        builder.genotypes(GenotypesContext::fromGenotypes(genotypes));
        Ok(builder.makeOwned()?)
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
