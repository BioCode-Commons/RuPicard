//! Port of `picard/vcf/filter/FilterApplyingVariantIterator.java` (owner: T28).
// Copyright (c) 2014 The Broad Institute. See licenses/picard-LICENSE.txt.

use super::{
    allele_balance_filter::AlleleBalanceFilter, genotype_filter::GenotypeFilter,
    variant_filter::VariantFilter,
};
use crate::picard::cmdline::command_line_program::NativeResult;
use ruhtsjdk::htsjdk::variant::{
    variantcontext::{LazyGenotypesContext, writer::VariantContextWriter},
    vcf::{VCFCallRecord, VCFCodec, VCFHeader, VCFHeaderVersion, VCFSiteRecord},
};
use ruhtsjdk::htsjdk::{
    samtools::util::{IteratorError, ListMap},
    tribble::CloseableTribbleIterator,
    variant::variantcontext::{
        GenotypeBuilder, GenotypesContext, VariantContext, VariantContextBuilder,
    },
};
use rupicard_jdk::java::util::hash_set::HashSet as JavaHashSet;
use std::{collections::HashSet, sync::Arc};

type FilteredCalls = (Option<GenotypesContext>, bool);

/// Validate canonical diploid calls without constructing individual Genotypes.
/// Unknown keys, noncanonical numbers or missing declarations are decoded by
/// the original codec, in its original error order. Field order in the input
/// is independent of the sorted output FORMAT keys.
struct StandardCalls {
    min_ab: f64,
    min_dp: i32,
    min_gq: i32,
    schema: String,
    keys: Vec<usize>,
}

impl StandardCalls {
    const AD: usize = 0;
    const DP: usize = 1;
    const FT: usize = 2;
    const GQ: usize = 3;
    const PL: usize = 4;
    const NAMES: [&'static str; 5] = ["AD", "DP", "FT", "GQ", "PL"];

    fn new(min_ab: f64, min_dp: i32, min_gq: i32) -> Self {
        Self {
            min_ab,
            min_dp,
            min_gq,
            schema: String::new(),
            keys: Vec::new(),
        }
    }

    fn plan(&mut self, schema: &str, declared: impl Fn(&str) -> bool) -> Option<()> {
        if schema == self.schema && !schema.is_empty() {
            return Some(());
        }
        let mut keys = Vec::new();
        for token in schema.strip_prefix("GT:")?.split(':') {
            let key = match token {
                "AD" => Self::AD,
                "DP" => Self::DP,
                "GQ" => Self::GQ,
                "PL" => Self::PL,
                _ => return None,
            };
            if keys.contains(&key) || !declared(token) {
                return None;
            }
            keys.push(key);
        }
        self.keys = keys;
        self.schema.clear();
        self.schema.push_str(schema);
        Some(())
    }

    fn number(text: &str) -> Option<i32> {
        if text == "0" || matches!(text.as_bytes().first(), Some(b'1'..=b'9')) {
            text.parse().ok()
        } else {
            None
        }
    }

    // Return encoded calls, whether every called alternate failed, and
    // whether one of the two ordered heterozygous groups failed balance.
    fn evaluate(
        &mut self,
        raw: &str,
        samples: usize,
        declared: impl Fn(&str) -> bool,
    ) -> Option<(String, bool, bool, bool)> {
        let (schema, tail) = raw.split_once('\t')?;
        self.plan(schema, declared)?;
        let mut depths = [[0_i32; 2]; 2];
        let mut calls = Vec::with_capacity(samples.min(raw.len() / 4));
        let mut any = false;
        let mut all_failed = true;
        let mut present = [false; 5];
        for text in tail.split('\t') {
            if calls.len() >= samples {
                return None;
            }
            let mut values = text.split(':');
            let gt = values.next()?;
            let (a, b) = match gt.as_bytes() {
                [a @ (b'0' | b'1'), b'/' | b'|', b @ (b'0' | b'1')] => (*a, *b),
                [b'.', b'/', b'.'] => (b'.', b'.'),
                _ => return None,
            };
            let mut attrs = ["."; 5];
            let mut dp = -1;
            let mut gq = -1;
            for (i, value) in values.enumerate() {
                let &key = self.keys.get(i)?;
                if value == "." {
                    continue;
                }
                attrs[key] = value;
                present[key] = true;
                match key {
                    Self::AD => {
                        let (x, y) = value.split_once(',')?;
                        let counts = [Self::number(x)?, Self::number(y)?];
                        if a != b {
                            let index = (a - b'0') as usize;
                            let group = &mut depths[index];
                            group[0] = group[0].wrapping_add(counts[index]);
                            group[1] = group[1].wrapping_add(counts[1 - index]);
                        }
                    }
                    Self::DP => dp = Self::number(value)?,
                    Self::GQ => {
                        gq = Self::number(value)?;
                        // Filter on the original value. Only output is capped.
                        if gq > 99 {
                            attrs[key] = "99";
                        }
                    }
                    Self::PL => {
                        let mut pl = value.split(',');
                        for _ in 0..3 {
                            Self::number(pl.next()?)?;
                        }
                        if pl.next().is_some() {
                            return None;
                        }
                    }
                    _ => return None,
                }
            }
            let failed = dp < self.min_dp || gq < self.min_gq;
            present[Self::FT] |= failed;
            attrs[Self::FT] = match (dp < self.min_dp, gq < self.min_gq) {
                (true, true) => "LowDP;LowGQ",
                (true, false) => "LowDP",
                (false, true) => "LowGQ",
                (false, false) => "PASS",
            };
            if a == b'1' || b == b'1' {
                any = true;
                all_failed &= failed;
            }
            calls.push((gt, attrs));
        }
        if calls.len() != samples {
            return None;
        }
        let imbalanced = depths.iter().any(|&[a, b]| {
            let total = a.wrapping_add(b);
            total > 0 && f64::from(a.min(b)) / f64::from(total) < self.min_ab
        });
        let mut out = String::with_capacity(raw.len());
        out.push_str("GT");
        for (i, name) in Self::NAMES.iter().enumerate() {
            if present[i] {
                out.push(':');
                out.push_str(name);
            }
        }
        for (gt, attrs) in calls {
            out.push('\t');
            out.push_str(gt);
            let mut end = out.len();
            for (i, value) in attrs.iter().enumerate() {
                if present[i] {
                    out.push(':');
                    out.push_str(value);
                    if *value != "." {
                        end = out.len();
                    }
                }
            }
            out.truncate(end);
        }
        Some((out, any && all_failed, imbalanced, any))
    }
}

/// A simple biallelic site without INFO needs only genotype-dependent filters.
pub(super) fn standard_projection(
    min_ab: f64,
    min_dp: i32,
    min_gq: i32,
) -> impl FnMut(&VCFHeader, &str) -> Option<(String, &'static str, bool)> {
    let mut standard = StandardCalls::new(min_ab, min_dp, min_gq);
    move |header, raw| {
        if header
            .getVCFHeaderVersion()
            .is_some_and(|v| !(VCFHeaderVersion::VCF4_0..=VCFHeaderVersion::VCF4_2).contains(&v))
        {
            return None;
        }
        let (text, all_failed, imbalanced, any) =
            standard.evaluate(raw, header.getGenotypeSamples().len(), |key| {
                header.hasFormatLine(key)
            })?;
        let site = match (all_failed, imbalanced) {
            (true, true) => "AllGtsFiltered;AlleleBalance",
            (true, false) => "AllGtsFiltered",
            (false, true) => AlleleBalanceFilter::AB_FILTER,
            (false, false) => "PASS",
        };
        Some((text, site, any))
    }
}

/// Private plan for sorted text records with the built-in filters.
pub(super) struct TextCallPlan<'a> {
    header: &'a VCFHeader,
    samples: i32,
    codec: Option<Arc<VCFCodec>>,
    label: Option<String>,
    standard: Option<StandardCalls>,
}

impl<'a> TextCallPlan<'a> {
    pub(super) fn new(header: &'a VCFHeader, limits: Option<(f64, i32, i32)>) -> Option<Self> {
        if !header.samplesWereAlreadySorted()
            || !header.hasFormatLine("GT")
            || !header.hasFormatLine("FT")
            || header.getNGenotypeSamples() <= 0
        {
            return None;
        }
        Some(Self {
            samples: header.getNGenotypeSamples(),
            header,
            codec: None,
            label: None,
            standard: limits
                .filter(|_| {
                    header.getVCFHeaderVersion().is_none_or(|v| {
                        (VCFHeaderVersion::VCF4_0..=VCFHeaderVersion::VCF4_2).contains(&v)
                    })
                })
                .map(|(ab, dp, gq)| StandardCalls::new(ab, dp, gq)),
        })
    }

    fn prepare_label(
        &mut self,
        ctx: &VariantContext,
        filters: &[Box<dyn GenotypeFilter>],
    ) -> NativeResult<()> {
        if self.label.is_none() {
            let missing = GenotypeBuilder::new().make();
            let mut labels = Vec::new();
            for filter in filters {
                if let Some(label) = filter.filter(ctx, &missing)? {
                    labels.push(label);
                }
            }
            labels.sort_unstable_by(|a, b| a.encode_utf16().cmp(b.encode_utf16()));
            self.label = Some(labels.join(";"));
        }
        Ok(())
    }

    fn filter(
        &mut self,
        ctx: &mut VariantContext,
        filters: &[Box<dyn GenotypeFilter>],
    ) -> NativeResult<Option<(FilteredCalls, bool)>> {
        if ctx.getNAlleles() != 2 {
            return Ok(None);
        }
        let Some(raw) = ctx.getUnsharedUnparsedGenotypeData::<String>() else {
            return Ok(None);
        };
        if raw.starts_with("GT:") {
            let Some(standard) = &mut self.standard else {
                return Ok(None);
            };
            let header = self.header;
            let Some((text, failed, imbalanced, _)) =
                standard.evaluate(&raw, self.samples as usize, |key| header.hasFormatLine(key))
            else {
                return Ok(None);
            };
            if text == raw.as_str() {
                return Ok(Some(((None, failed), imbalanced)));
            }
            return self.rewrite(ctx, text, failed, imbalanced);
        }
        let Some(tail) = raw.strip_prefix("GT") else {
            return Ok(None);
        };
        // Only canonical diploid calls with two valid allele indices can
        // be passed through verbatim. Decode other forms, including malformed
        // calls and incomplete sample lists, in their original error order.
        if tail.len() != self.samples as usize * 4 {
            return Ok(None);
        }
        let mut any_variant = false;
        for call in tail.as_bytes().as_chunks::<4>().0 {
            if !matches!(call, [b'\t', b'0' | b'1', b'/' | b'|', b'0' | b'1']) {
                return Ok(None);
            }
            any_variant |= call[1] == b'1' || call[3] == b'1';
        }
        self.prepare_label(ctx, filters)?;
        let label = self.label.as_deref().unwrap_or_default();
        if label.is_empty() {
            return Ok(Some(((None, false), false)));
        }
        let mut text = String::with_capacity(5 + self.samples as usize * (5 + label.len()));
        text.push_str("GT:FT");
        for offset in (0..tail.len()).step_by(4) {
            // The first pass restricted these bytes to ASCII.
            text.push_str(&tail[offset..offset + 4]);
            text.push(':');
            text.push_str(label);
        }
        self.rewrite(ctx, text, any_variant, false)
    }

    fn rewrite(
        &mut self,
        ctx: &VariantContext,
        text: String,
        failed: bool,
        imbalanced: bool,
    ) -> NativeResult<Option<(FilteredCalls, bool)>> {
        // Retain a decoder for a consumer that requests materialized genotypes.
        // The VCF writer can emit the checked text directly.
        let codec = if let Some(codec) = &self.codec {
            Arc::clone(codec)
        } else {
            // The repaired 4.0 to 4.2 header omits its version. Canonical GT
            // and FT tokens use the same representation across these versions.
            let version = self
                .header
                .getVCFHeaderVersion()
                .unwrap_or(VCFHeaderVersion::VCF4_2);
            let mut codec = VCFCodec::new();
            codec.disableOnTheFlyModifications();
            if codec.setVCFHeader(self.header.clone(), version).is_err() {
                return Ok(None);
            }
            Arc::clone(self.codec.insert(Arc::new(codec)))
        };
        let alleles = ctx.getAlleles();
        let calls = [alleles[0].clone(), alleles[1].clone()];
        let contig = ctx.getContig().to_owned();
        let start = ctx.getStart();
        let lazy = LazyGenotypesContext::new(
            move |s: &String| {
                codec
                    .createGenotypeMap(s, &calls, &contig, start)
                    .map_err(Into::into)
            },
            text,
            self.samples,
        );
        Ok(Some(((Some(lazy.intoContext()), failed), imbalanced)))
    }
}

pub(super) enum FilterCursor<'a> {
    Full(Box<dyn CloseableTribbleIterator<VariantContext> + 'a>),
    Text(Box<dyn CloseableTribbleIterator<VCFCallRecord> + 'a>),
    Binary(Box<dyn CloseableTribbleIterator<VCFSiteRecord> + 'a>),
}

pub struct FilterApplyingVariantIterator<'a> {
    cursor: FilterCursor<'a>,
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
        Self::withCursor(FilterCursor::Full(cursor), filters, gt_filters)
    }

    pub(super) fn withCursor(
        cursor: FilterCursor<'a>,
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
        self.nextForWriter(false, None)
    }

    // The public iterator accepts arbitrary records, including repeated sample
    // names. Only the file writer with built-in filters can consume each
    // uniquely named input call immediately without exposing shared state.
    pub(super) fn nextForWriter(
        &mut self,
        unique_input: bool,
        plan: Option<&mut TextCallPlan<'_>>,
    ) -> NativeResult<VariantContext> {
        let ctx = match &mut self.cursor {
            FilterCursor::Full(cursor) => cursor
                .next()
                .ok_or(IteratorError::NoSuchElementException)??,
            FilterCursor::Binary(cursor) => match cursor
                .next()
                .ok_or(IteratorError::NoSuchElementException)??
            {
                VCFSiteRecord::Parsed(v) => *v,
                VCFSiteRecord::Plain(site) => site.materialize()?,
            },
            FilterCursor::Text(cursor) => cursor
                .next()
                .ok_or(IteratorError::NoSuchElementException)??
                .materialize()?,
        };
        self.apply(ctx, unique_input, plan)
    }

    // The text cursor is enabled only for built-in filters, a nonnegative
    // FS threshold and a VCF output. A validated block has no AD, QD or FS:
    // allele balance and QD never fail and the default FS is zero.
    pub(super) fn writeNext(
        &mut self,
        writer: &mut dyn VariantContextWriter,
        unique_input: bool,
        mut plan: Option<&mut TextCallPlan<'_>>,
    ) -> NativeResult<()> {
        if let FilterCursor::Binary(cursor) = &mut self.cursor {
            let value = match cursor
                .next()
                .ok_or(IteratorError::NoSuchElementException)??
            {
                VCFSiteRecord::Parsed(v) => *v,
                VCFSiteRecord::Plain(site) => {
                    if writer.tryWritePlainSite(&site)? {
                        return Ok(());
                    }
                    site.materialize()?
                }
            };
            writer.add(self.apply(value, unique_input, plan)?)?;
            return Ok(());
        }
        let FilterCursor::Text(cursor) = &mut self.cursor else {
            writer.add(self.nextForWriter(unique_input, plan)?)?;
            return Ok(());
        };
        let row = cursor
            .next()
            .ok_or(IteratorError::NoSuchElementException)??;
        if let (VCFCallRecord::Calls(block), Some(p)) = (&row, plan.as_deref_mut()) {
            if let Some(site) = block.projectedSiteFilter() {
                if writer.tryWriteFilteredCalls(block, site, "")? {
                    return Ok(());
                }
            } else {
                // The genotype filters use only DP and GQ. Evaluate their
                // missing-value behavior once using the existing filter objects.
                if p.label.is_none() {
                    p.prepare_label(&block.materialize()?, &self.gt_filters)?;
                }
                let label = p.label.as_deref().unwrap_or_default();
                let site = if !label.is_empty() && block.hasAlternateCall() {
                    Self::ALL_GTS_FILTERED
                } else {
                    Self::PASS_FILTER
                };
                if writer.tryWriteFilteredCalls(block, site, label)? {
                    return Ok(());
                }
            }
        }
        writer.add(self.apply(row.materialize()?, unique_input, plan)?)?;
        Ok(())
    }

    fn apply(
        &self,
        mut ctx: VariantContext,
        unique_input: bool,
        plan: Option<&mut TextCallPlan<'_>>,
    ) -> NativeResult<VariantContext> {
        let fast = match plan {
            Some(p) => p.filter(&mut ctx, &self.gt_filters)?,
            None => None,
        };
        let validated = fast.is_some();
        let mut filter_strings = JavaHashSet::new();
        // The plan is installed only with the built-in filters. It already
        // evaluated the first one in input order with the same depth sums.
        if matches!(&fast, Some((_, true))) {
            filter_strings.add(AlleleBalanceFilter::AB_FILTER)?;
        }
        for filter in self.filters.iter().skip(usize::from(validated)) {
            if let Some(label) = filter.filter(&ctx)? {
                filter_strings.add(label)?;
            }
        }

        let (genotypes, all_filtered) = if let Some((result, _)) = fast {
            result
        } else {
            match self.gt_filters.as_slice() {
                [first, second] if unique_input => {
                    Self::filterUniqueSamples(&ctx, first.as_ref(), second.as_ref())?
                }
                _ => {
                    let (calls, all_filtered) = self.filterByName(&ctx)?;
                    (Some(calls), all_filtered)
                }
            }
        };
        if all_filtered {
            filter_strings.add(Self::ALL_GTS_FILTERED)?;
        }
        // Site filters replace the previous set. Traversal uses Java string
        // hashes while genotype filters are sorted by GenotypeBuilder.
        let mut builder = VariantContextBuilder::fromOwnedVariant(ctx);
        if filter_strings.isEmpty()? {
            builder.passFilters();
        } else {
            builder.filters(filter_strings.iter()?.copied());
        }
        if let Some(calls) = genotypes {
            if validated {
                builder.genotypesNoValidation(calls);
            } else {
                builder.genotypes(calls);
            }
        }
        Ok(builder.makeOwned()?)
    }

    fn filterUniqueSamples(
        ctx: &VariantContext,
        first: &dyn GenotypeFilter,
        second: &dyn GenotypeFilter,
    ) -> NativeResult<FilteredCalls> {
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
        match &mut self.cursor {
            FilterCursor::Full(c) => c.hasNext(),
            FilterCursor::Text(c) => c.hasNext(),
            FilterCursor::Binary(c) => c.hasNext(),
        }
    }

    pub fn close(&mut self) {
        match &mut self.cursor {
            FilterCursor::Full(c) => c.close(),
            FilterCursor::Text(c) => c.close(),
            FilterCursor::Binary(c) => c.close(),
        }
    }

    pub fn remove(&self) -> NativeResult<()> {
        Err(IteratorError::UnsupportedOperationException(Some(
            "remove() not supported by FilterApplyingVariantIterator.",
        ))
        .into())
    }
}
