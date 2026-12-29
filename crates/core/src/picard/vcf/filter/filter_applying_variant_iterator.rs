//! Port of `picard/vcf/filter/FilterApplyingVariantIterator.java` (owner: T28).
// Copyright (c) 2014 The Broad Institute. See licenses/picard-LICENSE.txt.

use super::{
    super::vcf_utils::PlainCalls, genotype_filter::GenotypeFilter, variant_filter::VariantFilter,
};
use crate::picard::cmdline::command_line_program::NativeResult;
use ruhtsjdk::htsjdk::{
    samtools::util::IteratorError,
    tribble::CloseableTribbleIterator,
    variant::{
        variantcontext::{
            Genotype, GenotypeBuilder, GenotypesContext, VariantContext, VariantContextBuilder,
        },
        vcf::VCFHeader,
    },
};
use rupicard_jdk::java::util::hash_set::JavaHashSet;
use std::{collections::HashMap, sync::Arc};

/// The new genotypes, unless they are those of the record, and whether all variant samples failed
type FilteredCalls = (Option<GenotypesContext>, bool);

/// The effect of `filters` or `filter("PASS")` of a builder
fn with_filters(gt: &Genotype, labels: &[impl AsRef<str>]) -> Genotype {
    let mut call = GenotypeBuilder::fromGenotype(gt);
    if labels.is_empty() {
        call.filter(FilterApplyingVariantIterator::PASS_FILTER);
    } else {
        call.filters(labels);
    }
    call.make()
}

pub struct FilterApplyingVariantIterator<'a> {
    cursor: Box<dyn CloseableTribbleIterator<VariantContext> + 'a>,
    filters: Vec<Box<dyn VariantFilter>>,
    gt_filters: Vec<Box<dyn GenotypeFilter>>,
    /// Genotypes of nothing but GT can stay text.
    keep_text: bool,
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
            keep_text: false,
        }
    }

    // Equivalence: EQP-PLAIN-CALLS
    /// For records that go to a writer with this header. The filters of genotypes may only ask for
    /// the depth and the quality.
    pub(super) fn keepText(mut self, header: &VCFHeader) -> Self {
        self.keep_text = header.hasFormatLine("GT") && header.hasFormatLine("FT");
        self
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
                filter_strings.add(label);
            }
        }

        let plain = self.keep_text.then(|| PlainCalls::of(&ctx)).flatten();
        let (genotypes, all_filtered) = match &plain {
            Some(calls) => self.filter_plain(&ctx, calls)?,
            None => self.filter_genotypes(&ctx)?,
        };
        if all_filtered {
            filter_strings.add(Self::ALL_GTS_FILTERED);
        }

        // Site filters replace the previous set. Traversal uses Java string
        // hashes while genotype filters are sorted by GenotypeBuilder.
        let mut builder = VariantContextBuilder::fromOwnedVariant(ctx);
        if filter_strings.is_empty() {
            builder.passFilters();
        } else {
            builder.filters(filter_strings.iter().copied());
        }
        match (genotypes, plain) {
            (Some(new), None) => builder.genotypes(new),
            (None, _) => builder.validateInheritedGenotypes(),
            (Some(new), Some(_)) => builder.genotypesNoValidation(new),
        };
        Ok(builder.makeOwned()?)
    }

    /// The genotypes with the names of the filters that they fail, if one of them changes, and
    /// whether all variant samples fail one. All filters see the original record and the original genotype.
    fn filter_genotypes(&self, ctx: &VariantContext) -> NativeResult<FilteredCalls> {
        let all = ctx.getGenotypes().getGenotypes()?;
        // Genotypes with the same name share their labels, in the order of ListMap. A header has no
        // name twice, but this iterator takes the records of anybody.
        let mut same_name: HashMap<_, Vec<_>> = HashMap::new();
        if !all
            .windows(2)
            .all(|two| two[0].getSampleName() < two[1].getSampleName())
        {
            for gt in all {
                same_name.entry(gt.getSampleName()).or_default().push(gt);
            }
        }
        let mut changed = Vec::new();
        let mut labels = Vec::new();
        let (mut any_variant, mut all_filtered) = (false, true);
        for (i, gt) in all.iter().enumerate() {
            let group = same_name.get(&gt.getSampleName());
            labels.clear();
            for gt in group.map_or(std::slice::from_ref(&gt), Vec::as_slice) {
                for filter in &self.gt_filters {
                    labels.extend(filter.filter(ctx, gt)?);
                }
            }
            if gt.isCalled() && !gt.isHomRef() {
                any_variant = true;
                all_filtered &= !labels.is_empty();
            }
            if labels.is_empty() && !gt.isFiltered() {
                // The builder would return an equal genotype.
                if !changed.is_empty() {
                    changed.push(Arc::clone(gt));
                }
                continue;
            }
            if changed.is_empty() {
                changed.reserve_exact(all.len());
                changed.extend_from_slice(&all[..i]);
            }
            changed.push(Arc::new(with_filters(gt, &labels)));
        }
        let genotypes = (!changed.is_empty()).then(|| GenotypesContext::fromGenotypes(changed));
        Ok((genotypes, any_variant && all_filtered))
    }

    // Equivalence: EQP-PLAIN-CALLS
    /// The same for genotypes that stay text. They have no depth and no quality, and fail the same
    /// filters.
    fn filter_plain(
        &self,
        ctx: &VariantContext,
        calls: &PlainCalls,
    ) -> NativeResult<FilteredCalls> {
        let missing = GenotypeBuilder::new().make();
        let mut labels = Vec::new();
        for filter in &self.gt_filters {
            labels.extend(filter.filter(ctx, &missing)?.map(str::to_owned));
        }
        if labels.is_empty() {
            let genotypes = ctx.genotypesWithText(calls.text(), Genotype::clone);
            return Ok((Some(genotypes), false));
        }
        let filtered = with_filters(&missing, &labels);
        let text = calls.with_filter(filtered.getFilters().expect("it fails a filter"));
        let genotypes = ctx.genotypesWithText(text.into(), move |gt| with_filters(gt, &labels));
        Ok((Some(genotypes), calls.has_variant()))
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

#[cfg(test)]
mod tests {
    use super::super::{
        allele_balance_filter::AlleleBalanceFilter, depth_filter::DepthFilter,
        genotype_quality_filter::GenotypeQualityFilter,
    };
    use super::*;
    use ruhtsjdk::htsjdk::variant::vcf::{VCFEncoder, VCFFileReader, VCFReader};

    /// Every pair of genotypes, in each kind of record, with each set of filters
    #[test]
    fn genotypes_that_stay_text_are_filtered_like_decoded_ones() {
        const CALLS: [&str; 14] = [
            "0/0", "0|0", "0/1", "1|0", "1/1", "1/2", "./.", ".|.", "./0", "1|.", "0", ".",
            "0/0/1", "0/1:7",
        ];
        const ALLELES: [&str; 4] = ["A\tC", "A\tC,G", "A\t.", "AT\tA,<X>"];
        let mut text = String::from("##fileformat=VCFv4.2\n##contig=<ID=c>\n");
        for key in ["GT", "FT", "DP"] {
            text += &format!("##FORMAT=<ID={key},Number=1,Type=String,Description=\"x\">\n");
        }
        text += "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ta\tb\n";
        let mut rows = 0;
        for alleles in ALLELES {
            for first in CALLS {
                for second in CALLS {
                    let known = |call: &str| !(alleles == "A\t." && call.contains(['1', '2']));
                    let known =
                        |call: &str| known(call) && (alleles != "A\tC" || !call.contains('2'));
                    if !known(first) || !known(second) {
                        continue;
                    }
                    rows += 1;
                    let keys = if [first, second].iter().any(|c| c.contains(':')) {
                        "GT:DP"
                    } else {
                        "GT"
                    };
                    text +=
                        &format!("c\t{rows}\t.\t{alleles}\t.\t.\t.\t{keys}\t{first}\t{second}\n");
                }
            }
        }
        let file = std::env::temp_dir().join(format!("plain-calls-{}.vcf", std::process::id()));
        std::fs::write(&file, text).unwrap();
        for (depth, quality) in [(0, 0), (-1, 0), (0, -1), (-1, -1)] {
            let run = |keep: bool| {
                let mut reader = VCFFileReader::withRequirement(&file, false).unwrap();
                let header = Arc::new(reader.getFileHeader().clone());
                let mut records = FilterApplyingVariantIterator::new(
                    reader.iterator().unwrap(),
                    vec![Box::new(AlleleBalanceFilter::new(0.2))],
                    vec![
                        Box::new(DepthFilter::new(depth)),
                        Box::new(GenotypeQualityFilter::new(quality)),
                    ],
                );
                if keep {
                    records = records.keepText(&header);
                }
                let encoder = VCFEncoder::new(Arc::clone(&header), true, false);
                let mut found = Vec::new();
                let mut lazy = 0;
                while records.hasNext() {
                    let record = records.next().unwrap();
                    lazy += usize::from(record.getGenotypes().isLazyWithData());
                    let line = encoder.encode(&record).unwrap();
                    found.push((line, record.toString().unwrap()));
                }
                (found, lazy)
            };
            let ((expected, none), (found, lazy)) = (run(false), run(true));
            assert_eq!(found, expected, "{depth} {quality}");
            assert_eq!((found.len(), none), (rows, 0));
            assert!(lazy > 200, "{lazy}");
        }
        std::fs::remove_file(file).unwrap();
    }
}
