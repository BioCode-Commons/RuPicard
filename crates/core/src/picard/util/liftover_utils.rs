//! Port of picard/util/LiftoverUtils.java (owner T23).
// Copyright (c) 2017 The Broad Institute. See licenses/picard-LICENSE.txt.
use crate::helpers::{exceptions, lifecycle::log};
use crate::picard::{
    cmdline::command_line_program::NativeResult,
    vcf::liftover_vcf::{ORIGINAL_ALLELES, ORIGINAL_CONTIG, ORIGINAL_START},
};
use ruhtsjdk::htsjdk::{
    samtools::{
        reference::ReferenceSequence,
        util::{Interval, SequenceUtil, StringUtil},
    },
    variant::{
        variantcontext::{
            Allele, GenotypeBuilder, GenotypesContext, VariantAttribute, VariantContext,
            VariantContextBuilder,
        },
        vcf::VCFConstants,
    },
};
use rupicard_jdk::java::lang::double;
use std::{collections::HashMap, ops::Deref};

pub struct LiftoverUtils;

/// The unchanged case returns the caller's lazy context without decoding it.
pub enum FixedGenotypes<'a> {
    Original(&'a GenotypesContext),
    Remapped(Box<GenotypesContext>),
}

impl Deref for FixedGenotypes<'_> {
    type Target = GenotypesContext;
    fn deref(&self) -> &Self::Target {
        match self {
            Self::Original(calls) => calls,
            Self::Remapped(calls) => calls,
        }
    }
}

/// StringUtil.bytesToString uses a zero-based offset and a signed count.
pub(crate) fn target_bases(seq: &[u8], start: i32, end: i32) -> NativeResult<&[u8]> {
    let offset = start.wrapping_sub(1);
    let count = end.wrapping_sub(start).wrapping_add(1);
    if offset < 0 || count < 0 || (offset as usize + count as usize) > seq.len() {
        return Err(exceptions::error(
            "java.lang.StringIndexOutOfBoundsException",
            format!("offset {offset}, count {count}, length {}", seq.len()),
        )
        .into());
    }
    Ok(&seq[offset as usize..offset as usize + count as usize])
}

fn ordinary(allele: &Allele) -> bool {
    !allele.isSymbolic() && *allele != Allele::SPAN_DEL
}

fn allele_list(alleles: &[Allele]) -> String {
    format!("[{}]", StringUtil::join(", ", alleles))
}

#[allow(non_snake_case)]
impl LiftoverUtils {
    pub const SWAPPED_ALLELES: &'static str = "SwappedAlleles";
    pub const REV_COMPED_ALLELES: &'static str = "ReverseComplementedAlleles";
    pub const DEFAULT_TAGS_TO_REVERSE: &'static [&'static str] = &["AF"];
    pub const DEFAULT_TAGS_TO_DROP: &'static [&'static str] = &["MAX_AF"];

    pub fn liftVariant(
        source: &VariantContext,
        target: Option<&Interval>,
        ref_seq: &ReferenceSequence,
        write_original_position: bool,
        write_original_alleles: bool,
    ) -> NativeResult<Option<VariantContext>> {
        let Some(target) = target else {
            return Ok(None);
        };
        let builder = if target.isNegativeStrand() {
            Self::reverseComplementVariantContext(source, target, ref_seq)?
        } else {
            Self::liftSimpleVariantContext(source, Some(target))
        };
        let Some(mut builder) = builder else {
            return Ok(None);
        };

        // fromVariant already copied applied filters in their original order.
        // getFilters() on an unfiltered source instead yields an empty set.
        if !source.filtersWereApplied() {
            builder.passFilters();
        }
        builder.log10PError(source.getLog10PError());
        let alleles = builder.getAlleles()?;
        if source.hasAttribute(VCFConstants::END_KEY) && !alleles.iter().any(Allele::isSymbolic) {
            builder.attribute(VCFConstants::END_KEY, builder.getStop() as i32);
        } else {
            builder.rmAttribute(VCFConstants::END_KEY);
        }
        builder.rmAttribute(Self::SWAPPED_ALLELES);
        if target.isNegativeStrand() {
            builder.attribute(Self::REV_COMPED_ALLELES, true);
        } else {
            builder.rmAttribute(Self::REV_COMPED_ALLELES);
        }
        builder.id(source.getID());
        if write_original_position {
            builder.attribute(ORIGINAL_CONTIG, source.getContig());
            builder.attribute(ORIGINAL_START, source.getStart());
        }
        if write_original_alleles && source.getAlleles() != alleles {
            let strings = Self::allelesToStringList(source.getAlleles());
            builder.attribute(
                ORIGINAL_ALLELES,
                VariantAttribute::List(strings.into_iter().map(VariantAttribute::String).collect()),
            );
        }
        let lifted = builder.makeOwned()?;
        Ok(Some(lifted))
    }

    pub fn allelesToStringList(alleles: &[Allele]) -> Vec<String> {
        alleles
            .iter()
            .map(|a| {
                if a.isNoCall() {
                    Allele::NO_CALL_STRING.to_owned()
                } else {
                    a.getDisplayString()
                }
            })
            .collect()
    }

    pub fn liftSimpleVariantContext(
        source: &VariantContext,
        target: Option<&Interval>,
    ) -> Option<VariantContextBuilder> {
        let target = target?;
        if source.getReference().length() != target.length() {
            return None;
        }
        let mut builder = VariantContextBuilder::fromVariant(source);
        builder
            .chr(target.getContig())
            .start(i64::from(target.getStart()))
            .stop(i64::from(target.getEnd()));
        Some(builder)
    }

    pub fn reverseComplementVariantContext(
        source: &VariantContext,
        target: &Interval,
        ref_seq: &ReferenceSequence,
    ) -> NativeResult<Option<VariantContextBuilder>> {
        if target.isPositiveStrand() {
            return Err(exceptions::error(
                "java.lang.IllegalArgumentException",
                "This should only be called for negative strand liftovers",
            )
            .into());
        }
        let start = target.getStart();
        let stop = target.getEnd();
        let original = source.getAlleles();
        let mut builder = VariantContextBuilder::fromVariant(source);
        builder
            .rmAttribute(VCFConstants::END_KEY)
            .chr(target.getContig())
            .start(i64::from(start))
            .stop(i64::from(stop))
            .alleles(Self::reverseComplementAlleles(original)?);

        if Self::isIndelForLiftover(source) {
            let alleles = builder.getAlleles()?;
            if Self::referenceAlleleDiffersFromReferenceForIndel(&alleles, ref_seq, start, stop)? {
                return Ok(None);
            }
            Self::leftAlignVariant(&mut builder, start, stop, &alleles, ref_seq)?;
        }
        let fixed = Self::fixGenotypes(source.getGenotypes(), original, &builder.getAlleles()?)?;
        match fixed {
            FixedGenotypes::Remapped(calls) => builder.genotypes(*calls),
            // The pinned builder requires an owned context to enable
            // genotype validation. Keep the original genotype objects.
            FixedGenotypes::Original(calls) => builder.genotypes(GenotypesContext::copy(calls)?),
        };
        Ok(Some(builder))
    }

    fn isIndelForLiftover(vc: &VariantContext) -> bool {
        if vc.getReference().length() != 1 {
            vc.getAlternateAlleles().iter().any(ordinary)
        } else {
            vc.getAlleles()
                .iter()
                .any(|a| ordinary(a) && a.length() != 1)
        }
    }

    fn reverseComplementAlleles(original: &[Allele]) -> NativeResult<Vec<Allele>> {
        original.iter().map(Self::reverseComplement).collect()
    }

    fn reverseComplement(old: &Allele) -> NativeResult<Allele> {
        if !ordinary(old) || old.isNoCall() {
            return Ok(old.clone());
        }
        let bases = SequenceUtil::reverseComplement(&old.getBaseString());
        Ok(Allele::create(bases, old.isReference())?)
    }

    pub fn fixGenotypes<'a>(
        originals: &'a GenotypesContext,
        original_alleles: &[Allele],
        new_alleles: &[Allele],
    ) -> NativeResult<FixedGenotypes<'a>> {
        if original_alleles == new_alleles {
            return Ok(FixedGenotypes::Original(originals));
        }
        if original_alleles.len() != new_alleles.len() {
            return Err(exceptions::error("java.lang.IllegalStateException", format!("Error in allele lists: the original and new allele lists are not the same length: {} / {}", allele_list(original_alleles), allele_list(new_alleles))).into());
        }
        // Freeze the same two fields used by Allele equality and hashing.
        fn key(a: &Allele) -> (bool, &[u8]) {
            (a.isReference(), a.getDisplayBases())
        }
        let mapping: HashMap<_, _> = original_alleles.iter().map(key).zip(new_alleles).collect();
        let mut fixed = GenotypesContext::withCapacity(originals.size())?;
        for gt in originals.iterator()? {
            let mut alleles = Vec::with_capacity(gt.getAlleles().len());
            for allele in gt.getAlleles() {
                let replacement = if allele.isNoCall() {
                    allele
                } else {
                    mapping.get(&key(allele)).copied().ok_or_else(|| {
                        exceptions::error(
                            "java.lang.IllegalStateException",
                            format!(
                                "Allele not found: {allele}, {}/ {}",
                                allele_list(original_alleles),
                                allele_list(new_alleles)
                            ),
                        )
                    })?
                };
                alleles.push(replacement.clone());
            }
            fixed.add(GenotypeBuilder::fromGenotype(gt).alleles(alleles).make())?;
        }
        Ok(FixedGenotypes::Remapped(Box::new(fixed)))
    }

    pub fn swapRefAlt(
        vc: &VariantContext,
        annotations_to_reverse: &[String],
        annotations_to_drop: &[String],
    ) -> NativeResult<VariantContext> {
        if !vc.isBiallelic() || !vc.isSNP() {
            return Err(exceptions::error(
                "java.lang.IllegalArgumentException",
                format!(
                    "swapRefAlt can only process biallelic, SNPS, found {}",
                    vc.toString()?
                ),
            )
            .into());
        }
        let mut swapped = VariantContextBuilder::fromVariant(vc);
        swapped.attribute(Self::SWAPPED_ALLELES, true);
        let old = vc.getAlleles();
        swapped.alleleStrings([old[1].getBaseString(), old[0].getBaseString()])?;
        let new = swapped.getAlleles()?;
        let mut calls = GenotypesContext::withCapacity(vc.getGenotypes().size())?;
        for gt in vc.getGenotypes().iterator()? {
            let mut alleles = Vec::with_capacity(gt.getAlleles().len());
            for a in gt.getAlleles() {
                let replacement = if a.isNoCall() {
                    a
                } else if *a == old[0] {
                    &new[1]
                } else if *a == old[1] {
                    &new[0]
                } else {
                    return Err(exceptions::error("java.lang.NullPointerException", "Cannot invoke \"htsjdk.variant.variantcontext.Allele.isNoCall()\" because \"allele\" is null").into());
                };
                alleles.push(replacement.clone());
            }
            let mut builder = GenotypeBuilder::fromGenotype(gt);
            builder.alleles(alleles);
            if let Some(&[ref_depth, alt_depth]) = gt.getAD() {
                builder.AD([alt_depth, ref_depth]);
            } else {
                builder.noAD();
            }
            if let Some(&[rr, ra, aa]) = gt.getPL() {
                builder.PL([aa, ra, rr]);
            } else {
                builder.noPL();
            }
            calls.add(builder.make())?;
        }
        swapped.genotypes(calls);

        for key in vc.getAttributes().keys() {
            if annotations_to_drop.iter().any(|name| name == key) {
                swapped.rmAttribute(key);
            } else if annotations_to_reverse.iter().any(|name| name == key)
                && vc.getAttributeAsString(key, "").as_deref()
                    != Some(VCFConstants::MISSING_VALUE_v4)
            {
                let value = vc.getAttributeAsDouble(key, -1.0)?;
                // The original comparison excludes NaN from warnings.
                if !value.is_nan() && !(0.0..=1.0).contains(&value) {
                    log("picard.util.LiftoverUtils").warn([format!(
                        "Trying to reverse attribute {key} but found value that isn't between 0 and 1: ({}) in variant {}. Results might be wrong.",
                        double::toString(value),
                        vc.toString()?
                    )]);
                }
                swapped.attribute(key, 1.0 - value);
            }
        }
        Ok(swapped.makeOwned()?)
    }

    fn referenceAlleleDiffersFromReferenceForIndel(
        alleles: &[Allele],
        ref_seq: &ReferenceSequence,
        start: i32,
        end: i32,
    ) -> NativeResult<bool> {
        let reference = target_bases(ref_seq.getBases(), start, end)?;
        let allele = alleles.iter().find(|a| a.isReference()).ok_or_else(|| {
            exceptions::error(
                "java.lang.IllegalStateException",
                "Error: no reference allele was present",
            )
        })?;
        Ok(!reference.eq_ignore_ascii_case(allele.getBaseString().as_bytes()))
    }

    pub fn leftAlignVariant(
        builder: &mut VariantContextBuilder,
        start: i32,
        end: i32,
        alleles: &[Allele],
        ref_seq: &ReferenceSequence,
    ) -> NativeResult<()> {
        if Self::referenceAlleleDiffersFromReferenceForIndel(alleles, ref_seq, start, end)? {
            return Err(exceptions::error(
                "java.lang.IllegalArgumentException",
                format!(
                    "Reference allele doesn't match reference at {}:{start}-{end}",
                    ref_seq.getName()
                ),
            )
            .into());
        }

        // Each ordinary allele changes in lockstep. Retain its original
        // index so symbolic alleles and spanning deletions stay in place.
        let mut bases: Vec<_> = alleles
            .iter()
            .enumerate()
            .filter(|(_, a)| ordinary(a))
            .map(|(i, a)| (i, a.getBases().to_vec()))
            .collect();
        let (mut left, mut right) = (start, end);
        loop {
            let before = (left, right);
            if bases.iter().any(|(_, a)| a.is_empty()) {
                return Err(exceptions::error(
                    "java.lang.ArrayIndexOutOfBoundsException",
                    "Index -1 out of bounds for length 0",
                )
                .into());
            }
            if right > 1
                && bases
                    .first()
                    .is_some_and(|(_, first)| bases.iter().all(|(_, a)| a.last() == first.last()))
            {
                for (_, a) in &mut bases {
                    *a = Self::truncateBase(a, true);
                }
                right = right.wrapping_sub(1);
            }
            if bases.iter().any(|(_, a)| a.is_empty()) {
                let extend_left = left > 1;
                let index = if extend_left {
                    left.wrapping_sub(2)
                } else {
                    right
                };
                let &extra = ref_seq.getBases().get(index as usize).ok_or_else(|| {
                    exceptions::error(
                        "java.lang.ArrayIndexOutOfBoundsException",
                        format!(
                            "Index {index} out of bounds for length {}",
                            ref_seq.length()
                        ),
                    )
                })?;
                if extend_left {
                    left = left.wrapping_sub(1);
                } else {
                    right = right.wrapping_add(1);
                }
                for (_, a) in &mut bases {
                    *a = if extend_left {
                        Self::extendOneBase(a, extra)
                    } else {
                        Self::extendOneBaseWithDirection(a, extra, false)
                    };
                }
            }
            if before == (left, right) {
                break;
            }
        }
        while bases.first().is_some_and(|(_, first)| {
            bases
                .iter()
                .all(|(_, a)| a.len() >= 2 && a.first() == first.first())
        }) {
            for (_, a) in &mut bases {
                *a = Self::truncateBase(a, false);
            }
            left = left.wrapping_add(1);
        }
        builder.start(i64::from(left)).stop(i64::from(right));
        let mut fixed = alleles.to_vec();
        for (i, bytes) in bases {
            fixed[i] = Allele::create(bytes, alleles[i].isReference())?;
        }
        builder.alleles(fixed);
        Ok(())
    }

    fn truncateBase(allele: &[u8], truncate_rightmost: bool) -> Vec<u8> {
        if truncate_rightmost {
            allele[..allele.len() - 1].to_vec()
        } else {
            allele[1..].to_vec()
        }
    }

    fn extendOneBase(bases: &[u8], base: u8) -> Vec<u8> {
        Self::extendOneBaseWithDirection(bases, base, true)
    }

    fn extendOneBaseWithDirection(bases: &[u8], base: u8, extend_left: bool) -> Vec<u8> {
        let mut extended = Vec::with_capacity(bases.len() + 1);
        if extend_left {
            extended.push(base);
        }
        extended.extend_from_slice(bases);
        if !extend_left {
            extended.push(base);
        }
        extended
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn remap_distinguishes_symbolic_alleles_and_keeps_no_calls() {
        let original = [Allele::REF_A, Allele::SV_SIMPLE_DEL, Allele::SV_SIMPLE_INS];
        let lifted = [Allele::REF_T, Allele::SV_SIMPLE_DEL, Allele::SV_SIMPLE_INS];
        let genotype =
            GenotypeBuilder::create("s", [Allele::SV_SIMPLE_DEL, Allele::NO_CALL, Allele::REF_A]);
        let mut calls = GenotypesContext::create();
        calls.add(genotype).unwrap();
        let fixed = LiftoverUtils::fixGenotypes(&calls, &original, &lifted).unwrap();
        assert_eq!(
            fixed.iterator().unwrap().next().unwrap().getAlleles(),
            [Allele::SV_SIMPLE_DEL, Allele::NO_CALL, Allele::REF_T]
        );
    }
}
