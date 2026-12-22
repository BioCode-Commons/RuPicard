//! Allele and diploid genotype projection from picard/util/AlleleSubsettingUtils.java.
#![allow(non_snake_case)]

use crate::picard::{
    cmdline::command_line_program::NativeResult, fingerprint::snp::NativeSnp, util::math_util,
};
use ruhtsjdk::htsjdk::{
    samtools::util::StringUtil,
    variant::variantcontext::{
        Allele, GenotypeBuilder, GenotypeLikelihoods as GL, GenotypesContext, VariantContext,
        VariantContextBuilder,
    },
};
use rupicard_jdk::java::lang::throwable::{JResult, JavaException};
use std::borrow::Cow;

pub struct AlleleSubsettingUtils;

fn illegal(message: &str) -> JavaException {
    JavaException {
        class: "java.lang.IllegalArgumentException",
        message: Some(message.into()),
    }
}

fn at(values: &[i32], i: i32) -> JResult<i32> {
    values
        .get(i as usize)
        .copied()
        .ok_or_else(|| JavaException {
            class: "java.lang.ArrayIndexOutOfBoundsException",
            message: Some(format!("Index {i} out of bounds for length {}", values.len()).into()),
        })
}

fn index_of(alleles: &[Allele], target: &Allele) -> i32 {
    alleles
        .iter()
        .position(|a| a == target)
        .map_or(-1, |i| i as i32)
}

impl AlleleSubsettingUtils {
    const NON_REF_ALLELE: Allele = Allele::NON_REF_ALLELE;
    const DIPLOID_NO_CALL: [Allele; 2] = [Allele::NO_CALL, Allele::NO_CALL];

    /// Return the caller's object unchanged on the direct biallelic match.
    pub fn subsetVCToMatchSnp<'a>(
        ctx: &'a VariantContext,
        snp: &NativeSnp,
    ) -> NativeResult<Option<Cow<'a, VariantContext>>> {
        if ctx.isFiltered() || ctx.getReference().length() != 1 {
            return Ok(None);
        }
        let [one, two] = [snp.getAllele1(), snp.getAllele2()];
        let base = StringUtil::toUpperCase(ctx.getReference().getBases()[0]);
        let Some(reference) = [one, two]
            .into_iter()
            .find(|&b| StringUtil::toUpperCase(b) == base)
        else {
            return Ok(None);
        };
        let other = if one == reference { two } else { one };
        let alts = ctx.getAlternateAlleles();
        if let Some(alt) = alts.iter().find(|a| {
            a.length() == 1
                && StringUtil::toUpperCase(a.getBases()[0]) == StringUtil::toUpperCase(other)
        }) {
            if ctx.isBiallelic() {
                return Ok(Some(Cow::Borrowed(ctx)));
            }
            let keep = [ctx.getReference().clone(), alt.clone()];
            return Ok(Some(Cow::Owned(Self::subsetAlleles(ctx, Some(&keep))?)));
        }
        if let Some(alt) = alts.iter().find(|a| **a == Self::NON_REF_ALLELE) {
            let subset;
            let source = if ctx.isBiallelic() {
                ctx
            } else {
                let keep = [ctx.getReference().clone(), alt.clone()];
                subset = Self::subsetAlleles(ctx, Some(&keep))?;
                &subset
            };
            let replacement = Allele::createAlternateByte(other)?;
            return Ok(Some(Cow::Owned(Self::swapAlleles(
                source,
                &Self::NON_REF_ALLELE,
                &replacement,
            )?)));
        }
        Ok(None)
    }

    pub fn subsetAlleles(
        original: &VariantContext,
        keep: Option<&[Allele]>,
    ) -> NativeResult<VariantContext> {
        let mut builder = VariantContextBuilder::fromVariant(original);
        builder.allelesOptional(keep.map(<[Allele]>::to_vec));
        let genotypes = Self::subsetAllelesGenotypes(
            Some(original.getGenotypes()),
            Some(original.getAlleles()),
            keep,
        )?;
        Ok(builder.genotypes(genotypes).make()?)
    }

    pub fn swapAlleles(
        original: &VariantContext,
        old: &Allele,
        new: &Allele,
    ) -> NativeResult<VariantContext> {
        let Some(i) = original.getAlleles().iter().position(|a| a == old) else {
            return Err(illegal(&format!(
                "Couldn't find allele {old} in VariantContext {}",
                original.toString()?
            ))
            .into());
        };
        let mut alleles = original.getAlleles().to_vec();
        alleles[i] = new.clone();
        let mut builder = VariantContextBuilder::fromVariant(original);
        builder.alleles(alleles);
        let mut genotypes = GenotypesContext::withCapacity(original.getGenotypes().size())?;
        for g in original.getGenotypes().iterator()? {
            if !g.getAlleles().contains(old) {
                genotypes.add(g.clone())?;
            } else {
                let mapped = g
                    .getAlleles()
                    .iter()
                    .map(|a| if a == old { new.clone() } else { a.clone() })
                    .collect::<Vec<_>>();
                genotypes.add(GenotypeBuilder::fromGenotype(g).alleles(mapped).make())?;
            }
        }
        Ok(builder.genotypes(genotypes).make()?)
    }

    /// GenotypesContext overload of subsetAlleles. Input validation order is
    /// observable when callers supply several invalid arguments at once.
    pub fn subsetAllelesGenotypes(
        genotypes: Option<&GenotypesContext>,
        original: Option<&[Allele]>,
        keep: Option<&[Allele]>,
    ) -> NativeResult<GenotypesContext> {
        let genotypes = Self::nonNull(genotypes, "original GenotypesContext must not be null.")?;
        let keep = Self::nonNull(keep, "allelesToKeep is null.")?;
        let keep = Self::nonEmpty(Some(keep), "must keep at least one allele.")?;
        Self::validateTrue(
            keep[0].isReference(),
            "First allele must be the reference allele.",
        )?;
        let original = original.ok_or(JavaException {
            class: "java.lang.NullPointerException",
            message: None,
        })?;
        Self::validateTrue(
            keep.iter().all(|a| original.contains(a)),
            "OriginalAlleles must contain allelesToKeep.",
        )?;
        let mut last = -1;
        for a in keep {
            let index = index_of(original, a);
            Self::validateTrue(
                last < index,
                "alleles to keep must maintain the order of the original alleles.",
            )?;
            last = index;
        }
        let indices: Vec<_> = keep.iter().map(|a| index_of(original, a)).collect();
        let mut result = GenotypesContext::withCapacity(genotypes.size())?;
        let likelihood_indices = Self::subsettedPLIndices(original, keep)?;
        for g in genotypes.iterator()? {
            Self::validateTrue(g.getPloidy() == 2, "only implemented for ploidy 2 for now.")?;
            let expected = GL::numLikelihoods(keep.len() as i32, 2)?;
            let mut new_pls = None;
            let mut log10_gq = -1.;
            if let Some(pls) = g.getPL()
                && pls.len() != expected as usize
            {
                let mut subset = likelihood_indices
                    .iter()
                    .map(|&i| at(pls, i))
                    .collect::<JResult<Vec<_>>>()?;
                let minimum = math_util::min_i32(subset.as_slice())?;
                for pl in &mut subset {
                    *pl = pl.wrapping_sub(minimum);
                }
                let best = math_util::index_of_min_i32(subset.as_slice())?;
                log10_gq =
                    GL::getGQLog10FromLikelihoods(best, GL::fromPLs(&subset).getAsVector()?)?;
                new_pls = Some(subset);
            }
            let mut builder = GenotypeBuilder::fromGenotype(g);
            if let Some(pls) = new_pls {
                builder.PL(pls.as_slice()).log10PError(log10_gq);
                let best = math_util::index_of_min_i32(pls.as_slice())?;
                let pair = GL::getAlleles(best, 2)?;
                builder.alleles(
                    pair.iter()
                        .map(|&i| keep[i as usize].clone())
                        .collect::<Vec<_>>(),
                );
            } else {
                // Picard intentionally takes the no-call branch even if PL
                // is present but already has the expected number of entries.
                builder.noPL().noGQ().alleles(Self::DIPLOID_NO_CALL);
            }
            if let Some(ad) = g.getAD() {
                let subset = indices
                    .iter()
                    .map(|&i| at(ad, i))
                    .collect::<JResult<Vec<_>>>()?;
                builder.AD(subset);
            }
            result.add(builder.make())?;
        }
        Ok(result)
    }

    pub fn subsettedPLIndices(original: &[Allele], new: &[Allele]) -> NativeResult<Vec<i32>> {
        let mut result = vec![0; GL::numLikelihoods(new.len() as i32, 2)? as usize];
        let n = GL::numLikelihoods(original.len() as i32, 2)?;
        for old in 0..n {
            let pair = GL::getAllelePair(old)?;
            let a = &original[pair.alleleIndex1 as usize];
            let b = &original[pair.alleleIndex2 as usize];
            if new.contains(a) && new.contains(b) {
                let index = GL::calculatePLindex(index_of(new, a), index_of(new, b));
                result[index as usize] = old;
            }
        }
        Ok(result)
    }
    fn validateTrue(condition: bool, msg: &str) -> JResult<()> {
        if condition { Ok(()) } else { Err(illegal(msg)) }
    }
    fn nonNull<T>(object: Option<T>, message: &str) -> JResult<T> {
        object.ok_or_else(|| illegal(message))
    }
    fn nonEmpty<'a, T>(collection: Option<&'a [T]>, message: &str) -> JResult<&'a [T]> {
        let collection = Self::nonNull(collection, &format!("The collection is null: {message}"))?;
        if collection.is_empty() {
            Err(illegal(&format!("The collection is empty: {message}")))
        } else {
            Ok(collection)
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn triangular_indices() {
        let a = [
            Allele::create("A", true).unwrap(),
            Allele::create("T", false).unwrap(),
            Allele::create("C", false).unwrap(),
        ];
        let k = [a[0].clone(), a[2].clone()];
        assert_eq!(
            AlleleSubsettingUtils::subsettedPLIndices(&a, &k).unwrap(),
            [0, 3, 5]
        );
    }
    #[test]
    fn null_precedes_empty() {
        let error =
            AlleleSubsettingUtils::subsetAllelesGenotypes(None, None, Some(&[])).unwrap_err();
        assert_eq!(
            error
                .downcast_ref::<JavaException>()
                .unwrap()
                .message
                .as_ref()
                .unwrap()
                .to_string_lossy(),
            "original GenotypesContext must not be null."
        );
    }
    #[test]
    fn equal_likelihood_count_is_no_call() {
        let a = [
            Allele::create("C", true).unwrap(),
            Allele::create("G", false).unwrap(),
        ];
        let g = GenotypeBuilder::createWithLikelihoods("S", a.clone(), &[-1., 0., -5.]);
        let mut gs = GenotypesContext::create();
        gs.add(g).unwrap();
        let out =
            AlleleSubsettingUtils::subsetAllelesGenotypes(Some(&gs), Some(&a), Some(&a)).unwrap();
        let g = out.iterator().unwrap().next().unwrap();
        assert!(g.isNoCall() && !g.hasPL() && !g.hasGQ());
    }
}
