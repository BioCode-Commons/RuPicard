//! Port of `picard/util/LiftoverUtils.java` (owner: T23).

use crate::helpers::hts_vcf::unmapped;
use ruhtsjdk::htsjdk::{
    samtools::util::{Interval, SequenceUtil},
    variant::variantcontext::{
        Allele, GenotypeBuilder, GenotypesContext, VariantContext, VariantContextBuilder,
    },
};
use rupicard_boundary::channel::Fault;

fn real(a: &Allele) -> bool {
    !a.isSymbolic() && *a != Allele::SPAN_DEL
}

fn left_align(
    alleles: &mut [Allele],
    seq: &[u8],
    start: &mut i32,
    end: &mut i32,
) -> Result<(), Fault> {
    // Each real allele changes in lockstep. Symbolic and spanning alleles
    // retain their positions in the original allele list.
    let mut bases: Vec<_> = alleles
        .iter()
        .filter(|a| real(a))
        .map(|a| a.getBases().to_vec())
        .collect();
    loop {
        let old = (*start, *end);
        if *end > 1 && bases.iter().all(|a| a.last() == bases[0].last()) {
            for a in &mut bases {
                a.pop();
            }
            *end -= 1;
        }
        if bases.iter().any(Vec::is_empty) {
            if *start > 1 {
                *start -= 1;
                for a in &mut bases {
                    a.insert(0, seq[*start as usize - 1]);
                }
            } else {
                let extra = *seq
                    .get(*end as usize)
                    .ok_or_else(|| Fault::Internal("extension outside target sequence".into()))?;
                for a in &mut bases {
                    a.push(extra);
                }
                *end += 1;
            }
        }
        if old == (*start, *end) {
            break;
        }
    }
    while bases.iter().all(|a| a.len() >= 2 && a[0] == bases[0][0]) {
        for a in &mut bases {
            a.remove(0);
        }
        *start += 1;
    }
    for (a, b) in alleles.iter_mut().filter(|a| real(a)).zip(bases) {
        *a = Allele::create(b, a.isReference()).map_err(unmapped)?;
    }
    Ok(())
}

pub(crate) fn target_bases(seq: &[u8], start: i32, end: i32) -> Result<&[u8], Fault> {
    seq.get(start as usize - 1..end as usize)
        .ok_or_else(|| Fault::Internal("chain target outside reference".into()))
}

pub(crate) fn lift(
    v: &VariantContext,
    target: &Interval,
    seq: &[u8],
    position: bool,
    original: bool,
) -> Result<Option<VariantContext>, Fault> {
    let mut b = VariantContextBuilder::fromVariant(v);
    let (mut start, mut end) = (target.getStart(), target.getEnd());
    let mut alleles = v.getAlleles().to_vec();
    if target.isNegativeStrand() {
        for a in alleles.iter_mut().filter(|a| real(a) && !a.isNoCall()) {
            *a = Allele::create(
                SequenceUtil::reverseComplement(&a.getBaseString()),
                a.isReference(),
            )
            .map_err(unmapped)?;
        }
        let indel = if v.getReference().length() != 1 {
            v.getAlternateAlleles().iter().any(real)
        } else {
            v.getAlleles().iter().any(|a| real(a) && a.length() != 1)
        };
        if indel {
            if !target_bases(seq, start, end)?.eq_ignore_ascii_case(alleles[0].getBases()) {
                return Ok(None);
            }
            left_align(&mut alleles, seq, &mut start, &mut end)?;
        }
        b.alleles(alleles.clone())
            .attribute("ReverseComplementedAlleles", true);
        if alleles != v.getAlleles() {
            let mut genotypes = Vec::new();
            for g in v.getGenotypes().iterator().map_err(unmapped)? {
                let mut fixed = Vec::new();
                for a in g.getAlleles() {
                    fixed.push(if a.isNoCall() {
                        a.clone()
                    } else {
                        alleles[v.getAlleleIndex(a) as usize].clone()
                    });
                }
                genotypes.push(
                    GenotypeBuilder::fromGenotype(g)
                        .alleles(fixed)
                        .make()
                        .into(),
                );
            }
            b.genotypes(GenotypesContext::fromGenotypes(genotypes));
        }
    } else {
        b.rmAttribute("ReverseComplementedAlleles");
    }
    b.chr(target.getContig())
        .start(i64::from(start))
        .stop(i64::from(end))
        .rmAttribute("SwappedAlleles");
    if !v.isFiltered() {
        b.passFilters();
    }
    if v.hasAttribute("END") && !alleles.iter().any(Allele::isSymbolic) {
        b.attribute("END", end);
    } else {
        b.rmAttribute("END");
    }
    if position {
        b.attribute("OriginalContig", v.getContig())
            .attribute("OriginalStart", v.getStart());
    }
    if original && alleles != v.getAlleles() {
        let list = v
            .getAlleles()
            .iter()
            .map(Allele::getDisplayString)
            .collect::<Vec<_>>()
            .join(",");
        b.attribute("OriginalAlleles", list);
    }
    b.make().map(Some).map_err(unmapped)
}
