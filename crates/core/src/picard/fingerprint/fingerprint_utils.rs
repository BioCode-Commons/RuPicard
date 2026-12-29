//! Port of picard/fingerprint/FingerprintUtils.java.
#![allow(non_snake_case)]
use super::{
    fingerprint::NativeFingerprint, haplotype_probabilities::HaplotypeProbabilities, snp::NativeSnp,
};
use crate::helpers::paths::absolute_path;
use crate::helpers::{exceptions, hts_vcf2::VariantTree};
use crate::picard::{cmdline::command_line_program::NativeResult, util::graph_utils::groups_order};
use ruhtsjdk::htsjdk::{
    samtools::{
        SAMSequenceDictionary,
        reference::{ReferenceSequenceFile, ReferenceSequenceFileFactory},
    },
    variant::{
        variantcontext::{
            Allele, GenotypeBuilder, VariantContext, VariantContextBuilder,
            writer::{VariantContextWriter, VariantContextWriterBuilder},
        },
        vcf::{VCFHeader, VCFHeaderLine, VCFMetadataLine, VCFStandardHeaderLines},
    },
};
use rupicard_jdk::java::{lang::j_str::JStr, util::date::now_string};
use std::{collections::BTreeMap, path::Path, rc::Rc};

pub struct FingerprintUtils;
pub struct VariantContextSet {
    dictionary: Option<SAMSequenceDictionary>,
    variants: VariantTree<VariantContext>,
}
impl VariantContextSet {
    pub fn new(dict: Option<&SAMSequenceDictionary>) -> Self {
        Self {
            dictionary: dict.cloned(),
            variants: VariantTree::new(),
        }
    }
    pub fn add(&mut self, vc: VariantContext) -> NativeResult<bool> {
        let dict=self.dictionary.as_ref().ok_or_else(|| exceptions::error("java.lang.NullPointerException", "Cannot invoke \"htsjdk.samtools.SAMSequenceDictionary.getSequenceIndex(String)\" because \"dict\" is null"))?;
        let contig = dict.getSequenceIndex(vc.getContig());
        Ok(self.variants.add(contig, vc.getStart(), vc))
    }
}
type ContextStream<'a> = Box<dyn Iterator<Item = NativeResult<VariantContext>> + 'a>;

impl FingerprintUtils {
    pub fn writeFingerPrint(
        fingerprint: &NativeFingerprint,
        output: &Path,
        reference_file: &Path,
        sample: &str,
        source: &str,
        representative_only: bool,
    ) -> NativeResult<()> {
        let mut reference = ReferenceSequenceFileFactory::getReferenceSequenceFile(reference_file)?;
        let result = (|| -> NativeResult<()> {
            let mut writer =
                Self::getVariantContextWriter(output, reference_file, sample, source, &*reference)?;
            let written = (|| -> NativeResult<()> {
                let set = Self::createVCSetFromFingerprint(
                    fingerprint,
                    &mut *reference,
                    sample,
                    representative_only,
                )?;
                for variant in set.variants {
                    writer.add(variant)?;
                }
                Ok(())
            })();
            let closed = writer.close();
            written?;
            closed?;
            Ok(())
        })();
        let closed = reference.close();
        result?;
        closed?;
        Ok(())
    }
    fn getVariantContextWriter(
        output: &Path,
        reference_file: &Path,
        sample: &str,
        source: &str,
        reference: &dyn ReferenceSequenceFile,
    ) -> NativeResult<Box<dyn VariantContextWriter>> {
        let mut builder = VariantContextWriterBuilder::new();
        builder
            .setReferenceDictionary(reference.getSequenceDictionary()?.cloned())
            .setOutputFile(output)?;
        let mut writer = builder.build()?;
        let path = absolute_path(reference_file);
        let mut lines: Vec<VCFMetadataLine> = vec![
            VCFHeaderLine::new("reference", path.to_string_lossy().as_ref())?.into(),
            VCFHeaderLine::new("source", source)?.into(),
            VCFHeaderLine::new("fileDate", now_string())?.into(),
        ];
        for key in ["PL", "AD", "DP"] {
            lines.push(VCFStandardHeaderLines::getFormatLine(key)?.clone().into());
        }
        let mut header = VCFHeader::fromMetaDataAndSamples(lines, vec![sample.into()])?;
        header.setSequenceDictionary(reference.getSequenceDictionary()?.ok_or_else(|| {
            exceptions::error("java.lang.NullPointerException", "missing dictionary")
        })?)?;
        writer.writeHeader(&header)?;
        Ok(writer)
    }
    pub fn createVCSetFromFingerprint(
        fingerprint: &NativeFingerprint,
        reference: &mut dyn ReferenceSequenceFile,
        sample: &str,
        representative_only: bool,
    ) -> NativeResult<VariantContextSet> {
        let mut set = VariantContextSet::new(reference.getSequenceDictionary()?);
        let mut index = BTreeMap::<Rc<JStr>, usize>::new();
        let mut names = Vec::new();
        let mut counts = Vec::new();
        let mut events = Vec::new();
        for (_, hp) in fingerprint.entries() {
            let snps = if representative_only {
                vec![hp.getRepresentativeSnp()?.ok_or_else(|| {
                    exceptions::error(
                        "java.lang.NullPointerException",
                        "missing representative SNP",
                    )
                })?]
            } else {
                hp.getHaplotype()
                    .ok_or_else(|| {
                        exceptions::error("java.lang.NullPointerException", "missing haplotype")
                    })?
                    .borrow()
                    .getSnps()
                    .values()
            };
            for snp in snps {
                let Some(name) = snp.getName().filter(|s| !s.isEmpty()) else {
                    continue;
                };
                if let Some(&i) = index.get(&name) {
                    counts[i] += 1;
                    events.push(None);
                } else {
                    let i = names.len();
                    events.push(Some(i));
                    index.insert(name.clone(), i);
                    names.push(name);
                    counts.push(1u64);
                }
            }
        }
        // The order of groupingBy determines which duplicate is reported when
        // several names are repeated.
        let hashes: Vec<_> = names.iter().map(|s| s.hashCode()).collect();
        for i in groups_order(&hashes, events, |i, j| names[i].cmp(&names[j])) {
            if counts[i] > 1 {
                return Err(exceptions::error(
                    "java.lang.IllegalArgumentException",
                    format!(
                        "Found same SNP name twice ({}) in fingerprint. Cannot create a VCF.",
                        names[i].to_string_lossy()
                    ),
                )
                .into());
            }
        }
        for (_, hp) in fingerprint.entries() {
            for variant in
                Self::getVariantContext(reference, sample, hp.as_ref(), representative_only)?
            {
                set.add(variant?)?;
            }
        }
        Ok(set)
    }
    pub fn getVariantContext<'a>(
        reference: &'a mut dyn ReferenceSequenceFile,
        sample: &'a str,
        hp: &'a dyn HaplotypeProbabilities,
        representative_only: bool,
    ) -> NativeResult<ContextStream<'a>> {
        if representative_only {
            let snp = hp.getRepresentativeSnp()?;
            let vc = Self::getVariantContextFromSnp(reference, sample, hp, snp.as_deref())?;
            Ok(Box::new(std::iter::once(Ok(vc))))
        } else {
            let sites = hp
                .getHaplotype()
                .ok_or_else(|| {
                    exceptions::error("java.lang.NullPointerException", "missing haplotype")
                })?
                .borrow()
                .getSnps()
                .values();
            Ok(Box::new(sites.into_iter().map(move |s| {
                Self::getVariantContextFromSnp(reference, sample, hp, Some(&s))
            })))
        }
    }
    pub fn getVariantContextFromSnp(
        reference: &mut dyn ReferenceSequenceFile,
        sample: &str,
        hp: &dyn HaplotypeProbabilities,
        snp: Option<&NativeSnp>,
    ) -> NativeResult<VariantContext> {
        let s = snp.ok_or_else(|| {
            exceptions::error(
                "java.lang.NullPointerException",
                "Cannot invoke \"picard.fingerprint.Snp.getChrom()\" because \"snp\" is null",
            )
        })?;
        let chrom = s
            .getChrom()
            .ok_or_else(|| {
                exceptions::error("java.lang.NullPointerException", "missing chromosome")
            })?
            .to_string_lossy();
        let pos = i64::from(s.getPos());
        let record = reference
            .getSubsequenceAt(&chrom, pos, pos)?
            .ok_or_else(|| {
                exceptions::error("java.lang.NullPointerException", "missing sequence")
            })?;
        let base = record
            .getBases()
            .first()
            .ok_or_else(|| {
                exceptions::error(
                    "java.lang.ArrayIndexOutOfBoundsException",
                    "Index 0 out of bounds for length 0",
                )
            })?
            .to_ascii_uppercase();
        let a = s.getAllele1();
        let b = s.getAllele2();
        if base != a && base != b {
            return Err(exceptions::error(
                "picard.PicardException",
                "Don't know how to deal with missing reference allele in fingerprinting map",
            )
            .into());
        }
        let swap = b == base;
        let alleles = [
            Allele::createByte(if swap { b } else { a }, true)?,
            Allele::createByte(if swap { a } else { b }, false)?,
        ];
        let depth = if swap {
            [hp.getObsAllele2(), hp.getObsAllele1()]
        } else {
            [hp.getObsAllele1(), hp.getObsAllele2()]
        };
        let mut gl = *hp.getLogLikelihoods()?.borrow();
        if swap {
            gl.reverse();
        }
        let gt = GenotypeBuilder::new()
            .DP(hp.getTotalObs())
            .noAttributes()
            .PLFromLog10(&gl)
            .AD(depth)
            .name(sample)
            .make();
        let name = s.getName().map(|n| n.to_string_lossy());
        let mut builder = VariantContextBuilder::new();
        let result = builder
            .source(name.as_deref())
            .chr(chrom.as_str())
            .start(pos)
            .stop(pos)
            .alleles(alleles)
            .log10PError(VariantContext::NO_LOG10_PERROR)
            .genotypeList([gt])
            .unfiltered()
            .make();
        match result {
            Ok(vc) => Ok(vc),
            Err(e)
                if exceptions::is_subclass(e.className(), "java.lang.IllegalArgumentException") =>
            {
                Err(exceptions::error(
                    "java.lang.IllegalArgumentException",
                    format!("Trouble creating variant at {chrom}-{pos}"),
                )
                .into())
            }
            Err(e) => Err(e.into()),
        }
    }
}
