//! Port of picard/fingerprint/HaplotypeProbabilitiesFromGenotypeLikelihoods.java.
#![allow(non_snake_case)]
use super::{
    haplotype_probabilities::{HaplotypeProbabilities, NUM_GENOTYPES, SharedBlock, SharedTriple},
    haplotype_probabilities_using_log_likelihoods::{
        HaplotypeProbabilitiesUsingLogLikelihoods as Logs, LogModel,
    },
    snp::NativeSnp,
};
use crate::helpers::exceptions::{illegal_argument, null};
use crate::picard::util::math_util;
use ruhtsjdk::htsjdk::variant::variantcontext::Allele;
use rupicard_jdk::java::lang::throwable::JResult;
use std::{ops::Deref, rc::Rc};

/// A Java caller can pass either a new array or a live array returned by a getter.
pub enum LogInput<'a> {
    Values(&'a [f64]),
    Shared(&'a SharedTriple),
}
pub struct HaplotypeProbabilitiesFromGenotypeLikelihoods {
    inner: Logs,
}
impl HaplotypeProbabilitiesFromGenotypeLikelihoods {
    pub fn new(block: Option<SharedBlock>) -> Self {
        Self {
            inner: Logs::new(block),
        }
    }
    pub fn copy_of(other: Option<&Self>) -> JResult<Self> {
        Ok(Self {
            inner: Logs::copy_of(other.map(|o| &o.inner))?,
        })
    }
    pub fn addToLogLikelihoods(
        &self,
        snp: Option<&NativeSnp>,
        alleles: Option<&[Option<&Allele>]>,
        log_genotype_likelihoods: Option<LogInput<'_>>,
    ) -> JResult<()> {
        self.assertSnpPartOfHaplotype(snp)?;
        let log = log_genotype_likelihoods.ok_or_else(|| {
            null(r#"Cannot read the array length because "logGenotypeLikelihoods" is null"#)
        })?;
        let values = match &log {
            LogInput::Values(v) => <[f64; NUM_GENOTYPES]>::try_from(*v).map_err(|_| {
                illegal_argument(format!(
                    "LogGenotypueLikelihoods must be length 3, found {}",
                    v.len()
                ))
            })?,
            LogInput::Shared(v) => *v.borrow(),
        };
        let alleles = alleles.ok_or_else(|| {
            null(r#"Cannot invoke "java.util.List.size()" because "alleles" is null"#)
        })?;
        if alleles.len() != 2 {
            return Err(illegal_argument(format!(
                "alleles must be length 2, found {}",
                alleles.len()
            )));
        }
        let mut bases = [0u8; 2];
        for (out, allele) in bases.iter_mut().zip(alleles) {
            let a=allele.ok_or_else(||null(r#"Cannot invoke "htsjdk.variant.variantcontext.Allele.getBases()" because "a" is null"#))?;
            let [b] = a.getBases() else {
                return Err(illegal_argument(format!(
                    "allele is supposed to be a SNP, found {}",
                    a.getBaseString()
                )));
            };
            *out = *b;
        }
        let snp = snp.expect("contains rejects null");
        let live = self.inner.getLogLikelihoods();
        if [snp.getAllele1(), snp.getAllele2()] == bases {
            let sum = math_util::sum_arrays(live.borrow().as_slice(), values.as_slice())?;
            return self.inner.setLogLikelihoods(Some(&sum));
        }
        if [snp.getAllele2(), snp.getAllele1()] == bases {
            let same = matches!(log,LogInput::Shared(v)if Rc::ptr_eq(v,&live));
            let current = {
                let mut target = live.borrow_mut();
                target[0] += values[2];
                target[1] += values[1];
                // If both arrays alias, the final statement sees the updated element 0.
                let first = if same { target[0] } else { values[0] };
                target[2] += first;
                *target
            };
            return self.inner.setLogLikelihoods(Some(&current));
        }
        Err(illegal_argument(
            "We really should not have reached this point in the code... cannot be null.",
        ))
    }
    pub fn deepCopy(&self) -> JResult<Self> {
        Self::copy_of(Some(self))
    }
    pub fn merge(&self, other: Option<&dyn HaplotypeProbabilities>) -> JResult<&Self> {
        self.inner.merge_as(self.model_class(), other)?;
        Ok(self)
    }
}
impl Deref for HaplotypeProbabilitiesFromGenotypeLikelihoods {
    type Target = Logs;
    fn deref(&self) -> &Logs {
        &self.inner
    }
}
impl LogModel for HaplotypeProbabilitiesFromGenotypeLikelihoods {
    fn log_state(&self) -> &Logs {
        &self.inner
    }
    fn copy_box(&self) -> JResult<Box<dyn HaplotypeProbabilities>> {
        Ok(Box::new(self.deepCopy()?))
    }
}
