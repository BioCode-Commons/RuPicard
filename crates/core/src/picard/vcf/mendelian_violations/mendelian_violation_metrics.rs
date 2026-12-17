//! Port of `picard/vcf/MendelianViolations/MendelianViolationMetrics.java` (owner: T28).

use crate::picard::pedigree::ped_file::Trio;
use rupicard_boundary::{value::Value, wire::JavaString};

pub(super) const BEAN: &str = "picard.vcf.MendelianViolations.MendelianViolationMetrics";
pub(super) const COLUMNS: &str = concat!(
    "FAMILY_ID\tMOTHER\tFATHER\tOFFSPRING\tOFFSPRING_SEX\tNUM_VARIANT_SITES",
    "\tNUM_DIPLOID_DENOVO\tNUM_HOMVAR_HOMVAR_HET\tNUM_HOMREF_HOMVAR_HOM",
    "\tNUM_HOM_HET_HOM\tNUM_HAPLOID_DENOVO\tNUM_HAPLOID_OTHER\tNUM_OTHER",
    "\tTOTAL_MENDELIAN_VIOLATIONS"
);

// Order in MendelianViolationMetrics, following NUM_VARIANT_SITES.
pub(super) enum Violation {
    DiploidDenovo,
    HomVarHomVarHet,
    HomRefHomVarHom,
    HomHetHom,
    HaploidDenovo,
    HaploidOther,
    Other,
}

#[derive(Default)]
pub(super) struct Counts {
    pub sites: i64,
    violations: [i64; 7],
}

impl Counts {
    pub fn record(&mut self, kind: Violation) {
        let count = &mut self.violations[kind as usize];
        *count = count.wrapping_add(1);
    }

    pub fn row(&self, trio: &Trio) -> Vec<Value> {
        let mut row: Vec<_> = [
            &trio.family,
            &trio.mother,
            &trio.father,
            &trio.child,
            trio.sex.name(),
        ]
        .into_iter()
        .map(|s| Value::Str(JavaString::of(s)))
        .collect();
        row.push(Value::Long(self.sites));
        row.extend(self.violations.map(Value::Long));
        row.push(Value::Long(
            self.violations.into_iter().fold(0, i64::wrapping_add),
        ));
        row
    }
}
