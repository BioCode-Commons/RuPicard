//! Port of picard/vcf/MendelianViolations/MendelianViolationMetrics.java (owner T28).
// Copyright (c) 2016 The Broad Institute. See licenses/picard-LICENSE.txt.
#![allow(non_snake_case)]

use crate::helpers::exceptions;
use crate::picard::{cmdline::command_line_program::NativeResult, pedigree::sex::Sex};
use ruhtsjdk::htsjdk::samtools::{
    metrics::{MetricBase, MetricField},
    util::FormatValue,
};

#[derive(Clone, Debug, Default)]
pub struct MendelianViolationMetrics {
    pub FAMILY_ID: Option<String>,
    pub MOTHER: Option<String>,
    pub FATHER: Option<String>,
    pub OFFSPRING: Option<String>,
    pub OFFSPRING_SEX: Option<Sex>,
    pub NUM_VARIANT_SITES: i64,
    pub NUM_DIPLOID_DENOVO: i64,
    pub NUM_HOMVAR_HOMVAR_HET: i64,
    pub NUM_HOMREF_HOMVAR_HOM: i64,
    pub NUM_HOM_HET_HOM: i64,
    pub NUM_HAPLOID_DENOVO: i64,
    pub NUM_HAPLOID_OTHER: i64,
    pub NUM_OTHER: i64,
    pub TOTAL_MENDELIAN_VIOLATIONS: i64,
}

impl MendelianViolationMetrics {
    pub const fn getExtension() -> &'static str {
        "mendelian_violation_metrics"
    }

    pub fn calculateDerivedFields(&mut self) {
        self.TOTAL_MENDELIAN_VIOLATIONS = self
            .NUM_DIPLOID_DENOVO
            .wrapping_add(self.NUM_HOMVAR_HOMVAR_HET)
            .wrapping_add(self.NUM_HOMREF_HOMVAR_HOM)
            .wrapping_add(self.NUM_HOM_HET_HOM)
            .wrapping_add(self.NUM_HAPLOID_DENOVO)
            .wrapping_add(self.NUM_HAPLOID_OTHER)
            .wrapping_add(self.NUM_OTHER);
    }

    // MergeableMetricBase copies the first non-null identity field, then
    // checks subsequent non-null values in declaration order. A calculated
    // total never contributes to a later sum.
    pub(super) fn merge(&mut self, other: &Self) -> NativeResult<()> {
        fn check(field: &str, a: &str, b: &str) -> NativeResult<()> {
            if a != b {
                return Err(exceptions::error("java.lang.IllegalStateException", format!("Field {field} is annotated as @MergeByAssertEquals, but found two different values: {a} & {b}")).into());
            }
            Ok(())
        }

        for (name, left, right) in [
            ("FAMILY_ID", &mut self.FAMILY_ID, &other.FAMILY_ID),
            ("MOTHER", &mut self.MOTHER, &other.MOTHER),
            ("FATHER", &mut self.FATHER, &other.FATHER),
            ("OFFSPRING", &mut self.OFFSPRING, &other.OFFSPRING),
        ] {
            if let Some(b) = right {
                if let Some(a) = left {
                    check(name, a, b)?;
                } else {
                    *left = Some(b.clone());
                }
            }
        }
        if let Some(b) = other.OFFSPRING_SEX {
            if let Some(a) = self.OFFSPRING_SEX {
                check("OFFSPRING_SEX", a.name(), b.name())?;
            } else {
                self.OFFSPRING_SEX = Some(b);
            }
        }
        self.NUM_VARIANT_SITES = self.NUM_VARIANT_SITES.wrapping_add(other.NUM_VARIANT_SITES);
        self.NUM_DIPLOID_DENOVO = self
            .NUM_DIPLOID_DENOVO
            .wrapping_add(other.NUM_DIPLOID_DENOVO);
        self.NUM_HOMVAR_HOMVAR_HET = self
            .NUM_HOMVAR_HOMVAR_HET
            .wrapping_add(other.NUM_HOMVAR_HOMVAR_HET);
        self.NUM_HOMREF_HOMVAR_HOM = self
            .NUM_HOMREF_HOMVAR_HOM
            .wrapping_add(other.NUM_HOMREF_HOMVAR_HOM);
        self.NUM_HOM_HET_HOM = self.NUM_HOM_HET_HOM.wrapping_add(other.NUM_HOM_HET_HOM);
        self.NUM_HAPLOID_DENOVO = self
            .NUM_HAPLOID_DENOVO
            .wrapping_add(other.NUM_HAPLOID_DENOVO);
        self.NUM_HAPLOID_OTHER = self.NUM_HAPLOID_OTHER.wrapping_add(other.NUM_HAPLOID_OTHER);
        self.NUM_OTHER = self.NUM_OTHER.wrapping_add(other.NUM_OTHER);
        Ok(())
    }

    pub fn as_metric(&self) -> MetricBase {
        let text = |s: &Option<String>| s.clone().map_or(FormatValue::Null, FormatValue::String);
        MetricBase::withFields(
            "picard.vcf.MendelianViolations.MendelianViolationMetrics",
            [
                MetricField::new("FAMILY_ID", text(&self.FAMILY_ID)),
                MetricField::new("MOTHER", text(&self.MOTHER)),
                MetricField::new("FATHER", text(&self.FATHER)),
                MetricField::new("OFFSPRING", text(&self.OFFSPRING)),
                MetricField::new(
                    "OFFSPRING_SEX",
                    self.OFFSPRING_SEX.map_or(FormatValue::Null, |s| {
                        FormatValue::Enum(s.name().to_owned())
                    }),
                ),
                MetricField::new("NUM_VARIANT_SITES", self.NUM_VARIANT_SITES),
                MetricField::new("NUM_DIPLOID_DENOVO", self.NUM_DIPLOID_DENOVO),
                MetricField::new("NUM_HOMVAR_HOMVAR_HET", self.NUM_HOMVAR_HOMVAR_HET),
                MetricField::new("NUM_HOMREF_HOMVAR_HOM", self.NUM_HOMREF_HOMVAR_HOM),
                MetricField::new("NUM_HOM_HET_HOM", self.NUM_HOM_HET_HOM),
                MetricField::new("NUM_HAPLOID_DENOVO", self.NUM_HAPLOID_DENOVO),
                MetricField::new("NUM_HAPLOID_OTHER", self.NUM_HAPLOID_OTHER),
                MetricField::new("NUM_OTHER", self.NUM_OTHER),
                MetricField::new(
                    "TOTAL_MENDELIAN_VIOLATIONS",
                    self.TOTAL_MENDELIAN_VIOLATIONS,
                ),
            ],
        )
    }
}
