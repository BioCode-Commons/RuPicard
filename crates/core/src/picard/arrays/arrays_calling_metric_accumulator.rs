//! Port of `picard/arrays/ArraysCallingMetricAccumulator.java` (owner: T32B).

use crate::helpers::{hts_vcf::unmapped, hts_vcf2::Progress};
use ruhtsjdk::htsjdk::variant::variantcontext::{VariantAttribute, VariantContext};
use rupicard_boundary::{
    channel::{Channel, Fault, Transport},
    value::Value,
};
use rupicard_spi::runtime;
use std::collections::{BTreeMap, BTreeSet};

pub(super) const SUMMARY: &str = concat!(
    "NUM_ASSAYS\tNUM_NON_FILTERED_ASSAYS\tNUM_FILTERED_ASSAYS\tNUM_ZEROED_OUT_ASSAYS\t",
    "NUM_SNPS\tNUM_INDELS\tNUM_CALLS\tNUM_AUTOCALL_CALLS\tNUM_NO_CALLS\tNUM_IN_DB_SNP\t",
    "NOVEL_SNPS\tPCT_DBSNP\tCALL_RATE\tAUTOCALL_CALL_RATE\tNUM_SINGLETONS"
);

#[derive(Default)]
pub(super) struct Counts {
    assays: i64,
    passing: i64,
    zero: i64,
    snps: i64,
    indels: i64,
    calls: i64,
    autocalls: i64,
    known: i64,
    singletons: i64,
    het: i64,
    hom_var: i64,
}

impl Counts {
    fn add(&mut self, d: &Self) {
        self.assays += d.assays;
        self.passing += d.passing;
        self.zero += d.zero;
        self.snps += d.snps;
        self.indels += d.indels;
        self.calls += d.calls;
        self.autocalls += d.autocalls;
        self.known += d.known;
        self.singletons += d.singletons;
    }

    fn autocall_rate(&self) -> f32 {
        self.autocalls as f32 / self.passing as f32
    }
    pub(super) fn autocall_pf(&self) -> Value {
        Value::Bool(f64::from(self.autocall_rate()) > 0.98)
    }
    pub(super) fn het_pct(&self) -> Value {
        Value::double(self.het as f64 / self.calls as f64)
    }
    pub(super) fn het_ratio(&self) -> Value {
        Value::double(self.het as f64 / self.hom_var as f64)
    }

    pub(super) fn fields(&self) -> Vec<Value> {
        use Value::Long;
        vec![
            Long(self.assays),
            Long(self.passing),
            Long(self.assays - self.passing),
            Long(self.zero),
            Long(self.snps),
            Long(self.indels),
            Long(self.calls),
            Long(self.autocalls),
            Long(self.passing - self.calls),
            Long(self.known),
            Long(self.snps - self.known),
            Value::float(self.known as f32 / self.snps as f32),
            Value::float(self.calls as f32 / self.passing as f32),
            Value::float(self.autocall_rate()),
            Long(self.singletons),
        ]
    }
}

pub(super) type Sites = BTreeMap<String, BTreeSet<i32>>;

pub(super) struct Accumulator {
    pub(super) samples: BTreeMap<String, Counts>,
    progress: Progress,
    sites: Sites,
}

impl Accumulator {
    pub(super) fn new<T: Transport>(
        ch: &mut Channel<T>,
        names: &[String],
        sites: Sites,
    ) -> Result<Self, Fault> {
        Ok(Self {
            samples: names
                .iter()
                .map(|n| (n.clone(), Counts::default()))
                .collect(),
            progress: Progress::new(
                ch,
                "picard.arrays.ArraysCallingMetricAccumulator",
                10000,
                "Processed",
            )?,
            sites,
        })
    }
    pub(super) fn accumulate<T: Transport>(
        &mut self,
        ch: &mut Channel<T>,
        vc: &VariantContext,
    ) -> Result<(), Fault> {
        self.progress
            .advance(ch, 1, vc.getContig(), vc.getStart())?;
        let gs = vc.getGenotypes().getGenotypes().map_err(unmapped)?;
        // CallingMetricAccumulator.getSingletonSample counts chromosomes
        // (a single homozygous variant already contributes two).
        let single = gs
            .iter()
            .filter(|g| g.isHet() || g.isHomVar())
            .take(2)
            .map(|g| if g.isHet() { 1 } else { 2 })
            .sum::<i32>()
            == 1;
        let filters = vc.getCommonInfo().getFilters();
        for g in gs {
            let name = g
                .getSampleName()
                .ok_or_else(|| unmapped("unnamed genotype"))?;
            let d = self
                .samples
                .get_mut(name)
                .ok_or_else(|| unmapped("unknown genotype sample"))?;
            d.assays += 1;
            if !filters.is_empty() && !filters.contains("DUPE") {
                d.zero += i64::from(filters.contains("ZEROED_OUT_ASSAY"));
                continue;
            }
            d.passing += 1;
            if g.isCalled() {
                d.calls += 1;
                let gt = match g.getExtendedAttribute("GTA") {
                    Some(VariantAttribute::String(s)) => s,
                    _ => g.getGenotypeString(),
                };
                d.autocalls += i64::from(gt != "./.");
            }
            if vc.isSNP() {
                d.snps += 1;
                d.known += i64::from(
                    self.sites
                        .get(vc.getContig())
                        .is_some_and(|s| s.contains(&vc.getStart())),
                );
            } else if vc.isIndel() {
                d.indels += 1;
            }
            if g.isHet() {
                d.het += 1;
                d.singletons += i64::from(single);
            } else if g.isHomVar() {
                d.hom_var += 1;
            }
        }
        Ok(())
    }

    pub(super) fn collapse<T: Transport>(
        &self,
        ch: &mut Channel<T>,
        names: &[String],
    ) -> Result<(Counts, Vec<String>), Fault> {
        let mut summary = Counts::default();
        let order = runtime::default_groups(ch, names)?;
        for name in &order {
            summary.add(
                self.samples
                    .get(name)
                    .ok_or_else(|| unmapped("unknown sample group"))?,
            );
        }
        Ok((summary, order))
    }
}
