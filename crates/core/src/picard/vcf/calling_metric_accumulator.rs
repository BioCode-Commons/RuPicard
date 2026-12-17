//! Port of `picard/vcf/CallingMetricAccumulator.java` (owner: T27).

use crate::helpers::hts_vcf3::Progress;
use crate::helpers::{
    hts_records::exception,
    hts_vcf::{read_error, unmapped},
};
use crate::picard::picard_exception::picard_exception_from;
use ruhtsjdk::htsjdk::{
    samtools::{SAMSequenceDictionary, util::SequenceUtil},
    variant::{
        variantcontext::{VariantContext, VariantContextUtils},
        vcf::{VCFFileReader, VCFReader},
    },
};
use rupicard_boundary::{
    channel::{Channel, Fault, Transport},
    wire::JavaString,
};
use std::collections::BTreeMap;

// Same membership queries as DbSnpBitSetUtil. Keep intervals rather than
// allocating a dense mask for chromosomes with very few sites.
#[derive(Default)]
pub(super) struct Sites(BTreeMap<String, [Vec<(i32, i32)>; 2]>);
impl Sites {
    pub fn load<T: Transport>(
        ch: &mut Channel<T>,
        file: &JavaString,
        raw: &JavaString,
        dict: Option<&SAMSequenceDictionary>,
    ) -> Result<Self, Fault> {
        let mut progress = Progress::new(
            ch,
            super::collect_variant_calling_metrics::CLASS,
            100_000,
            "Read",
            "variants",
        )?;
        let mut reader = VCFFileReader::withRequirement(file.to_string_lossy(), false)
            .map_err(|e| read_error(ch, file, e))?;
        let db = reader
            .getFileHeader()
            .getSequenceDictionary()
            .map_err(unmapped)?;
        if let Err(e) = SequenceUtil::assertSequenceDictionariesEqual(db.as_ref(), dict) {
            let cause = exception(ch, e.className(), Some(e.getMessage()));
            let Fault::Thrown(t) = cause else {
                return Err(cause);
            };
            let msg = format!(
                "Sequence dictionary for (DBSNP: {raw}) does not match sequence dictionary for (INPUT)"
            );
            return Err(picard_exception_from(ch, &JavaString::of(&msg), &t));
        }
        let mut sites = Self::default();
        let rows = reader.iterator().map_err(|e| read_error(ch, file, e))?;
        for row in rows {
            let vc = row.map_err(|e| read_error(ch, file, e))?;
            if vc.isSNP() || vc.isIndel() {
                sites.0.entry(vc.getContig().into()).or_default()[usize::from(vc.isIndel())]
                    .push((vc.getStart(), vc.getEnd()));
            }
            progress.record(ch, vc.getContig(), vc.getStart())?;
        }
        reader.close().map_err(|e| read_error(ch, file, e))?;
        for ranges in sites.0.values_mut().flatten() {
            ranges.sort_unstable();
            // Prefix maximum of the ends handles overlapping deletions.
            let mut end = 0;
            for r in ranges {
                end = end.max(r.1);
                r.1 = end;
            }
        }
        Ok(sites)
    }
    fn contains(&self, vc: &VariantContext) -> bool {
        let Some(c) = self.0.get(vc.getContig()) else {
            return false;
        };
        let ranges = &c[usize::from(vc.isIndel())];
        let x = vc.getStart();
        let n = ranges.partition_point(|r| r.0 <= x);
        n > 0 && ranges[n - 1].1 >= x
    }
}

#[derive(Default)]
pub(super) struct Counts {
    pub snps: i64,
    pub db_snps: i64,
    pub filtered_snps: i64,
    pub indels: i64,
    pub db_indels: i64,
    pub filtered_indels: i64,
    pub multi: f64,
    pub db_multi: f64,
    pub complex: f64,
    pub db_complex: f64,
    pub singletons: i64,
    pub ref_obs: i64,
    pub alt_obs: i64,
    // [novel, dbSNP]
    pub transitions: [i64; 2],
    pub transversions: [i64; 2],
    pub insertions: [i64; 2],
    pub deletions: [i64; 2],
    pub het: i64,
    pub hom_var: i64,
    pub gq0: i64,
}

impl Counts {
    fn site(&mut self, vc: &VariantContext, known: bool, transition: bool, singleton: bool) {
        if vc.isFiltered() {
            self.filtered_snps += i64::from(vc.isSNP());
            self.filtered_indels += i64::from(vc.isIndel());
            return;
        }
        self.singletons += i64::from(singleton);
        let d = usize::from(known);
        if vc.isSNP() && vc.isBiallelic() {
            self.snps += 1;
            self.db_snps += d as i64;
            if transition {
                self.transitions[d] += 1;
            } else {
                self.transversions[d] += 1;
            }
        } else if vc.isSNP() && vc.getAlternateAlleles().len() > 1 {
            self.multi += 1.;
            self.db_multi += d as f64;
        } else if vc.isComplexIndel() {
            self.complex += 1.;
            self.db_complex += d as f64;
        } else if vc.isIndel() {
            self.indels += 1;
            self.db_indels += d as i64;
            if vc.isSimpleInsertion() {
                self.insertions[d] += 1;
            } else {
                self.deletions[d] += 1;
            }
        }
    }
}

#[derive(Default)]
pub(super) struct Accumulator {
    pub summary: Counts,
    pub details: BTreeMap<String, Counts>,
}
impl Accumulator {
    pub fn add<T: Transport>(
        &mut self,
        ch: &mut Channel<T>,
        vc: &VariantContext,
        db: &Sites,
    ) -> Result<(), Fault> {
        if !vc.isVariant() {
            return Ok(());
        }
        let calls = vc.getGenotypes().getGenotypes().map_err(unmapped)?;
        if calls.iter().all(|g| g.isHomRef()) {
            return Ok(());
        }
        let mut variants = calls.iter().filter(|g| g.isHet() || g.isHomVar());
        let singleton = variants.next().is_some_and(|g| g.isHet()) && variants.next().is_none();
        let known = db.contains(vc);
        let transition = vc.isSNP()
            && vc.isBiallelic()
            && !vc.isFiltered()
            && VariantContextUtils::isTransition(vc).map_err(unmapped)?;
        self.summary.site(vc, known, transition, singleton);
        for g in calls.iter().filter(|g| !g.isHomRef()) {
            let name = g
                .getSampleName()
                .ok_or_else(|| Fault::Internal("unnamed genotype".into()))?;
            let m = self.details.entry(name.to_owned()).or_default();
            if !g.isNoCall() {
                m.site(vc, known, transition, singleton && g.isHet());
            }
            if vc.isFiltered() {
                continue;
            }
            m.gq0 += i64::from(g.getGQ() == 0);
            m.het += i64::from(g.isHet());
            m.hom_var += i64::from(g.isHomVar());
            if vc.isSNP()
                && vc.isBiallelic()
                && g.isHet()
                && let Some(ad) = g.getAD()
            {
                let [a, b, ..] = ad else {
                    return Err(exception(
                        ch,
                        "java.lang.ArrayIndexOutOfBoundsException",
                        Some(format!(
                            "Index {} out of bounds for length {}",
                            ad.len(),
                            ad.len()
                        )),
                    ));
                };
                for target in [m, &mut self.summary] {
                    target.ref_obs = target.ref_obs.wrapping_add(i64::from(*a));
                    target.alt_obs = target.alt_obs.wrapping_add(i64::from(*b));
                }
            }
        }
        Ok(())
    }
}
