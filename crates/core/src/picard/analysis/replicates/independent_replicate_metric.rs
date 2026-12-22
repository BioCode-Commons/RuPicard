//! Port of `picard/analysis/replicates/IndependentReplicateMetric.java` (owner: T30).
// Copyright (c) 2016 The Broad Institute. See licenses/picard-LICENSE.txt.
#![allow(non_snake_case)]

use crate::picard::{
    analysis::mergeable_metric_base::{
        MergeClass, MergeField, MergeRule, MergeValue, MergeableMetricBase,
    },
    metrics::multilevel_metrics::{MetricBean, metric_fields},
};
use rupicard_jdk::java::lang::throwable::{JResult, JavaException};

// The public metric keeps Java's nullable boxes. The command's compact Counts
// is also generated here so both paths use one field order and calculation.
macro_rules! replicate_columns {
    (counts {$($name:ident => $counter:ident,)+} derived {$($rate:ident,)+})=>{
        #[derive(Clone,Debug)]
        pub struct IndependentReplicateMetric {
            $(pub $name:Option<i32>,)+
            $(pub $rate:Option<f64>,)+
        }

        impl Default for IndependentReplicateMetric {
            fn default()->Self{
                Self{$($name:Some(0),)+ $($rate:Some(0.0),)+}
            }
        }

        impl MetricBean for IndependentReplicateMetric {
            const CLASS:&'static str="picard.analysis.replicates.IndependentReplicateMetric";
            metric_fields!($($name,)+ $($rate,)+);
        }

        static METRIC:MergeClass=MergeClass{
            binary_name:IndependentReplicateMetric::CLASS,
            fields:&[
                $(MergeField::new(stringify!($name),"java.lang.Integer",MergeRule::Add),)+
                $(MergeField::new(stringify!($rate),"java.lang.Double",MergeRule::Derived),)+
            ],
            parent:None,
        };

        impl IndependentReplicateMetric{
            pub fn new()->Self{Self::default()}
            fn field_value(&self,field:&str)->MergeValue{
                match field {
                    $(stringify!($name)=>self.$name.map_or(MergeValue::Null,MergeValue::Int),)+
                    $(stringify!($rate)=>self.$rate.map_or(MergeValue::Null,MergeValue::Double),)+
                    _=>unreachable!("unknown IndependentReplicateMetric field"),
                }
            }
            fn assign_field(&mut self,field:&str,value:MergeValue){
                match (field,value){
                    $((stringify!($name),MergeValue::Int(n))=>self.$name=Some(n),)+
                    $((stringify!($name),MergeValue::Null)=>self.$name=None,)+
                    $((stringify!($rate),MergeValue::Double(n))=>self.$rate=Some(n),)+
                    $((stringify!($rate),MergeValue::Null)=>self.$rate=None,)+
                    _=>unreachable!("wrong IndependentReplicateMetric field type"),
                }
            }
        }

        #[derive(Default)]
        pub(super) struct Counts{
            $(pub $counter:i32,)+
        }
        impl Counts{
            pub fn merge(&mut self,other:&Self){
                $(self.$counter=self.$counter.wrapping_add(other.$counter);)+
            }
            pub(super) fn metric(&self)->IndependentReplicateMetric{
                let mut metric=IndependentReplicateMetric{
                    $($name:Some(self.$counter),)+
                    ..Default::default()
                };
                metric.calculateDerivedFields().expect("all command counters are present");
                metric

            }
        }
    }
}

replicate_columns! {
    counts {
        nSites => sites,
        nThreeAllelesSites => third,
        nTotalReads => reads,
        nDuplicateSets => sets,
        nExactlyTriple => triples,
        nExactlyDouble => doubles,
        nReadsInBigSets => big,
        nDifferentAllelesBiDups => diff2,
        nReferenceAllelesBiDups => reference2,
        nAlternateAllelesBiDups => alternate2,
        nDifferentAllelesTriDups => diff3,
        nMismatchingAllelesBiDups => mismatch2,
        nReferenceAllelesTriDups => reference3,
        nAlternateAllelesTriDups => alternate3,
        nMismatchingAllelesTriDups => mismatch3,
        nReferenceReads => reference,
        nAlternateReads => alternate,
        nMismatchingUMIsInDiffBiDups => umi_diff_diff,
        nMatchingUMIsInDiffBiDups => umi_same_diff,
        nMismatchingUMIsInSameBiDups => umi_diff_same,
        nMatchingUMIsInSameBiDups => umi_same_same,
        nMismatchingUMIsInCoOrientedBiDups => co,
        nMismatchingUMIsInContraOrientedBiDups => contra,
        nBadBarcodes => bad,
        nGoodBarcodes => good,
    }
    derived {
        biSiteHeterogeneityRate,
        triSiteHeterogeneityRate,
        biSiteHomogeneityRate,
        triSiteHomogeneityRate,
        independentReplicationRateFromBiDups,
        independentReplicationRateFromTriDups,
        pSameUmiInIndependentBiDup,
        pSameAlleleWhenMismatchingUmi,
        independentReplicationRateFromUmi,
        replicationRateFromReplicateSets,
    }
}

impl MergeableMetricBase for IndependentReplicateMetric {
    fn merge_class(&self) -> &'static MergeClass {
        &METRIC
    }
    fn read_merge_field(&self, _: &MergeClass, field: &MergeField) -> MergeValue {
        self.field_value(field.name)
    }
    fn write_merge_field(&mut self, _: &MergeClass, field: &MergeField, value: MergeValue) {
        self.assign_field(field.name, value);
    }

    fn calculateDerivedFields(&mut self) -> JResult<()> {
        // Unbox at each first use in Java evaluation order. A null later in
        // the computation must leave all earlier assignments visible.
        macro_rules! count {
            ($name:ident) => {
                self.$name.ok_or_else(|| JavaException {
                    class: "java.lang.NullPointerException",
                    message: Some(
                        concat!(
                            "Cannot invoke \"java.lang.Integer.intValue()\" because \"this.",
                            stringify!($name),
                            "\" is null"
                        )
                        .into(),
                    ),
                })?
            };
        }

        let different = count!(nDifferentAllelesBiDups);
        let total = different
            .wrapping_add(count!(nAlternateAllelesBiDups))
            .wrapping_add(count!(nReferenceAllelesBiDups));
        let bi = f64::from(different) / f64::from(total);
        self.biSiteHeterogeneityRate = Some(bi);
        self.biSiteHomogeneityRate = Some(1.0 - bi);
        self.independentReplicationRateFromBiDups = Some(2.0 * bi);

        let different = count!(nDifferentAllelesTriDups);
        let total = different
            .wrapping_add(count!(nAlternateAllelesTriDups))
            .wrapping_add(count!(nReferenceAllelesTriDups));
        let tri = f64::from(different) / f64::from(total);
        self.triSiteHeterogeneityRate = Some(tri);
        let homogeneous = 1.0 - tri;
        self.triSiteHomogeneityRate = Some(homogeneous);
        self.independentReplicationRateFromTriDups = Some(2.0 * (1.0 - homogeneous.sqrt()));

        let matching = count!(nMatchingUMIsInDiffBiDups);
        let diff = count!(nMismatchingUMIsInDiffBiDups);
        self.pSameUmiInIndependentBiDup =
            Some(f64::from(matching) / f64::from(diff.wrapping_add(matching)));
        let same = count!(nMismatchingUMIsInSameBiDups);
        self.pSameAlleleWhenMismatchingUmi =
            Some(f64::from(same) / f64::from(same.wrapping_add(diff)));
        let doubles = count!(nExactlyDouble);
        self.independentReplicationRateFromUmi =
            Some(f64::from(diff.wrapping_add(same)) / f64::from(doubles));

        // The original subtracts nExactlyDouble twice. All integer arithmetic
        // takes place before widening to double, including overflow.
        let big_sets = count!(nDuplicateSets)
            .wrapping_sub(doubles)
            .wrapping_sub(doubles);
        let numerator = doubles
            .wrapping_add(count!(nExactlyTriple).wrapping_mul(2))
            .wrapping_add(count!(nReadsInBigSets))
            .wrapping_sub(big_sets);
        self.replicationRateFromReplicateSets =
            Some(f64::from(numerator) / f64::from(count!(nTotalReads)));
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::picard::analysis::mergeable_metric_base::MergeSource;

    #[test]
    fn fields_and_defaults_are_boxed_and_ordered() {
        let mut metric = IndependentReplicateMetric::new();
        let fields = metric.getAllFields();
        assert_eq!(fields.len(), 35);
        for (i, (class, field)) in fields.iter().enumerate() {
            assert_eq!(class.binary_name, IndependentReplicateMetric::CLASS);
            assert_eq!(field.name, IndependentReplicateMetric::FIELD_NAMES[i]);
            let value = metric.read_merge_field(class, field);
            if i < 25 {
                assert_eq!(
                    (field.ty, field.rule, value),
                    ("java.lang.Integer", MergeRule::Add, MergeValue::Int(0))
                );
            } else {
                assert_eq!(
                    (field.ty, field.rule, value),
                    (
                        "java.lang.Double",
                        MergeRule::Derived,
                        MergeValue::Double(0.0)
                    )
                );
            }
        }
        metric.calculateDerivedFields().unwrap();
        for (class, field) in &fields[25..] {
            assert!(
                matches!(metric.read_merge_field(class,field),MergeValue::Double(value) if value.is_nan())
            );
        }
    }

    #[test]
    fn only_the_collection_merge_recalculates() {
        let mut x = IndependentReplicateMetric {
            nSites: Some(i32::MAX),
            nDifferentAllelesBiDups: Some(1),
            nAlternateAllelesBiDups: Some(1),
            biSiteHeterogeneityRate: Some(-1.0),
            ..Default::default()
        };
        let other = IndependentReplicateMetric {
            nSites: Some(1),
            biSiteHeterogeneityRate: None,
            ..Default::default()
        };
        assert!(x.mergeIfCan(MergeSource::Other(&other)).unwrap());
        assert_eq!(x.nSites, Some(i32::MIN));
        assert_eq!(x.biSiteHeterogeneityRate, Some(-1.0));
        x.merge_collection(Some(&[MergeSource::Current, MergeSource::Current]))
            .unwrap();
        assert_eq!(x.nSites, Some(0));
        assert_eq!(x.nDifferentAllelesBiDups, Some(4));
        assert_eq!(x.biSiteHeterogeneityRate, Some(0.5));
    }

    #[test]
    fn original_double_subtraction_and_square_root() {
        let mut x = IndependentReplicateMetric {
            nExactlyDouble: Some(3),
            nExactlyTriple: Some(5),
            nReadsInBigSets: Some(7),
            nTotalReads: Some(16),
            nDuplicateSets: Some(12),
            nDifferentAllelesTriDups: Some(3),
            nReferenceAllelesTriDups: Some(1),
            ..Default::default()
        };
        x.calculateDerivedFields().unwrap();
        assert_eq!(x.replicationRateFromReplicateSets, Some(14.0 / 16.0));
        assert_eq!(x.triSiteHomogeneityRate, Some(0.25));
        assert_eq!(x.independentReplicationRateFromTriDups, Some(1.0));
    }

    #[test]
    fn widening_follows_wrapping_integer_arithmetic() {
        let mut x = IndependentReplicateMetric {
            nDifferentAllelesBiDups: Some(i32::MAX),
            nAlternateAllelesBiDups: Some(1),
            nDifferentAllelesTriDups: Some(2),
            nAlternateAllelesTriDups: Some(-1),
            nMatchingUMIsInDiffBiDups: Some(0),
            nMismatchingUMIsInDiffBiDups: Some(-5),
            nExactlyDouble: Some(1),
            nExactlyTriple: Some(i32::MAX),
            nDuplicateSets: Some(2),
            nTotalReads: Some(1),
            ..Default::default()
        };
        x.calculateDerivedFields().unwrap();
        assert_eq!(
            x.biSiteHeterogeneityRate,
            Some(f64::from(i32::MAX) / f64::from(i32::MIN))
        );
        assert!(x.independentReplicationRateFromTriDups.unwrap().is_nan());
        assert_eq!(x.pSameUmiInIndependentBiDup.unwrap().to_bits(), 1 << 63);
        assert_eq!(x.replicationRateFromReplicateSets, Some(-1.0));
    }

    #[test]
    fn null_unboxing_keeps_completed_assignments() {
        let mut x = IndependentReplicateMetric {
            nDifferentAllelesBiDups: Some(2),
            nAlternateAllelesBiDups: Some(2),
            nAlternateAllelesTriDups: None,
            nReferenceAllelesTriDups: None,
            triSiteHeterogeneityRate: Some(-1.0),
            ..Default::default()
        };
        let e = x.calculateDerivedFields().unwrap_err();
        assert_eq!(e.class, "java.lang.NullPointerException");
        assert_eq!(e.message,Some(r#"Cannot invoke "java.lang.Integer.intValue()" because "this.nAlternateAllelesTriDups" is null"#.into()));
        assert_eq!(x.biSiteHeterogeneityRate, Some(0.5));
        assert_eq!(x.independentReplicationRateFromBiDups, Some(1.0));
        assert_eq!(x.triSiteHeterogeneityRate, Some(-1.0));
        let other = IndependentReplicateMetric {
            nSites: Some(11),
            nThreeAllelesSites: None,
            ..Default::default()
        };
        assert!(x.merge(MergeSource::Other(&other)).is_err());
        assert_eq!(x.nSites, Some(11));
    }

    #[test]
    fn metric_row_readback_keeps_explicit_nulls_and_bits() {
        let x = IndependentReplicateMetric {
            nSites: None,
            nTotalReads: Some(-1),
            biSiteHeterogeneityRate: Some(-0.0),
            triSiteHomogeneityRate: Some(f64::from_bits(0x7ff80000000000ff)),
            ..Default::default()
        };
        let y = IndependentReplicateMetric::from_metric_base(&x.to_metric_base()).unwrap();
        assert_eq!(y.nSites, None);
        assert_eq!(y.nTotalReads, Some(-1));
        assert_eq!(y.biSiteHeterogeneityRate.unwrap().to_bits(), 1 << 63);
        assert_eq!(
            y.triSiteHomogeneityRate.unwrap().to_bits(),
            0x7ff80000000000ff
        );
    }
}
