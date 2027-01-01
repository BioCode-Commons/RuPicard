//! Port of `picard/fingerprint/ClusteredCrosscheckMetric.java` (owner: T07).
// Copyright (c) 2015 The Broad Institute. See licenses/picard-LICENSE.txt.
#![allow(non_snake_case)]
use super::crosscheck_metric::CrosscheckMetric;
use crate::picard::metrics::multilevel_metrics::{MetricBean, metric_fields};
use rupicard_jdk::java::lang::throwable::{JResult, JavaException};
use std::{
    ops::{Deref, DerefMut},
    rc::Rc,
};

#[derive(Clone, Debug, Default)]
pub struct ClusteredCrosscheckMetric {
    pub CLUSTER: Option<Rc<i32>>,
    pub CLUSTER_SIZE: Option<Rc<i32>>,
    pub base: CrosscheckMetric,
}

/// The first additional public instance field of a user-supplied subclass.
/// The output cannot receive a field declared only by that subclass, even
/// when an inherited field has the same name.
pub struct ExtraField<'a> {
    pub owner: &'a str,
    pub name: &'a str,
    pub java_type: &'a str,
}

/// Runtime view of the Picard classes accepted by the copy constructor.
pub trait CrosscheckSource {
    fn base(&self) -> &CrosscheckMetric;
    fn clustered(&self) -> Option<&ClusteredCrosscheckMetric> {
        None
    }
    fn first_extra_public_field(&self) -> Option<ExtraField<'_>> {
        None
    }
}
impl CrosscheckSource for CrosscheckMetric {
    fn base(&self) -> &CrosscheckMetric {
        self
    }
}
impl CrosscheckSource for ClusteredCrosscheckMetric {
    fn base(&self) -> &CrosscheckMetric {
        &self.base
    }
    fn clustered(&self) -> Option<&ClusteredCrosscheckMetric> {
        Some(self)
    }
}
impl ClusteredCrosscheckMetric {
    pub fn new() -> Self {
        Self::default()
    }
    /// Copy the source's public fields directly, including any cluster fields.
    pub fn from_metric(metric: Option<&dyn CrosscheckSource>) -> JResult<Self> {
        let metric = metric.ok_or_else(|| JavaException {
            class: "java.lang.NullPointerException",
            message: Some(r#"Cannot invoke "Object.getClass()" because "base" is null"#.into()),
        })?;
        if let Some(field) = metric.first_extra_public_field() {
            return Err(JavaException {
                class: "java.lang.IllegalArgumentException",
                message: Some(
                    format!(
                        "Can not set {} field {}.{} to {}",
                        field.java_type,
                        field.owner,
                        field.name,
                        Self::CLASS
                    )
                    .into(),
                ),
            });
        }
        let clustered = metric.clustered();
        Ok(Self {
            CLUSTER: clustered.and_then(|m| m.CLUSTER.clone()),
            CLUSTER_SIZE: clustered.and_then(|m| m.CLUSTER_SIZE.clone()),
            base: metric.base().clone(),
        })
    }
}
impl Deref for ClusteredCrosscheckMetric {
    type Target = CrosscheckMetric;
    fn deref(&self) -> &Self::Target {
        &self.base
    }
}
impl DerefMut for ClusteredCrosscheckMetric {
    fn deref_mut(&mut self) -> &mut Self::Target {
        &mut self.base
    }
}
impl MetricBean for ClusteredCrosscheckMetric {
    const CLASS: &'static str = "picard.fingerprint.ClusteredCrosscheckMetric";
    metric_fields!(
        CLUSTER,
        CLUSTER_SIZE,
        LEFT_GROUP_VALUE,
        RIGHT_GROUP_VALUE,
        RESULT,
        DATA_TYPE,
        LOD_SCORE,
        LOD_SCORE_TUMOR_NORMAL,
        LOD_SCORE_NORMAL_TUMOR,
        LEFT_RUN_BARCODE,
        LEFT_LANE,
        LEFT_MOLECULAR_BARCODE_SEQUENCE,
        LEFT_LIBRARY,
        LEFT_SAMPLE,
        LEFT_FILE,
        RIGHT_RUN_BARCODE,
        RIGHT_LANE,
        RIGHT_MOLECULAR_BARCODE_SEQUENCE,
        RIGHT_LIBRARY,
        RIGHT_SAMPLE,
        RIGHT_FILE,
    );
}

#[cfg(test)]
mod tests {
    use super::*;
    use rupicard_jdk::java::lang::j_str::JStr;

    #[test]
    fn fresh_and_null_source_are_distinct() {
        let row = ClusteredCrosscheckMetric::default();
        assert!(row.CLUSTER.is_none() && row.CLUSTER_SIZE.is_none());
        assert!(
            row.to_metric_base()
                .fields()
                .iter()
                .all(|f| matches!(f.value, ruhtsjdk::htsjdk::samtools::util::FormatValue::Null))
        );
        let e = ClusteredCrosscheckMetric::from_metric(None).unwrap_err();
        assert_eq!(e.class, "java.lang.NullPointerException");
        assert_eq!(
            e.message,
            Some(r#"Cannot invoke "Object.getClass()" because "base" is null"#.into())
        );
    }

    #[test]
    fn inherited_references_keep_identity_but_reassignment_is_independent() {
        let name = Rc::new(JStr::from_units(vec![0xd800, 0x004a]));
        let raw = Rc::new(f64::from_bits(0x7ff80000000000bb));
        let mut base = CrosscheckMetric {
            LEFT_GROUP_VALUE: Some(name.clone()),
            RIGHT_GROUP_VALUE: Some(name.clone()),
            LOD_SCORE: Some(raw.clone()),
            ..CrosscheckMetric::default()
        };
        let mut copy = ClusteredCrosscheckMetric::from_metric(Some(&base)).unwrap();
        base.LEFT_GROUP_VALUE = None;
        assert!(Rc::ptr_eq(copy.LEFT_GROUP_VALUE.as_ref().unwrap(), &name));
        assert!(Rc::ptr_eq(copy.RIGHT_GROUP_VALUE.as_ref().unwrap(), &name));
        assert!(Rc::ptr_eq(copy.LOD_SCORE.as_ref().unwrap(), &raw));
        assert_eq!(
            copy.LOD_SCORE.as_ref().unwrap().to_bits(),
            0x7ff80000000000bb
        );
        copy.LOD_SCORE = None;
        assert!(base.LOD_SCORE.is_some());
        assert!(copy.CLUSTER.is_none());
    }

    #[test]
    fn clustered_runtime_type_contributes_both_declared_fields() {
        let id = Rc::new(1024);
        let source = ClusteredCrosscheckMetric {
            CLUSTER: Some(id.clone()),
            CLUSTER_SIZE: Some(id.clone()),
            base: CrosscheckMetric {
                LEFT_LANE: Some(id.clone()),
                ..Default::default()
            },
        };
        let view: &dyn CrosscheckSource = &source;
        let copy = ClusteredCrosscheckMetric::from_metric(Some(view)).unwrap();
        for x in [&copy.CLUSTER, &copy.CLUSTER_SIZE, &copy.LEFT_LANE] {
            assert!(Rc::ptr_eq(x.as_ref().unwrap(), &id));
        }
        assert_eq!(
            &ClusteredCrosscheckMetric::FIELD_NAMES[..2],
            ["CLUSTER", "CLUSTER_SIZE"]
        );
        assert_eq!(
            &ClusteredCrosscheckMetric::FIELD_NAMES[2..],
            CrosscheckMetric::FIELD_NAMES
        );
        let read = ClusteredCrosscheckMetric::from_metric_base(&copy.to_metric_base()).unwrap();
        assert_eq!(read.CLUSTER, source.CLUSTER);
        assert_eq!(read.CLUSTER_SIZE, source.CLUSTER_SIZE);
        assert_eq!(read.LEFT_LANE, source.LEFT_LANE);
    }

    #[test]
    fn custom_public_field_is_not_assignable_even_when_it_shadows_a_parent_field() {
        struct Hidden(CrosscheckMetric);
        impl CrosscheckSource for Hidden {
            fn base(&self) -> &CrosscheckMetric {
                &self.0
            }
            fn first_extra_public_field(&self) -> Option<ExtraField<'_>> {
                Some(ExtraField {
                    owner: "Subclasses$Hidden",
                    name: "LEFT_LANE",
                    java_type: "int",
                })
            }
        }
        let e = ClusteredCrosscheckMetric::from_metric(Some(&Hidden(CrosscheckMetric::default())))
            .unwrap_err();
        assert_eq!(e.class, "java.lang.IllegalArgumentException");
        assert_eq!(e.message,Some("Can not set int field Subclasses$Hidden.LEFT_LANE to picard.fingerprint.ClusteredCrosscheckMetric".into()));
    }
}
