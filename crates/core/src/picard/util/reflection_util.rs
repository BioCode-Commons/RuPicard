//! Port of `picard/util/ReflectionUtil.java` (owner: U-BASE).
// Copyright (c) 2015 The Broad Institute. See licenses/picard-LICENSE.txt.
#![allow(non_snake_case)]

use crate::picard::{
    fingerprint::{
        clustered_crosscheck_metric::ClusteredCrosscheckMetric, crosscheck_metric::CrosscheckMetric,
    },
    metrics::multilevel_metrics::MetricBean,
};
use rupicard_jdk::java::lang::throwable::{JResult, JavaException};
use std::any::{Any, TypeId};

/// Each implementation exposes its own public fields in declaration order,
/// followed by public interface constants. Superclass fields are visited via
/// the two parent projections. A shadowed field therefore has a distinct slot.
pub trait PublicFields: Any {
    fn binary_name(&self) -> &'static str;
    fn public_fields(&self) -> &'static [PublicField];
    fn parent(&self) -> Option<&dyn PublicFields> {
        None
    }
    fn parent_mut(&mut self) -> Option<&mut dyn PublicFields> {
        None
    }
}

pub struct PublicField {
    pub owner: &'static str,
    pub name: &'static str,
    pub java_type: &'static str,
    pub access: FieldAccess,
}

/// Instance callbacks receive two values of the declaring Rust type. Static
/// fields have just one storage location and ignore the destination. Final
/// fields report the class of the value that was read, with primitives boxed.
/// An inaccessible declaring class prevents the read itself.
pub enum FieldAccess {
    Instance(fn(&dyn Any, &mut dyn Any)),
    Static(fn()),
    Final(fn(&dyn Any) -> Option<&'static str>),
    StaticFinal(fn() -> Option<&'static str>),
    Inaccessible { modifiers: &'static str },
}

pub struct ReflectionUtil;

impl ReflectionUtil {
    /// Copies the source runtime class's public fields. Assignment is shallow
    /// and earlier writes remain visible if a later field raises an exception.
    pub fn copyFromBaseClass(
        base: Option<&dyn PublicFields>,
        derived: Option<&mut dyn PublicFields>,
    ) -> JResult<()> {
        let source = base.ok_or_else(|| {
            failure(
                "java.lang.NullPointerException",
                r#"Cannot invoke "Object.getClass()" because "base" is null"#,
            )
        })?;
        copy_fields(source, Target::Object(derived))
    }

    /// The aliasing call in which source and destination are the same object.
    /// Ordinary assignments leave that object unchanged. Access checks and
    /// static writes still take place in the same order.
    pub fn copy_in_place(base: &dyn PublicFields) -> JResult<()> {
        copy_fields(base, Target::Same)
    }
}

enum Target<'a> {
    Object(Option<&'a mut dyn PublicFields>),
    Same,
}

fn failure(class: &'static str, message: impl Into<String>) -> JavaException {
    JavaException {
        class,
        message: Some(message.into().into()),
    }
}
fn declaring_part(object: &mut dyn PublicFields, owner: TypeId) -> Option<&mut dyn PublicFields> {
    if (*object).type_id() == owner {
        Some(object)
    } else {
        declaring_part(object.parent_mut()?, owner)
    }
}
impl PublicField {
    fn denied(&self, reason: String) -> JavaException {
        failure(
            "java.lang.RuntimeException",
            format!("{reason}when trying to access{}", self.name),
        )
    }
    fn assignment(&self, value: &str) -> String {
        let modifiers = match self.access {
            FieldAccess::Final(_) => "final ",
            FieldAccess::StaticFinal(_) => "static final ",
            _ => "",
        };
        format!(
            "Can not set {modifiers}{} field {}.{} to {value}",
            self.java_type, self.owner, self.name
        )
    }
    fn read_only(&self, value: Option<&'static str>) -> JavaException {
        self.denied(self.assignment(value.unwrap_or("null value")))
    }

    fn copy(&self, source: &dyn PublicFields, target: &mut Target<'_>) -> JResult<()> {
        use FieldAccess::*;
        match self.access {
            Inaccessible { modifiers } => {
                let class = self.owner;
                let message = format!(
                    "class picard.util.ReflectionUtil cannot access a member of class {class} with modifiers \"{modifiers}\""
                );
                Err(self.denied(message))
            }
            Static(reassign) => {
                reassign();
                Ok(())
            }
            StaticFinal(value) => Err(self.read_only(value())),
            Instance(_) | Final(_) => {
                // A final field's value is read before checking the destination.
                let value = if let Final(read) = self.access {
                    Some(read(source))
                } else {
                    None
                };
                let part = match target {
                    Target::Same => None,
                    Target::Object(None) => {
                        return Err(failure(
                            "java.lang.NullPointerException",
                            r#"Cannot invoke "Object.getClass()" because "<parameter2>" is null"#,
                        ));
                    }
                    Target::Object(Some(destination)) => {
                        let class = destination.binary_name();
                        let part =
                            declaring_part(*destination, source.type_id()).ok_or_else(|| {
                                failure(
                                    "java.lang.IllegalArgumentException",
                                    self.assignment(class),
                                )
                            })?;
                        Some(part)
                    }
                };
                if let Some(value) = value {
                    return Err(self.read_only(value));
                }
                if let (Instance(assign), Some(part)) = (&self.access, part) {
                    assign(source, part);
                }
                Ok(())
            }
        }
    }
}
fn copy_fields(base: &dyn PublicFields, mut target: Target<'_>) -> JResult<()> {
    let mut layer = Some(base);
    while let Some(source) = layer {
        for field in source.public_fields() {
            field.copy(source, &mut target)?;
        }
        layer = source.parent();
    }
    Ok(())
}

macro_rules! metric_fields {
    ($owner:ty; $($name:ident => $kind:literal),+ $(,)?) => {
        fn binary_name(&self)->&'static str{<$owner>::CLASS}
        fn public_fields(&self)->&'static [PublicField]{
            &[$(PublicField{
                 owner:<$owner>::CLASS,name:stringify!($name),java_type:$kind,
                 access:FieldAccess::Instance(|from,to|{
                      let source=from.downcast_ref::<$owner>().expect("field owner");
                      let target=to.downcast_mut::<$owner>().expect("field owner");
                      target.$name.clone_from(&source.$name);
                 })
            }),+]
        }
    }
}
impl PublicFields for CrosscheckMetric {
    metric_fields!(CrosscheckMetric;
        LEFT_GROUP_VALUE=>"java.lang.String",
        RIGHT_GROUP_VALUE=>"java.lang.String",
        RESULT=>"picard.fingerprint.CrosscheckMetric$FingerprintResult",
        DATA_TYPE=>"picard.fingerprint.CrosscheckMetric$DataType",
        LOD_SCORE=>"java.lang.Double",
        LOD_SCORE_TUMOR_NORMAL=>"java.lang.Double",
        LOD_SCORE_NORMAL_TUMOR=>"java.lang.Double",
        LEFT_RUN_BARCODE=>"java.lang.String",
        LEFT_LANE=>"java.lang.Integer",
        LEFT_MOLECULAR_BARCODE_SEQUENCE=>"java.lang.String",
        LEFT_LIBRARY=>"java.lang.String",
        LEFT_SAMPLE=>"java.lang.String",
        LEFT_FILE=>"java.lang.String",
        RIGHT_RUN_BARCODE=>"java.lang.String",
        RIGHT_LANE=>"java.lang.Integer",
        RIGHT_MOLECULAR_BARCODE_SEQUENCE=>"java.lang.String",
        RIGHT_LIBRARY=>"java.lang.String",
        RIGHT_SAMPLE=>"java.lang.String",
        RIGHT_FILE=>"java.lang.String",
    );
}
impl PublicFields for ClusteredCrosscheckMetric {
    metric_fields!(ClusteredCrosscheckMetric;
        CLUSTER=>"java.lang.Integer",
        CLUSTER_SIZE=>"java.lang.Integer",
    );
    fn parent(&self) -> Option<&dyn PublicFields> {
        Some(&self.base)
    }
    fn parent_mut(&mut self) -> Option<&mut dyn PublicFields> {
        Some(&mut self.base)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use rupicard_jdk::java::lang::j_str::JStr;
    use std::{
        rc::Rc,
        sync::atomic::{AtomicI32, Ordering},
    };

    #[test]
    fn public_order_matches_the_metric_schemas() {
        let base = CrosscheckMetric::new();
        let child = ClusteredCrosscheckMetric::new();
        let names =
            |x: &dyn PublicFields| x.public_fields().iter().map(|f| f.name).collect::<Vec<_>>();
        assert_eq!(names(&base), CrosscheckMetric::FIELD_NAMES);
        let mut inherited = names(&child);
        inherited.extend(names(child.parent().unwrap()));
        assert_eq!(inherited, ClusteredCrosscheckMetric::FIELD_NAMES);
    }
    #[test]
    fn base_retains_cluster_fields_and_copies_shared_boxes() {
        let tag = Rc::new(JStr::from_units(vec![0xd800, 0x61]));
        let n = Rc::new(117);
        let mut source = CrosscheckMetric {
            LEFT_GROUP_VALUE: Some(tag.clone()),
            RIGHT_GROUP_VALUE: Some(tag.clone()),
            LOD_SCORE: Some(Rc::new(f64::from_bits(0x7ff8000000000007))),
            ..Default::default()
        };
        let mut target = ClusteredCrosscheckMetric {
            CLUSTER: Some(n.clone()),
            base: CrosscheckMetric {
                LEFT_LANE: Some(n.clone()),
                ..Default::default()
            },
            ..Default::default()
        };
        ReflectionUtil::copyFromBaseClass(Some(&source), Some(&mut target)).unwrap();
        source.LEFT_GROUP_VALUE = None;
        assert!(target.LEFT_LANE.is_none());
        assert!(Rc::ptr_eq(target.CLUSTER.as_ref().unwrap(), &n));
        assert!(Rc::ptr_eq(target.LEFT_GROUP_VALUE.as_ref().unwrap(), &tag));
        assert!(Rc::ptr_eq(target.RIGHT_GROUP_VALUE.as_ref().unwrap(), &tag));
        assert!(Rc::ptr_eq(
            target.LOD_SCORE.as_ref().unwrap(),
            source.LOD_SCORE.as_ref().unwrap()
        ));
    }
    #[test]
    fn runtime_class_and_invalid_targets_are_checked_per_field() {
        let n = Rc::new(900);
        let source = ClusteredCrosscheckMetric {
            CLUSTER: Some(n.clone()),
            ..Default::default()
        };
        let mut dst = ClusteredCrosscheckMetric::new();
        ReflectionUtil::copyFromBaseClass(Some(&source), Some(&mut dst)).unwrap();
        assert!(Rc::ptr_eq(dst.CLUSTER.as_ref().unwrap(), &n));
        let original = ClusteredCrosscheckMetric::from_metric(Some(&source)).unwrap();
        assert!(Rc::ptr_eq(
            dst.CLUSTER.as_ref().unwrap(),
            original.CLUSTER.as_ref().unwrap()
        ));
        let mut base = CrosscheckMetric {
            LEFT_LANE: Some(n.clone()),
            ..Default::default()
        };
        let err = ReflectionUtil::copyFromBaseClass(Some(&source), Some(&mut base)).unwrap_err();
        assert_eq!(err.class, "java.lang.IllegalArgumentException");
        assert_eq!(err.message,Some("Can not set java.lang.Integer field picard.fingerprint.ClusteredCrosscheckMetric.CLUSTER to picard.fingerprint.CrosscheckMetric".into()));
        assert!(Rc::ptr_eq(base.LEFT_LANE.as_ref().unwrap(), &n));
        assert_eq!(
            ReflectionUtil::copyFromBaseClass(Some(&source), None)
                .unwrap_err()
                .class,
            "java.lang.NullPointerException"
        );
        assert_eq!(
            ReflectionUtil::copyFromBaseClass(None, None)
                .unwrap_err()
                .message,
            Some(r#"Cannot invoke "Object.getClass()" because "base" is null"#.into())
        );
    }

    static VISITS: AtomicI32 = AtomicI32::new(0);
    struct Sample(i32);
    impl PublicFields for Sample {
        fn binary_name(&self) -> &'static str {
            "Sample"
        }
        fn public_fields(&self) -> &'static [PublicField] {
            &[
                PublicField {
                    owner: "Sample",
                    name: "shared",
                    java_type: "int",
                    access: FieldAccess::Static(|| {
                        VISITS.fetch_add(1, Ordering::Relaxed);
                    }),
                },
                PublicField {
                    owner: "Sample",
                    name: "n",
                    java_type: "int",
                    access: FieldAccess::Instance(|src, dst| {
                        dst.downcast_mut::<Sample>().unwrap().0 =
                            src.downcast_ref::<Sample>().unwrap().0;
                    }),
                },
                PublicField {
                    owner: "Sample",
                    name: "fixed",
                    java_type: "int",
                    access: FieldAccess::Final(|_| Some("java.lang.Integer")),
                },
            ]
        }
    }
    #[test]
    fn static_and_partial_updates_precede_final_field_errors() {
        VISITS.store(0, Ordering::Relaxed);
        let mut dst = Sample(99);
        let err = ReflectionUtil::copyFromBaseClass(Some(&Sample(5)), Some(&mut dst)).unwrap_err();
        assert_eq!(dst.0, 5);
        assert_eq!(err.class, "java.lang.RuntimeException");
        assert_eq!(err.message,Some("Can not set final int field Sample.fixed to java.lang.Integerwhen trying to accessfixed".into()));
        assert_eq!(
            ReflectionUtil::copy_in_place(&dst).unwrap_err().message,
            err.message
        );
        assert_eq!(VISITS.load(Ordering::Relaxed), 2);
    }
}
