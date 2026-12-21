//! Port of picard/analysis/MergeableMetricBase.java.
#![allow(non_snake_case)]

use crate::picard::sam::sam_error_metric::{
    base_error_metric::BaseErrorMetric, error_metric::ErrorMetric,
    indel_error_metric::IndelErrorMetric, overlapping_error_metric::OverlappingErrorMetric,
};
use rupicard_jdk::java::lang::{
    double,
    j_str::JStr,
    throwable::{JResult, JavaException},
};

/// Only Add and AssertEquals perform work. The other annotations still
/// matter for validation, including on fields with more than one annotation.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum MergeRule {
    Missing,
    Add,
    AssertEquals,
    AddAndAssert,
    Derived,
    Manual,
    Keep,
}
use MergeRule::*;
#[derive(Clone, Copy, Debug)]
pub struct MergeField {
    pub name: &'static str,
    pub ty: &'static str,
    pub rule: MergeRule,
    pub is_static: bool,
    pub synthetic: bool,
    /// Access from picard.analysis.MergeableMetricBase before setAccessible.
    pub accessible: bool,
}
impl MergeField {
    pub const fn new(name: &'static str, ty: &'static str, rule: MergeRule) -> Self {
        Self {
            name,
            ty,
            rule,
            is_static: false,
            synthetic: false,
            accessible: true,
        }
    }
    fn adds(&self) -> bool {
        matches!(self.rule, Add | AddAndAssert)
    }
    fn checks(&self) -> bool {
        matches!(self.rule, AssertEquals | AddAndAssert)
    }
}
#[derive(Debug)]
pub struct MergeClass {
    pub binary_name: &'static str,
    pub fields: &'static [MergeField],
    pub parent: Option<&'static MergeClass>,
}
impl MergeClass {
    fn accepts(&self, instance: &dyn MergeableMetricBase) -> bool {
        let mut level = Some(instance.merge_class());
        while let Some(class) = level {
            if class.binary_name == self.binary_name {
                return true;
            }
            level = class.parent;
        }
        false
    }
}

#[derive(Clone, Debug, PartialEq)]
pub enum MergeValue {
    Null,
    Byte(i8),
    Short(i16),
    Int(i32),
    Long(i64),
    Float(f32),
    Double(f64),
    Bool(bool),
    Char(u16),
    Text(JStr),
}
const STATE: &str = "java.lang.IllegalStateException";
const ARG: &str = "java.lang.IllegalArgumentException";
const NPE: &str = "java.lang.NullPointerException";
fn error(class: &'static str, message: impl Into<JStr>) -> JavaException {
    JavaException {
        class,
        message: Some(message.into()),
    }
}

impl MergeValue {
    fn equal(&self, b: &Self) -> bool {
        // Java boxed equality distinguishes signed zero and canonicalizes NaN.
        match (self, b) {
            (Self::Double(x), Self::Double(y)) => {
                x.to_bits() == y.to_bits() || (x.is_nan() && y.is_nan())
            }
            (Self::Float(x), Self::Float(y)) => {
                x.to_bits() == y.to_bits() || (x.is_nan() && y.is_nan())
            }
            _ => self == b,
        }
    }

    fn text(&self) -> JStr {
        match self {
            Self::Null => "null".into(),
            Self::Bool(v) => v.to_string().into(),
            Self::Char(v) => JStr::from_slice(&[*v]),
            Self::Text(v) => v.clone(),
            Self::Double(v) => double::toString(*v).into(),
            Self::Float(v) => double::toString(v.to_string().parse().unwrap_or(*v as f64)).into(),
            Self::Int(v) => v.to_string().into(),
            Self::Long(v) => v.to_string().into(),
            Self::Byte(v) => v.to_string().into(),
            Self::Short(v) => v.to_string().into(),
        }
    }
    fn unbox(self, ty: &str) -> JResult<Self> {
        if self != Self::Null {
            return Ok(self);
        }
        let kind = match ty {
            "java.lang.Integer" => "int",
            "java.lang.Float" => "float",
            "java.lang.Long" => "long",
            "java.lang.Double" => "double",
            "java.lang.Short" => "short",
            "java.lang.Byte" => "byte",
            _ => return Err(error(NPE, "null")),
        };
        Err(error(
            NPE,
            format!(
                r#"Cannot invoke "{ty}.{kind}Value()" because the return value of "java.lang.reflect.Field.get(Object)" is null"#
            ),
        ))
    }

    fn add(self, other: Self) -> JResult<Self> {
        use MergeValue::*;
        match (self, other) {
            (Int(x), Int(y)) => Ok(Int(x.wrapping_add(y))),
            (Long(x), Long(y)) => Ok(Long(x.wrapping_add(y))),
            (Float(x), Float(y)) => Ok(Float(x + y)),
            (Double(x), Double(y)) => Ok(Double(x + y)),
            // Only positive overflow is checked for the narrow integral types.
            (Byte(x), Byte(y)) if i16::from(x) + i16::from(y) <= 127 => Ok(Byte(x.wrapping_add(y))),
            (Short(x), Short(y)) if i32::from(x) + i32::from(y) <= 32767 => {
                Ok(Short(x.wrapping_add(y)))
            }
            (Byte(x), Byte(y)) => Err(error(
                ARG,
                format!("Overflow detected in adding {x} to {y}"),
            )),
            (Short(x), Short(y)) => Err(error(
                ARG,
                format!("Overflow detected in adding {x} to {y}"),
            )),
            _ => Err(error(ARG, "Incompatible numeric merge fields")),
        }
    }
}

/// The current receiver can occur more than once in a collection. Resolve
/// it at each field read to preserve changes made by earlier operations.
#[derive(Clone, Copy)]
pub enum MergeSource<'a> {
    Other(&'a dyn MergeableMetricBase),
    Current,
    Null,
}
impl MergeSource<'_> {
    fn read(
        self,
        receiver: &dyn MergeableMetricBase,
        owner: &MergeClass,
        field: &MergeField,
    ) -> JResult<MergeValue> {
        if field.is_static {
            return Ok(receiver.read_merge_field(owner, field));
        }
        let other = match self {
            Self::Other(other) => other,
            Self::Current => receiver,
            Self::Null => {
                return Err(error(
                    NPE,
                    r#"Cannot invoke "Object.getClass()" because "<parameter1>" is null"#,
                ));
            }
        };
        if !owner.accepts(other) {
            return Err(error(
                ARG,
                format!(
                    "Can not set {} field {}.{} to {}",
                    field.ty,
                    owner.binary_name,
                    field.name,
                    other.merge_class().binary_name
                ),
            ));
        }
        Ok(other.read_merge_field(owner, field))
    }
}

/// Descriptors follow Java declaration order. Both accessors receive the
/// declaring class, so shadowed fields can have separate storage.
pub trait MergeableMetricBase {
    fn merge_class(&self) -> &'static MergeClass;
    fn read_merge_field(&self, owner: &MergeClass, field: &MergeField) -> MergeValue;
    fn write_merge_field(&mut self, owner: &MergeClass, field: &MergeField, value: MergeValue);

    fn canMerge(&self, other: MergeSource<'_>) -> bool
    where
        Self: Sized,
    {
        let class = self.merge_class();
        for field in class.fields {
            if field.synthetic {
                continue;
            }
            if !field.accessible {
                return false;
            }
            let Ok(right) = other.read(self, class, field) else {
                return false;
            };
            if field.checks() {
                let left = self.read_merge_field(class, field);
                if left == MergeValue::Null || right == MergeValue::Null {
                    return true;
                }
                if !left.equal(&right) {
                    return false;
                }
            }
        }
        true
    }
    fn mergeIfCan(&mut self, other: MergeSource<'_>) -> JResult<bool>
    where
        Self: Sized,
    {
        if !self.canMerge(other) {
            return Ok(false);
        }
        self.merge(other)?;
        Ok(true)
    }
    fn merge_collection(&mut self, many: Option<&[MergeSource<'_>]>) -> JResult<&mut Self>
    where
        Self: Sized,
    {
        let many = many.ok_or_else(|| {
            error(
                NPE,
                r#"Cannot invoke "java.util.Collection.stream()" because "many" is null"#,
            )
        })?;
        for &source in many {
            self.merge(source)?;
        }
        self.calculateDerivedFields()?;
        Ok(self)
    }

    fn merge(&mut self, other: MergeSource<'_>) -> JResult<&mut Self>
    where
        Self: Sized,
    {
        for (owner, field) in self.getAllFields() {
            if field.synthetic {
                continue;
            }
            let name = field.name;
            if field.is_static {
                if field.adds() {
                    return Err(error(
                        STATE,
                        format!(
                            "Static fields of classes derived from MergeableMetricBase cannot be annotated with @MergeByAdding, Field {name} has that annotation."
                        ),
                    ));
                }
            } else if field.rule == Missing {
                return Err(error(
                    STATE,
                    format!(
                        "All (non-static) fields of this class must be annotated with @MergeByAdding, @NoMergingIsDerived, @MergeByAssertEquals, @MergingIsManual, or @NoMergingKeepsValue. Field {name} isn't annotated."
                    ),
                ));
            }
            if field.adds() {
                if !matches!(
                    field.ty,
                    "int"
                        | "long"
                        | "byte"
                        | "short"
                        | "float"
                        | "double"
                        | "java.lang.Integer"
                        | "java.lang.Long"
                        | "java.lang.Byte"
                        | "java.lang.Short"
                        | "java.lang.Float"
                        | "java.lang.Double"
                ) {
                    return Err(error(
                        ARG,
                        format!(
                            "I don't know how to MergeByAdding type {} of field {name}please teach me!",
                            owner.binary_name.replace('$', ".")
                        ),
                    ));
                }
                let left = self.read_merge_field(owner, field).unbox(field.ty)?;
                let right = other.read(self, owner, field)?.unbox(field.ty)?;
                self.write_merge_field(owner, field, left.add(right)?);
            }
            if field.checks() {
                let left = self.read_merge_field(owner, field);
                let right = other.read(self, owner, field)?;
                if left == MergeValue::Null {
                    self.write_merge_field(owner, field, right);
                } else if right != MergeValue::Null && !left.equal(&right) {
                    let mut msg = JStr::from(format!(
                        "Field {name} is annotated as @MergeByAssertEquals, but found two different values: "
                    ));
                    msg.push_jstr(&left.text());
                    msg.push_str(" & ");
                    msg.push_jstr(&right.text());
                    return Err(error(STATE, msg));
                }
            }
        }
        Ok(self)
    }
    fn getAllFields(&self) -> Vec<(&'static MergeClass, &'static MergeField)> {
        let mut result = Vec::new();
        let mut layer = Some(self.merge_class());
        while let Some(class) = layer {
            result.extend(class.fields.iter().map(|f| (class, f)));
            layer = class.parent;
        }
        result
    }
    fn calculateDerivedFields(&mut self) -> JResult<()> {
        Ok(())
    }
}

// The SAM metrics embed their parent and expose the same mutable fields
// through Deref. Keep each descriptor in the order of its Java declaration.
static ERROR: MergeClass = MergeClass {
    binary_name: "picard.sam.SamErrorMetric.ErrorMetric",
    fields: &[
        MergeField {
            is_static: true,
            accessible: false,
            ..MergeField::new("PRIOR_ERROR", "double", Missing)
        },
        MergeField::new("COVARIATE", "java.lang.String", Manual),
        MergeField::new("TOTAL_BASES", "long", Add),
    ],
    parent: None,
};
impl MergeableMetricBase for ErrorMetric {
    fn merge_class(&self) -> &'static MergeClass {
        &ERROR
    }
    fn read_merge_field(&self, _: &MergeClass, field: &MergeField) -> MergeValue {
        match field.name {
            "PRIOR_ERROR" => MergeValue::Double(Self::prior_error()),
            "COVARIATE" => self
                .COVARIATE
                .as_ref()
                .map_or(MergeValue::Null, |v| MergeValue::Text(v.as_str().into())),
            "TOTAL_BASES" => MergeValue::Long(self.TOTAL_BASES),
            _ => unreachable!("unknown ErrorMetric field"),
        }
    }
    fn write_merge_field(&mut self, _: &MergeClass, field: &MergeField, value: MergeValue) {
        match (field.name, value) {
            ("TOTAL_BASES", MergeValue::Long(n)) => self.TOTAL_BASES = n,
            _ => unreachable!("only TOTAL_BASES is merged"),
        }
    }
}
macro_rules! sam_metric {
    ($metric:ident, $class:ident, $parent:ident, $parent_class:ident, $($name:ident : $kind:ident),+ $(,)?)=>{
        static $class:MergeClass=MergeClass {
            binary_name:concat!("picard.sam.SamErrorMetric.",stringify!($metric)),
            fields:&[$(sam_metric!(@field $name $kind)),+],
            parent:Some(&$parent_class),
        };
        impl MergeableMetricBase for $metric {
            fn merge_class(&self)->&'static MergeClass {&$class}
            fn read_merge_field(&self,owner:&MergeClass,field:&MergeField)->MergeValue {
                if owner.binary_name!=$class.binary_name {
                    return <$parent as MergeableMetricBase>::read_merge_field(self,owner,field);
                }
                match field.name {
                    $(stringify!($name)=>MergeValue::$kind(self.$name),)+
                    _=>unreachable!("unknown SAM metric field")
                }
            }
            fn write_merge_field(&mut self,owner:&MergeClass,field:&MergeField,value:MergeValue){
                if owner.binary_name!=$class.binary_name {
                    return <$parent as MergeableMetricBase>::write_merge_field(self,owner,field,value);
                }
                match (field.name,value) {
                    $((stringify!($name),MergeValue::$kind(n))=>self.$name=n,)+
                    _=>unreachable!("wrong SAM metric field type")
                }
            }
            fn calculateDerivedFields(&mut self)->JResult<()> {
                <$metric>::calculateDerivedFields(self);
                Ok(())
            }
        }
    };
    (@field $name:ident Long)=>{MergeField::new(stringify!($name),"long",Add)};
    (@field $name:ident Int)=>{MergeField::new(stringify!($name),"int",Derived)};
}
sam_metric!(BaseErrorMetric, BASE, ErrorMetric, ERROR, ERROR_BASES:Long, Q_SCORE:Int);
sam_metric!(IndelErrorMetric, INDEL, BaseErrorMetric, BASE,
    NUM_INSERTIONS:Long, NUM_INSERTED_BASES:Long, INSERTIONS_Q:Int,
    NUM_DELETIONS:Long, NUM_DELETED_BASES:Long, DELETIONS_Q:Int);
sam_metric!(OverlappingErrorMetric, OVERLAP, ErrorMetric, ERROR,
    NUM_BASES_WITH_OVERLAPPING_READS:Long,
    NUM_DISAGREES_WITH_REFERENCE_ONLY:Long, DISAGREES_WITH_REFERENCE_ONLY_Q:Int,
    NUM_DISAGREES_WITH_REF_AND_MATE:Long, DISAGREES_WITH_REF_AND_MATE_ONLY_Q:Int,
    NUM_THREE_WAYS_DISAGREEMENT:Long, THREE_WAYS_DISAGREEMENT_ONLY_Q:Int);

#[cfg(test)]
mod tests {
    use super::*;
    use MergeSource::{Current, Null, Other};
    use MergeValue::*;
    #[test]
    fn early_access_check_and_inherited_addition() {
        let mut a = ErrorMetric::with_values(Some("this".into()), 8);
        let b = BaseErrorMetric::with_values(Some("other".into()), 14, 2);
        assert!(!a.mergeIfCan(Other(&b)).unwrap());
        a.merge(Other(&b)).unwrap();
        assert_eq!((a.COVARIATE.as_deref(), a.TOTAL_BASES), (Some("this"), 22));
        assert!(b.canMerge(Other(&IndelErrorMetric::new())));
        assert!(!b.canMerge(Other(&a)));
    }
    #[test]
    fn collection_preserves_partial_updates_and_identity() {
        let mut a = BaseErrorMetric::with_values(None, 300, 2);
        a.Q_SCORE = -3;
        assert!(a.merge_collection(Some(&[Current, Null])).is_err());
        assert_eq!((a.TOTAL_BASES, a.ERROR_BASES, a.Q_SCORE), (600, 4, -3));
        a.merge_collection(Some(&[Current, Current])).unwrap();
        assert_eq!((a.TOTAL_BASES, a.ERROR_BASES), (2400, 16));
        assert_eq!(a.Q_SCORE, a.computeQScore(16));
    }
    #[test]
    fn narrow_types_and_boxed_equality() {
        assert_eq!(Byte(-128).add(Byte(-1)).unwrap(), Byte(127));
        assert_eq!(Short(-32768).add(Short(-1)).unwrap(), Short(32767));
        assert_eq!(Byte(127).add(Byte(1)).unwrap_err().class, ARG);
        assert_eq!(Short(32767).add(Short(1)).unwrap_err().class, ARG);
        assert_eq!(Int(i32::MAX).add(Int(1)).unwrap(), Int(i32::MIN));
        assert!(Double(f64::NAN).equal(&Double(-f64::NAN)));
        assert!(!Float(0.0).equal(&Float(-0.0)));
    }
}
