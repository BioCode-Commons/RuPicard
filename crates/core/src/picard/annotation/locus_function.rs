//! Port of `picard/annotation/LocusFunction.java` (owner: T29).
use rupicard_jdk::java::lang::{
    j_str::JStr,
    throwable::{JResult, JavaException},
};

#[allow(non_camel_case_types, clippy::upper_case_acronyms)]
#[derive(Clone, Copy, Debug, Eq, PartialEq, Ord, PartialOrd, Hash)]
pub enum LocusFunction {
    Intergenic,
    Intronic,
    Utr,
    Coding,
    Ribosomal,
}

#[allow(non_snake_case)]
impl LocusFunction {
    pub const INTERGENIC: Self = Self::Intergenic;
    pub const INTRONIC: Self = Self::Intronic;
    pub const UTR: Self = Self::Utr;
    pub const CODING: Self = Self::Coding;
    pub const RIBOSOMAL: Self = Self::Ribosomal;

    /// Return a fresh array. Reordering the caller's copy must not change ordinals.
    pub const fn values() -> [Self; 5] {
        [
            Self::Intergenic,
            Self::Intronic,
            Self::Utr,
            Self::Coding,
            Self::Ribosomal,
        ]
    }
    pub const fn name(self) -> &'static str {
        match self {
            Self::Intergenic => "INTERGENIC",
            Self::Intronic => "INTRONIC",
            Self::Utr => "UTR",
            Self::Coding => "CODING",
            Self::Ribosomal => "RIBOSOMAL",
        }
    }
    pub const fn ordinal(self) -> i32 {
        self as i32
    }
    pub const fn compareTo(self, other: Self) -> i32 {
        self.ordinal() - other.ordinal()
    }

    pub fn valueOf(name: &str) -> JResult<Self> {
        Self::value_of_nullable(Some(name))
    }
    pub fn value_of_nullable(name: Option<&str>) -> JResult<Self> {
        if let Some(s) = name
            && let Some(v) = Self::values().into_iter().find(|v| v.name() == s)
        {
            return Ok(v);
        }
        let units = name.map(JStr::from);
        Self::value_of_units(units.as_ref())
    }
    pub fn value_of_units(name: Option<&JStr>) -> JResult<Self> {
        let name = name.ok_or_else(|| JavaException {
            class: "java.lang.NullPointerException",
            message: Some("Name is null".into()),
        })?;
        Self::values()
            .into_iter()
            .find(|v| v.name().encode_utf16().eq(name.as_units().iter().copied()))
            .ok_or_else(|| {
                let mut error = JStr::from("No enum constant picard.annotation.LocusFunction.");
                error.push_jstr(name);
                JavaException {
                    class: "java.lang.IllegalArgumentException",
                    message: Some(error),
                }
            })
    }
}
impl std::fmt::Display for LocusFunction {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(self.name())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn declaration_order_and_independent_arrays() {
        let mut a = LocusFunction::values();
        a.reverse();
        for (i, v) in LocusFunction::values().into_iter().enumerate() {
            assert_eq!(v.ordinal(), i as i32);
            assert_eq!(LocusFunction::valueOf(v.name()).unwrap(), v);
            assert_eq!(a[5 - 1 - i], v);
        }
        assert!(LocusFunction::value_of_nullable(None).is_err());
        assert!(LocusFunction::valueOf(" ").is_err());
    }
}
