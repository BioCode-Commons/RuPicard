//! Port of `picard/sam/markduplicates/MarkDuplicatesForFlowArgumentCollection.java` (owner: T15).

use rupicard_jdk::java::lang::{
    j_str::JStr,
    throwable::{JResult, JavaException},
};

#[allow(non_camel_case_types)]
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum FLOW_DUPLICATE_SELECTION_STRATEGY {
    FLOW_QUALITY_SUM_STRATEGY,
    FLOW_END_QUALITY_STRATEGY,
}

#[allow(non_snake_case)]
impl FLOW_DUPLICATE_SELECTION_STRATEGY {
    pub const fn values() -> [Self; 2] {
        [
            Self::FLOW_QUALITY_SUM_STRATEGY,
            Self::FLOW_END_QUALITY_STRATEGY,
        ]
    }

    pub const fn ordinal(self) -> i32 {
        self as i32
    }

    pub const fn name(self) -> &'static str {
        match self {
            Self::FLOW_QUALITY_SUM_STRATEGY => "FLOW_QUALITY_SUM_STRATEGY",
            Self::FLOW_END_QUALITY_STRATEGY => "FLOW_END_QUALITY_STRATEGY",
        }
    }

    pub fn valueOf(name: Option<&JStr>) -> JResult<Self> {
        let name = name.ok_or_else(|| JavaException {
            class: "java.lang.NullPointerException",
            message: Some("Name is null".into()),
        })?;
        Self::values()
            .into_iter()
            .find(|candidate| {
                candidate
                    .name()
                    .encode_utf16()
                    .eq(name.as_units().iter().copied())
            })
            .ok_or_else(|| {
                let mut message = JStr::from(concat!(
                    "No enum constant picard.sam.markduplicates.",
                    "MarkDuplicatesForFlowArgumentCollection.FLOW_DUPLICATE_SELECTION_STRATEGY."
                ));
                message.push_jstr(name);
                JavaException {
                    class: "java.lang.IllegalArgumentException",
                    message: Some(message),
                }
            })
    }

    pub fn compareTo(self, other: Option<Self>) -> JResult<i32> {
        let other = other.ok_or_else(|| JavaException {
            class: "java.lang.NullPointerException",
            message: Some(r#"Cannot invoke "Object.getClass()" because "<local2>" is null"#.into()),
        })?;
        Ok(self.ordinal() - other.ordinal())
    }
}

impl std::fmt::Display for FLOW_DUPLICATE_SELECTION_STRATEGY {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(self.name())
    }
}

#[allow(non_snake_case)]
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct MarkDuplicatesForFlowArgumentCollection {
    pub FLOW_MODE: bool,
    pub FLOW_DUP_STRATEGY: Option<FLOW_DUPLICATE_SELECTION_STRATEGY>,
    pub FLOW_USE_END_IN_UNPAIRED_READS: bool,
    pub FLOW_USE_UNPAIRED_CLIPPED_END: bool,
    pub FLOW_UNPAIRED_END_UNCERTAINTY: i32,
    pub FLOW_UNPAIRED_START_UNCERTAINTY: i32,
    pub FLOW_SKIP_FIRST_N_FLOWS: i32,
    pub FLOW_Q_IS_KNOWN_END: bool,
    pub FLOW_EFFECTIVE_QUALITY_THRESHOLD: i32,
}

impl Default for MarkDuplicatesForFlowArgumentCollection {
    fn default() -> Self {
        Self {
            FLOW_MODE: false,
            FLOW_DUP_STRATEGY: Some(FLOW_DUPLICATE_SELECTION_STRATEGY::FLOW_QUALITY_SUM_STRATEGY),
            FLOW_USE_END_IN_UNPAIRED_READS: false,
            FLOW_USE_UNPAIRED_CLIPPED_END: false,
            FLOW_UNPAIRED_END_UNCERTAINTY: 0,
            FLOW_UNPAIRED_START_UNCERTAINTY: 0,
            FLOW_SKIP_FIRST_N_FLOWS: 0,
            FLOW_Q_IS_KNOWN_END: false,
            FLOW_EFFECTIVE_QUALITY_THRESHOLD: 15,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::{FLOW_DUPLICATE_SELECTION_STRATEGY as Strategy, *};
    #[test]
    fn flow_defaults_and_order() {
        let opts = MarkDuplicatesForFlowArgumentCollection::default();
        let [sum, end] = Strategy::values();
        assert_eq!(opts.FLOW_DUP_STRATEGY, Some(sum));
        assert_eq!(opts.FLOW_EFFECTIVE_QUALITY_THRESHOLD, 15);
        assert_eq!(end.compareTo(Some(sum)), Ok(1));
        for v in Strategy::values() {
            assert_eq!(Strategy::valueOf(Some(&v.name().into())), Ok(v));
        }
    }
    #[test]
    fn null_and_invalid_names_are_distinct() {
        assert_eq!(
            Strategy::valueOf(None).unwrap_err().class,
            "java.lang.NullPointerException"
        );
        let e = Strategy::valueOf(Some(&JStr::from_units(vec![0xd800]))).unwrap_err();
        assert_eq!(e.class, "java.lang.IllegalArgumentException");
        assert_eq!(e.message.unwrap().as_units().last(), Some(&0xd800));
    }
}
