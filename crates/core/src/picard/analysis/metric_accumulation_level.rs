//! Port of `picard/analysis/MetricAccumulationLevel.java` (owner: U-COLLECT).

use rupicard_jdk::java::lang::throwable::{JResult, JavaException};

#[allow(non_camel_case_types, clippy::upper_case_acronyms)]
#[derive(Clone, Copy, Debug, Eq, PartialEq, Ord, PartialOrd, Hash)]
pub enum MetricAccumulationLevel {
    ALL_READS,
    SAMPLE,
    LIBRARY,
    READ_GROUP,
}

#[allow(non_snake_case)]
impl MetricAccumulationLevel {
    pub const fn values() -> &'static [Self] {
        &[
            Self::ALL_READS,
            Self::SAMPLE,
            Self::LIBRARY,
            Self::READ_GROUP,
        ]
    }
    pub const fn name(self) -> &'static str {
        match self {
            Self::ALL_READS => "ALL_READS",
            Self::SAMPLE => "SAMPLE",
            Self::LIBRARY => "LIBRARY",
            Self::READ_GROUP => "READ_GROUP",
        }
    }
    pub const fn ordinal(self) -> i32 {
        self as i32
    }
    pub fn valueOf(name: &str) -> JResult<Self> {
        Self::values()
            .iter()
            .copied()
            .find(|v| v.name() == name)
            .ok_or_else(|| JavaException {
                class: "java.lang.IllegalArgumentException",
                message: Some(
                    format!("No enum constant picard.analysis.MetricAccumulationLevel.{name}")
                        .into(),
                ),
            })
    }
    pub fn value_of_nullable(name: Option<&str>) -> JResult<Self> {
        Self::valueOf(name.ok_or_else(|| JavaException {
            class: "java.lang.NullPointerException",
            message: Some("Name is null".into()),
        })?)
    }
}

impl std::fmt::Display for MetricAccumulationLevel {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(self.name())
    }
}
