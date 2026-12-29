//! Port of picard/fingerprint/CrosscheckReadGroupFingerprints.java.
#![allow(non_snake_case)]
use super::{crosscheck_fingerprints::CrosscheckFingerprints, crosscheck_metric::DataType};
use crate::helpers::exceptions;
use crate::picard::cmdline::command_line_program::NativeResult;
#[derive(Default)]
pub struct CrosscheckReadGroupFingerprints {
    pub base: CrosscheckFingerprints,
    pub CROSSCHECK_SAMPLES: bool,
    pub CROSSCHECK_LIBRARIES: bool,
    pub EXPECT_ALL_READ_GROUPS_TO_MATCH: bool,
}
impl CrosscheckReadGroupFingerprints {
    pub fn customCommandLineValidation(&self) -> NativeResult<Option<Vec<String>>> {
        let mut errors = Vec::new();
        let mut push = |field: &str, sep: &str, value: String| {
            errors.push(format!("When calling CrosscheckReadGroupFingerprints, please refrain from supplying a {field} argument.{sep}(Found value {value}\nUse CrosscheckFingerprints if you would like to do that."))
        };
        if self.base.CROSSCHECK_BY != Some(DataType::READGROUP) {
            push(
                "CROSSCHECK_BY",
                " ",
                self.base
                    .CROSSCHECK_BY
                    .map(DataType::name)
                    .unwrap_or("null")
                    .to_owned(),
            );
        }
        if let Some(v) = &self.base.MATRIX_OUTPUT {
            push("MATRIX_OUTPUT", "\n", v.clone());
        }
        let second = self.base.SECOND_INPUT.as_ref().ok_or_else(|| {
            exceptions::error(
                "java.lang.NullPointerException",
                r#"Cannot invoke "java.util.List.isEmpty()" because "this.SECOND_INPUT" is null"#,
            )
        })?;
        if !second.is_empty() {
            push("SECOND_INPUT", "\n", format!("[{}]", second.join(", ")));
        }
        if errors.is_empty() {
            self.base.customCommandLineValidation()
        } else {
            Ok(Some(errors))
        }
    }
    pub fn doWork(&mut self) -> NativeResult<i32> {
        if self.EXPECT_ALL_READ_GROUPS_TO_MATCH {
            self.base.EXPECT_ALL_GROUPS_TO_MATCH = true;
        }
        self.base.CROSSCHECK_BY = Some(if self.CROSSCHECK_LIBRARIES {
            DataType::LIBRARY
        } else if self.CROSSCHECK_SAMPLES {
            DataType::SAMPLE
        } else {
            DataType::READGROUP
        });
        if self.CROSSCHECK_LIBRARIES || self.CROSSCHECK_SAMPLES {
            self.base.MATRIX_OUTPUT = self.base.OUTPUT.replace("/dev/null".to_owned());
        }
        self.base.doWork()
    }
}
