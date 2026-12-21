//! Port of `picard/sam/SamComparisonMetric.java` (owner: T22).

use crate::helpers::hts_metrics2::open_metrics;
use crate::picard::{cmdline::command_line_program::Clp, picard_exception::throwable};
use rupicard_boundary::{
    channel::{Fault, Transport},
    value::Value,
    wire::JavaString,
};
use rupicard_spi::runtime;
use std::{collections::BTreeMap, io::Write};

#[derive(Default)]
pub struct SamComparisonMetric {
    pub left_file: Option<JStr>,
    pub right_file: Option<JStr>,
    pub mappings_match: i64,
    pub mappings_differ: i64,
    pub unmapped_both: i64,
    pub unmapped_left: i64,
    pub unmapped_right: i64,
    pub missing_left: i64,
    pub missing_right: i64,
    pub duplicate_markings_differ: i64,
    pub equal: bool,
    pub mq: BTreeMap<String, f64>,
}

impl SamComparisonMetric {
    pub fn all_visited_alignments_equal(&self) -> bool {
        [
            self.missing_left,
            self.missing_right,
            self.mappings_differ,
            self.unmapped_left,
            self.unmapped_right,
        ]
        .into_iter()
        .all(|v| v <= 0)
    }

    pub(crate) fn write<T: Transport>(
        &self,
        clp: &mut Clp<'_, T>,
        output: &JavaString,
        paths: [JavaString; 2],
    ) -> Result<(), Fault> {
        let mut file = open_metrics(clp.ch, output)?;
        let mut text = String::new();
        for header in clp.default_headers() {
            text.push_str(&format!(
                "## htsjdk.samtools.metrics.StringHeader\n# {header}\n"
            ));
        }
        text.push_str("\n## METRICS CLASS\tpicard.sam.SamComparisonMetric\nLEFT_FILE\tRIGHT_FILE\tMAPPINGS_MATCH\tMAPPINGS_DIFFER\tUNMAPPED_BOTH\tUNMAPPED_LEFT\tUNMAPPED_RIGHT\tMISSING_LEFT\tMISSING_RIGHT\tDUPLICATE_MARKINGS_DIFFER\tARE_EQUAL\n");
        let [left, right] = paths;
        let row = [
            Value::Str(left),
            Value::Str(right),
            Value::Long(self.mappings_match),
            Value::Long(self.mappings_differ),
            Value::Long(self.unmapped_both),
            Value::Long(self.unmapped_left),
            Value::Long(self.unmapped_right),
            Value::Long(self.missing_left),
            Value::Long(self.missing_right),
            Value::Long(self.duplicate_markings_differ),
            Value::Bool(self.equal),
        ];
        let fields = runtime::metric_values(clp.ch, &row)?;
        text.push_str(
            &fields
                .iter()
                .map(JavaString::to_string_lossy)
                .collect::<Vec<_>>()
                .join("\t"),
        );
        if self.mq.is_empty() {
            text.push_str("\n\n\n");
        } else {
            // MetricsFile without headers or metrics already starts with two newlines.
            let bins = self
                .mq
                .iter()
                .map(|(s, n)| (s.as_str(), *n))
                .collect::<Vec<_>>();
            text.push_str(&runtime::string_histogram(clp.ch, "BIN", "VALUE", &bins)?);
        }
        if let Err(error) = file.write_all(text.as_bytes()).and_then(|()| file.flush()) {
            let message = match error.kind() {
                std::io::ErrorKind::FileTooLarge => "File too large".into(),
                std::io::ErrorKind::StorageFull => "No space left on device".into(),
                _ => error.to_string(),
            };
            let cause = runtime::new_throwable(
                clp.ch,
                "java.io.IOException",
                runtime::Arguments::Message(Some(&JavaString::of(&message))),
            )?;
            let e = throwable(
                clp.ch,
                "htsjdk.samtools.SAMException",
                Some(&JavaString::of("Could not write metrics file.")),
                Some(&cause),
            );
            runtime::token_release(clp.ch, cause.id)?;
            return Err(e);
        }
        Ok(())
    }
}

use rupicard_jdk::java::lang::{
    j_str::JStr,
    throwable::{JResult, JavaException},
};

/// SamComparison.AlignmentComparison in declaration order.
#[allow(non_camel_case_types)]
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum AlignmentComparison {
    UNMAPPED_BOTH,
    UNMAPPED_LEFT,
    UNMAPPED_RIGHT,
    MAPPINGS_DIFFER,
    MAPPINGS_MATCH,
}
impl AlignmentComparison {
    pub const fn values() -> [Self; 5] {
        [
            Self::UNMAPPED_BOTH,
            Self::UNMAPPED_LEFT,
            Self::UNMAPPED_RIGHT,
            Self::MAPPINGS_DIFFER,
            Self::MAPPINGS_MATCH,
        ]
    }
}

#[allow(non_snake_case)]
impl SamComparisonMetric {
    pub fn allVisitedAlignmentsEqual(&self) -> bool {
        self.all_visited_alignments_equal()
    }
    pub fn updateMetric(&mut self, comp: Option<AlignmentComparison>) -> JResult<()> {
        use AlignmentComparison::*;
        let count=match comp.ok_or_else(||JavaException{class:"java.lang.NullPointerException",message:Some(JStr::from(r#"Cannot invoke "picard.sam.util.SamComparison$AlignmentComparison.ordinal()" because "comp" is null"#))})?{
            UNMAPPED_BOTH=>&mut self.unmapped_both,
            UNMAPPED_LEFT=>&mut self.unmapped_left,
            UNMAPPED_RIGHT=>&mut self.unmapped_right,
            MAPPINGS_DIFFER=>&mut self.mappings_differ,
            MAPPINGS_MATCH=>&mut self.mappings_match,
        };
        *count = count.wrapping_add(1);
        Ok(())
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn comparison_excludes_duplicate_counts_and_negative_values() {
        let mut m = SamComparisonMetric {
            duplicate_markings_differ: 99,
            missing_left: -1,
            mappings_differ: i64::MAX,
            ..Default::default()
        };
        assert!(!m.allVisitedAlignmentsEqual());
        m.updateMetric(Some(AlignmentComparison::MAPPINGS_DIFFER))
            .unwrap();
        assert_eq!(m.mappings_differ, i64::MIN);
        assert!(m.allVisitedAlignmentsEqual());
        assert!(!m.equal);
    }
    #[test]
    fn counters_are_independent_of_unhandled_nulls() {
        let mut m = SamComparisonMetric::default();
        for c in AlignmentComparison::values() {
            m.updateMetric(Some(c)).unwrap()
        }
        assert_eq!(
            m.updateMetric(None).unwrap_err().class,
            "java.lang.NullPointerException"
        );
        assert_eq!(
            [
                m.unmapped_both,
                m.unmapped_left,
                m.unmapped_right,
                m.mappings_differ,
                m.mappings_match
            ],
            [1; 5]
        );
    }
}
