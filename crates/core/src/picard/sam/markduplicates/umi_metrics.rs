//! Port of `picard/sam/markduplicates/UmiMetrics.java` (owner: T17).

use rupicard_boundary::batch::Caps;
use rupicard_boundary::channel::{Channel, Fault, Transport};
use rupicard_boundary::value::Value;
use rupicard_boundary::wire::JavaString;
use rupicard_spi::functions::{self, Function};
use std::collections::BTreeMap;

pub(super) const COLUMNS: &str = concat!(
    "LIBRARY\tMEAN_UMI_LENGTH\tOBSERVED_UNIQUE_UMIS\tINFERRED_UNIQUE_UMIS\t",
    "OBSERVED_BASE_ERRORS\tDUPLICATE_SETS_IGNORING_UMI\tDUPLICATE_SETS_WITH_UMI\t",
    "OBSERVED_UMI_ENTROPY\tINFERRED_UMI_ENTROPY\tUMI_BASE_QUALITIES\tPCT_UMI_WITH_N"
);

#[derive(Default)]
pub(super) struct Metrics {
    pub length: usize,
    pub errors: i64,
    pub sets: i64,
    pub subsets: i64,
    pub with_n: i64,
    observed: BTreeMap<String, i64>,
    inferred: BTreeMap<String, i64>,
    bases: i64,
    total: i64,
}

impl Metrics {
    pub fn add(&mut self, observed: &str, inferred: &str) {
        *self.observed.entry(observed.to_owned()).or_default() += 1;
        *self.inferred.entry(inferred.to_owned()).or_default() += 1;
        // Unlike MEAN_UMI_LENGTH this denominator includes dashes.
        self.bases += observed.len() as i64;
        self.total += 1;
    }

    pub fn row<T: Transport>(
        &self,
        ch: &mut Channel<T>,
        caps: &Caps,
        library: Option<&str>,
    ) -> Result<Vec<Value>, Fault> {
        let mut args = vec![4.0];
        for bins in [&self.observed, &self.inferred] {
            args.extend(bins.values().map(|&n| n as f64 / self.total as f64));
        }
        let logs = functions::math(ch, caps, Function::Log, &args)?;
        let entropy = |start: usize, end: usize| {
            let terms = args[start..end].iter().zip(&logs[start..end]);
            // The JVM log service has no stream reduction operation.
            let sum = terms.fold(0.0, |s, (p, log)| s + -p * log);
            Value::Double((sum / logs[0]).to_bits())
        };
        let mid = 1 + self.observed.len();
        let phred =
            functions::phred_scores(ch, caps, &[self.errors as f64 / self.bases as f64])?[0];
        Ok(vec![
            Value::Str(JavaString::of(library.unwrap_or_default())),
            Value::Double((self.length as f64).to_bits()),
            Value::Long(self.observed.len() as i64),
            Value::Long(self.inferred.len() as i64),
            Value::Long(self.errors),
            Value::Long(self.sets),
            Value::Long(self.subsets),
            entropy(1, mid),
            entropy(mid, args.len()),
            Value::Double((phred as f64).to_bits()),
            Value::Double(
                (self.with_n as f64 / (self.with_n as f64 + self.total as f64)).to_bits(),
            ),
        ])
    }
}
