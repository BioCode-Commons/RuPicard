//! Port of `picard/illumina/BarcodeMetric.java` (owner: T33C).

use crate::helpers::{hts_illumina::text, hts_metrics2::Report};
use rupicard_boundary::value::Value;

#[derive(Default)]
pub(super) struct Metric {
    pub sequence: String,
    pub name: String,
    pub library: String,
    // read count, perfect matches and single mismatches, total and PF
    pub counts: [i64; 6],
}

impl Metric {
    pub fn count(&mut self, pf: bool, distance: Option<usize>) {
        self.counts[0] += 1;
        self.counts[1] += i64::from(pf);
        if let Some(d @ 0..=1) = distance {
            self.counts[2 + 2 * d] += 1;
            self.counts[3 + 2 * d] += i64::from(pf);
        }
    }
}

pub(super) const COLUMNS: &str = concat!(
    "BARCODE\tBARCODE_WITHOUT_DELIMITER\tBARCODE_NAME\tLIBRARY_NAME\tREADS\tPF_READS\t",
    "PERFECT_MATCHES\tPF_PERFECT_MATCHES\tONE_MISMATCH_MATCHES\tPF_ONE_MISMATCH_MATCHES\t",
    "PCT_MATCHES\tRATIO_THIS_BARCODE_TO_BEST_BARCODE_PCT\tPF_PCT_MATCHES\t",
    "PF_RATIO_THIS_BARCODE_TO_BEST_BARCODE_PCT\tPF_NORMALIZED_MATCHES"
);

fn ratio(n: f64, d: f64) -> f64 {
    if d > 0.0 { n / d } else { 0.0 }
}

// ExtractBarcodesProgram.finalizeMetrics. The last row is unassigned.
// Use the ratio of percentages (two divisions before the final divide).
pub(super) fn report(metrics: &[Metric], dual: bool) -> Report {
    let assigned = &metrics[..metrics.len() - 1];
    let mean = assigned.iter().map(|m| m.counts[1]).sum::<i64>() as f64 / assigned.len() as f64;
    let total = [0, 1].map(|i: usize| metrics.iter().map(|m| m.counts[i]).sum::<i64>() as f64);
    let best = [0, 1].map(|i: usize| {
        ratio(
            assigned.iter().map(|m| m.counts[i]).max().unwrap_or(0) as f64,
            total[i],
        )
    });
    let mut report = Report::default();
    for (index, m) in metrics.iter().enumerate() {
        let mut display = m.sequence.clone();
        if dual {
            display.insert(8, '-');
        }
        let mut row = vec![
            text(&display),
            text(&m.sequence),
            text(&m.name),
            text(&m.library),
        ];
        row.extend(m.counts.map(Value::Long));
        for i in 0..2 {
            let fraction = ratio(m.counts[i] as f64, total[i]);
            row.extend([
                Value::double(fraction),
                Value::double(ratio(fraction, best[i])),
            ]);
        }
        row.push(Value::double(if index < assigned.len() {
            ratio(m.counts[1] as f64, mean)
        } else {
            0.0
        }));
        report.rows.push(row);
    }
    report
}
