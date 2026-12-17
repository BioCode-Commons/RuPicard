//! Port of `picard/illumina/quality/CollectHiSeqXPfFailMetrics.java` (owner: T33B).

use rupicard_boundary::channel::{Fault, Transport};
use rupicard_boundary::value::Value;
use rupicard_boundary::wire::JavaString;
use rupicard_spi::bytes;
use std::path::Path;

use crate::helpers::{
    hts_illumina::{Lane, info, read, text},
    hts_metrics2::Report,
    hts_records::file,
};
use crate::picard::cmdline::command_line_program::{Clp, Program};

const CLASS: &str = "picard.illumina.quality.CollectHiSeqXPfFailMetrics";
const COLUMNS: &str = concat!(
    "TILE\tREADS\tPF_FAIL_READS\tPCT_PF_FAIL_READS\tPF_FAIL_EMPTY\tPCT_PF_FAIL_EMPTY\t",
    "PF_FAIL_POLYCLONAL\tPCT_PF_FAIL_POLYCLONAL\tPF_FAIL_MISALIGNED\tPCT_PF_FAIL_MISALIGNED\t",
    "PF_FAIL_UNKNOWN\tPCT_PF_FAIL_UNKNOWN"
);

#[derive(Default)]
pub struct CollectHiSeqXPfFailMetrics;

#[derive(Default)]
struct Summary {
    reads: i32,
    // Empty, polyclonal, misaligned and unknown, in declaration order.
    reasons: [i32; 4],
}

impl Summary {
    fn fail(&mut self, bases: &[u8], qualities: &[u8]) {
        // ReadClassifier explicitly counts periods, even though BclReader
        // emits N for zero. Use the original comparison.
        let ns = bases.iter().filter(|&&b| b == b'.').count();
        let good = qualities.iter().filter(|&&q| q > 2).count();
        let index = if ns >= bases.len() - 1 {
            2
        } else if ns <= 1 && good <= bases.len() / 3 {
            0
        } else if ns <= 1 && good >= bases.len() / 2 {
            1
        } else {
            3
        };
        self.reasons[index] += 1;
    }

    fn row(&self, tile: &str) -> Vec<Value> {
        let mut row = vec![text(tile), Value::Int(self.reads)];
        let failures = self.reasons.iter().sum::<i32>();
        for n in std::iter::once(failures).chain(self.reasons) {
            // All ratios use READS, including the individual failure classes.
            row.push(Value::Int(n));
            row.push(Value::double(if self.reads == 0 {
                0.
            } else {
                f64::from(n) / f64::from(self.reads)
            }));
        }
        row
    }
}

impl<T: Transport> Program<T> for CollectHiSeqXPfFailMetrics {
    fn do_work(&mut self, clp: &mut Clp<'_, T>) -> Result<i32, Fault> {
        let base = file(clp, CLASS, "BASECALLS_DIR")?;
        let lane = Lane::new(&base)?;
        let prefix = file(clp, CLASS, "OUTPUT")?;
        let output = JavaString::of(&format!("{prefix}.pffail_summary_metrics"));
        bytes::assert_file_is_writable(clp.ch, &output)?;
        info(
            clp.ch,
            CLASS,
            "Processing with 1 PerTilePFMetricsExtractor(s).",
        )?;
        let mut total = Summary::default();
        let mut report = Report::default();
        let locs = Path::new(&base).with_file_name("s.locs");
        for &tile in &lane.tiles {
            info(
                clp.ch,
                CLASS,
                &format!("Extracting PF metrics for tile {tile}"),
            )?;
            let pf = lane.filter(clp.ch, tile)?;
            // Picard constructs its final READ_STRUCTURE with the initial
            // N_CYCLES (24) before Barclay assigns a command-line override.
            let calls = lane.cycles(clp.ch, tile, 1..=24, pf.len())?;
            let positions = if locs.exists() {
                let data = read(clp.ch, &locs)?;
                data.len().saturating_sub(12) / 8
            } else {
                lane.positions(clp.ch, tile)?.len()
            };
            if positions != pf.len() {
                return Err(Fault::Internal(
                    "position count changed after preflight".into(),
                ));
            }
            let mut summary = Summary {
                reads: pf.len() as i32,
                ..Summary::default()
            };
            for (index, pass) in pf.into_iter().enumerate() {
                if pass == 0 {
                    let (bases, mut qualities) = calls.cluster(index);
                    crate::helpers::hts_illumina::eamss(&bases, &mut qualities);
                    summary.fail(&bases, &qualities);
                }
            }
            total.reads += summary.reads;
            for (sum, n) in total.reasons.iter_mut().zip(summary.reasons) {
                *sum += n;
            }
            report.rows.push(summary.row(&tile.to_string()));
        }
        info(
            clp.ch,
            CLASS,
            &format!("Processed {} tiles.", lane.tiles.len()),
        )?;
        report.rows.insert(0, total.row("All"));
        report.write(
            clp,
            &output,
            &format!("{CLASS}$PFFailSummaryMetric"),
            COLUMNS,
            "",
        )?;
        Ok(0)
    }
}
