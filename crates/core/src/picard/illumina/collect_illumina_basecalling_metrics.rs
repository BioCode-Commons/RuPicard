//! Port of `picard/illumina/CollectIlluminaBasecallingMetrics.java` (owner: T33B).

use ruhtsjdk::htsjdk::samtools::util::Histogram;
use rupicard_boundary::channel::{Channel, Fault, Transport};
use rupicard_boundary::value::Value;
use rupicard_boundary::wire::JavaString;
use rupicard_spi::{bytes, functions, runtime};
use std::collections::BTreeMap;
use std::path::Path;

use super::extract_illumina_barcodes::sheet;
use crate::helpers::{
    hts_fastq,
    hts_illumina::{Lane, read, text},
    hts_metrics2::Report,
    hts_records::{field, file, order_caps},
};
use crate::picard::cmdline::command_line_program::{Clp, Program};
use crate::picard::picard_exception::picard_exception_from;

const CLASS: &str = "picard.illumina.CollectIlluminaBasecallingMetrics";
const COLUMNS: &str = concat!(
    "LANE\tMOLECULAR_BARCODE_SEQUENCE_1\tMOLECULAR_BARCODE_NAME\tTOTAL_BASES\tPF_BASES\t",
    "TOTAL_READS\tPF_READS\tTOTAL_CLUSTERS\tPF_CLUSTERS\tMEAN_CLUSTERS_PER_TILE\tSD_CLUSTERS_PER_TILE\t",
    "MEAN_PCT_PF_CLUSTERS_PER_TILE\tSD_PCT_PF_CLUSTERS_PER_TILE\tMEAN_PF_CLUSTERS_PER_TILE\tSD_PF_CLUSTERS_PER_TILE"
);

#[derive(Default)]
pub struct CollectIlluminaBasecallingMetrics;

#[derive(Default)]
struct Counts {
    name: String,
    all: Histogram<i32>,
    pf: Histogram<i32>,
}

fn percent<T: Transport>(ch: &mut Channel<T>, value: f64) -> Result<Value, Fault> {
    let s = runtime::decimal_format(ch, "#.##", value * 100.)?;
    runtime::parse_number(ch, runtime::Number::Double, &s)
}

impl Counts {
    fn row<T: Transport>(
        &self,
        ch: &mut Channel<T>,
        barcode: &str,
        bases: i64,
    ) -> Result<Vec<Value>, Fault> {
        let all = self.all.getSumOfValues() as i64;
        let pf = self.pf.getSumOfValues() as i64;
        let rates = self
            .pf
            .divideByHistogram(&self.all)
            .map_err(Fault::Internal)?;
        let mean = rates.getMeanBinSize();
        let stats = [&self.all, &self.pf].map(|h| {
            let m = h.getMeanBinSize();
            [m, h.getStandardDeviationBinSize(m)]
        });
        let caps = order_caps(ch)?;
        let rounded = functions::math(ch, &caps, functions::Function::Round, stats.as_flattened())?;
        Ok(vec![
            text("1"),
            text(barcode),
            text(&self.name),
            Value::Long(bases * all),
            Value::Long(bases * pf),
            Value::Long(2 * all),
            Value::Long(2 * pf),
            Value::Long(all),
            Value::Long(pf),
            Value::double(rounded[0]),
            Value::double(rounded[1]),
            if mean.is_nan() {
                Value::double(0.)
            } else {
                percent(ch, mean)?
            },
            percent(ch, rates.getStandardDeviationBinSize(mean))?,
            Value::double(rounded[2]),
            Value::double(rounded[3]),
        ])
    }
}

impl<T: Transport> Program<T> for CollectIlluminaBasecallingMetrics {
    fn do_work(&mut self, clp: &mut Clp<'_, T>) -> Result<i32, Fault> {
        let base = file(clp, CLASS, "BASECALLS_DIR")?;
        bytes::assert_directory_is_readable(clp.ch, &JavaString::of(&base))?;
        let output = JavaString::of(&file(clp, CLASS, "OUTPUT")?);
        bytes::assert_file_is_writable(clp.ch, &output)?;
        let bases = match hts_fastq::text(clp, CLASS, "READ_STRUCTURE")?.as_deref() {
            Some("125T125T") => 250,
            Some("25T8B25T") => 50,
            _ => return Err(Fault::Internal("unexpected read structure".into())),
        };
        let mut counts = BTreeMap::<String, Counts>::new();
        if let Value::File(input) = field(clp, CLASS, "INPUT")? {
            bytes::assert_file_is_readable(clp.ch, &input)?;
            for m in sheet(clp, &input)? {
                counts.insert(
                    m.sequence,
                    Counts {
                        name: m.name,
                        ..Counts::default()
                    },
                );
            }
        }
        let indexed = !counts.is_empty();
        let lane = Lane::new(&base)?;
        for &tile in &lane.tiles {
            let pf = lane.filter(clp.ch, tile)?;
            let positions = lane.positions(clp.ch, tile)?;
            let barcodes = if indexed {
                let path = Path::new(&base).join(format!("s_1_{tile}_barcode.txt.gz"));
                let data = read(clp.ch, &path)?;
                String::from_utf8(data).map_err(|e| Fault::Internal(e.to_string()))?
            } else {
                String::new()
            };
            let mut lines = barcodes.lines();
            if positions.len() != pf.len() {
                return Err(Fault::Internal("PF and position counts differ".into()));
            }
            for flag in pf {
                let key = if indexed {
                    let mut fields = lines.next().unwrap_or_default().split('\t');
                    if fields.nth(1) == Some("Y") {
                        fields.next().unwrap_or_default()
                    } else {
                        "NNNNNNNN"
                    }
                } else {
                    ""
                };
                let c = counts.entry(key.to_string()).or_default();
                c.all.increment(tile as i32);
                // A zero PF increment still creates a bin for this tile.
                c.pf.incrementBy(tile as i32, f64::from(flag));
            }
        }
        // Picard's onComplete catches both row calculation and writing.
        // A localized percentage can fail Double.valueOf before the open.
        match on_complete(clp, &output, &counts, bases) {
            Err(Fault::Thrown(e))
                if runtime::token_instanceof(clp.ch, e.id, "java.lang.Exception")? =>
            {
                Err(picard_exception_from(
                    clp.ch,
                    &JavaString::of(&format!("Error writing output file {output}")),
                    &e,
                ))
            }
            result => result.map(|()| 0),
        }
    }
}

fn on_complete<T: Transport>(
    clp: &mut Clp<'_, T>,
    output: &JavaString,
    counts: &BTreeMap<String, Counts>,
    bases: i64,
) -> Result<(), Fault> {
    let mut report = Report::default();
    let mut lane_counts = Counts::default();
    for (barcode, c) in counts {
        report.rows.push(c.row(clp.ch, barcode, bases)?);
        lane_counts.all.addHistogram(&c.all);
        lane_counts.pf.addHistogram(&c.pf);
    }
    if !counts.contains_key("") {
        report.rows.push(lane_counts.row(clp.ch, "", bases)?);
    }
    report.write(
        clp,
        output,
        "picard.illumina.IlluminaBasecallingMetrics",
        COLUMNS,
        "",
    )
}
