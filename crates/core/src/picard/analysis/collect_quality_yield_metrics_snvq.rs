//! Port of `picard/analysis/CollectQualityYieldMetricsSNVQ.java` (owner: T30).

use super::single_pass_sam_program::boolean;
use crate::helpers::hts_metrics2::{Pass, Report, run};
use crate::helpers::hts_metrics3::{bounds, null};
use crate::helpers::hts_records::{exception, field};
use crate::picard::cmdline::command_line_program::{Clp, Program};
use crate::picard::picard_exception::picard_exception;
use ruhtsjdk::htsjdk::samtools::util::Histogram;
use ruhtsjdk::htsjdk::samtools::{SAMAttributeKey, SAMFileHeader, SAMRecord, SAMUtils};
use rupicard_boundary::channel::{Channel, Fault, Transport};
use rupicard_boundary::value::Value;
use rupicard_boundary::wire::JavaString;
use rupicard_spi::bytes;

const CLASS: &str = "picard.analysis.CollectQualityYieldMetricsSNVQ";

#[derive(Default)]
pub struct CollectQualityYieldMetricsSNVQ;

impl<T: Transport> Program<T> for CollectQualityYieldMetricsSNVQ {
    fn do_work(&mut self, clp: &mut Clp<'_, T>) -> Result<i32, Fault> {
        run::<Collector, _>(clp)
    }
}

struct Collector {
    secondary: bool,
    supplemental: bool,
    histogram: bool,
    alternate: Option<String>,
    alternate_scores: Vec<u8>,
    reads: [i64; 2],
    base: Scores,
    snv: Scores,
}

// Columns are interleaved all/PF for counts, grouped for percentages.
#[derive(Default)]
struct Scores {
    counts: [[i64; 2]; 4],
    bins: Vec<f64>,
    cycles: Vec<(f64, i32)>,
}

impl Scores {
    #[inline]
    fn add(&mut self, q: i32, i: usize, pf: bool, hist: bool) {
        // Update just the containing interval. Recover cumulative counts
        // once at the end using the same wrapping integer arithmetic.
        let bucket = usize::from(q >= 20) + usize::from(q >= 30) + usize::from(q >= 40);
        let count = &mut self.counts[bucket];
        count[0] = count[0].wrapping_add(1);
        count[1] = count[1].wrapping_add(i64::from(pf));
        if hist {
            // Both the signed BAM qualities and decoded FASTQ scores fit
            // in one byte. Update each double in the original order.
            if self.bins.is_empty() {
                self.bins.resize(256, 0.);
            }
            self.bins[(q + 128) as usize] += 1.;
            if i == self.cycles.len() {
                self.cycles.push((0., 0));
            }
            let (sum, n) = &mut self.cycles[i];
            *sum += f64::from(q);
            *n = n.wrapping_add(1);
        }
    }

    fn accumulate_thresholds(&mut self) {
        for i in (1..self.counts.len()).rev() {
            for k in 0..2 {
                self.counts[i - 1][k] = self.counts[i - 1][k].wrapping_add(self.counts[i][k]);
            }
        }
    }

    fn columns(&self, name: &str, columns: &mut String, row: &mut Vec<Value>) {
        for (key, count) in ["TOTAL", "Q20", "Q30", "Q40"].iter().zip(self.counts) {
            let prefix = if *key == "TOTAL" {
                String::new()
            } else {
                format!("{key}_")
            };
            columns.push_str(&format!("\t{key}_{name}\tPF_{prefix}{name}"));
            row.extend(count.map(Value::Long));
        }
        for (k, prefix) in ["", "PF_"].iter().enumerate() {
            let total = self.counts[0][k];
            for (q, count) in [20, 30, 40].into_iter().zip(&self.counts[1..]) {
                columns.push_str(&format!("\tPCT_{prefix}Q{q}_{name}"));
                row.push(Value::double(if total == 0 {
                    0.
                } else {
                    count[k] as f64 / total as f64
                }));
            }
        }
    }

    fn histogram(&self) -> Histogram<i32> {
        let mut h = Histogram::new();
        for (i, &count) in self.bins.iter().enumerate() {
            if count != 0. {
                h.incrementBy(i as i32 - 128, count);
            }
        }
        h
    }

    fn means(&self) -> Histogram<i32> {
        let mut h = Histogram::new();
        for (i, &(sum, n)) in self.cycles.iter().enumerate() {
            h.incrementBy(i as i32, sum / f64::from(n));
        }
        h
    }
}

fn tag<'a, T: Transport>(
    ch: &mut Channel<T>,
    rec: &'a SAMRecord,
    key: impl SAMAttributeKey,
) -> Result<&'a [u8], Fault> {
    rec.getStringAttribute(key).map_err(|e|exception(ch,e.className(),e.getMessageOrNull().map(str::to_owned)))?
        .map(str::as_bytes)
        .ok_or_else(||null(ch,r#"Cannot invoke "String.getBytes()" because the return value of "htsjdk.samtools.SAMRecord.getStringAttribute(String)" is null"#))
}

impl Pass for Collector {
    fn setup<T: Transport>(
        clp: &mut Clp<'_, T>,
        _: &SAMFileHeader,
        _: &JavaString,
        output: &JavaString,
    ) -> Result<Self, Fault> {
        bytes::assert_file_is_writable(clp.ch, output)?;
        Ok(Self {
            secondary: boolean(clp, CLASS, "INCLUDE_SECONDARY_ALIGNMENTS")?,
            supplemental: boolean(clp, CLASS, "INCLUDE_SUPPLEMENTAL_ALIGNMENTS")?,
            histogram: boolean(clp, CLASS, "INCLUDE_BQ_HISTOGRAM")?,
            alternate: match field(clp, CLASS, "ALTERNATE_QUALITY_ATTRIBUTE")? {
                Value::Null => None,
                Value::Str(s) => Some(s.to_string_lossy()),
                _ => return Err(Fault::Internal("bad alternate tag".into())),
            },
            alternate_scores: Vec::new(),
            reads: [0; 2],
            base: Scores::default(),
            snv: Scores::default(),
        })
    }
    fn accept<T: Transport>(
        &mut self,
        ch: &mut Channel<T>,
        rec: &SAMRecord,
        _: Option<&[u8]>,
    ) -> Result<(), Fault> {
        if (!self.secondary && rec.isSecondaryAlignment())
            || (!self.supplemental && rec.getSupplementaryAlignmentFlag())
        {
            return Ok(());
        }
        let pf = !rec.getReadFailsVendorQualityCheckFlag();
        self.reads[0] = self.reads[0].wrapping_add(1);
        self.reads[1] = self.reads[1].wrapping_add(i64::from(pf));
        let quals = if let Some(key) = &self.alternate {
            let alt = &mut self.alternate_scores;
            alt.clear();
            alt.extend_from_slice(tag(ch, rec, key)?);
            SAMUtils::fastqToPhredInPlace(alt)
                .map_err(|e| exception(ch, e.className(), Some(e.getMessage())))?;
            &alt[..]
        } else {
            rec.getBaseQualities().unwrap_or_default()
        };
        let bases = rec.getReadBases().unwrap_or_default();
        if quals.len() != bases.len() {
            return Err(picard_exception(
                ch,
                &JavaString::of("quality string length does not match bases string"),
            ));
        }
        // The four fixed BAM tag keys have the first character in the low byte.
        let tags = [
            tag(ch, rec, i16::from_le_bytes(*b"qa"))?,
            tag(ch, rec, i16::from_le_bytes(*b"qc"))?,
            tag(ch, rec, i16::from_le_bytes(*b"qg"))?,
            tag(ch, rec, i16::from_le_bytes(*b"qt"))?,
        ];
        for (i, &q) in quals.iter().enumerate() {
            self.base.add(i32::from(q as i8), i, pf, self.histogram);
            for (&base, values) in b"ACGT".iter().zip(tags) {
                if bases[i] != base {
                    let &byte = values.get(i).ok_or_else(|| bounds(ch, i, values.len()))?;
                    // Printable Phred+33. Delegate invalid characters to
                    // SAMUtils with Picard's signed byte to char conversion.
                    let score = if (b'!'..=b'~').contains(&byte) {
                        i32::from(byte - b'!')
                    } else {
                        let symbol = char::from_u32(u32::from(byte as i8 as u16))
                            .expect("sign-extended bytes cannot be surrogates");
                        SAMUtils::fastqToPhredChar(symbol)
                            .map_err(|e| exception(ch, e.className(), Some(e.getMessage())))?
                    };
                    self.snv.add(score, i, pf, self.histogram);
                }
            }
        }
        Ok(())
    }
    fn finish<T: Transport>(
        mut self,
        clp: &mut Clp<'_, T>,
        output: &JavaString,
    ) -> Result<(), Fault> {
        self.base.accumulate_thresholds();
        self.snv.accumulate_thresholds();
        let mut report = Report::default();
        let mut columns = String::from("TOTAL_READS\tPF_READS\tREAD_LENGTH");
        let mut row = self.reads.map(Value::Long).to_vec();
        row.push(Value::Int(if self.reads[0] == 0 {
            0
        } else {
            self.base.counts[0][0].wrapping_div(self.reads[0]) as i32
        }));
        self.base.columns("BASES", &mut columns, &mut row);
        self.snv.columns("SNVQ", &mut columns, &mut row);
        report.rows.push(row);
        if self.histogram {
            let bq = self.base.means();
            let snvq = self.snv.means();
            report.histograms = vec![
                ("BQ_COUNT".into(), self.base.histogram()),
                ("SNVQ_COUNT".into(), self.snv.histogram()),
                ("READ_INDEX_MEAN_BQ".into(), bq),
                ("READ_INDEX_MEAN_SNVQ".into(), snvq),
            ];
        }
        report.write(
            clp,
            output,
            "picard.analysis.CollectQualityYieldMetricsSNVQ$QualityYieldMetrics",
            &columns,
            "KEY",
        )
    }
}
