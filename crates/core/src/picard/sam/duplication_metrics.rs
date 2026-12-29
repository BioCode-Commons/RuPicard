//! Counts and library complexity estimates from picard.sam.DuplicationMetrics.
use crate::helpers::exceptions;
use crate::picard::cmdline::command_line_program::{NativeResult, native_double_text};
use ruhtsjdk::htsjdk::samtools::{SAMRecord, util::Histogram};
use rupicard_jdk::java::lang::math;
use std::io::Write;

#[derive(Default, Debug, Clone)]
pub struct DuplicationMetrics {
    pub library: Option<String>,
    pub unpaired_reads_examined: i64,
    pub read_pairs_examined: i64,
    pub secondary_or_supplementary_rds: i64,
    pub unmapped_reads: i64,
    pub unpaired_read_duplicates: i64,
    pub read_pair_duplicates: i64,
    pub read_pair_optical_duplicates: i64,
    pub percent_duplication: Option<f64>,
    pub estimated_library_size: Option<i64>,
}
#[allow(non_snake_case)]
impl DuplicationMetrics {
    pub fn calculateDerivedFields(&mut self) -> NativeResult<()> {
        self.estimated_library_size = Self::estimateLibrarySize(
            self.read_pairs_examined
                .wrapping_sub(self.read_pair_optical_duplicates),
            self.read_pairs_examined
                .wrapping_sub(self.read_pair_duplicates),
        )?;
        self.percent_duplication = Some(
            if self
                .unpaired_reads_examined
                .wrapping_add(self.read_pairs_examined)
                != 0
            {
                self.unpaired_read_duplicates
                    .wrapping_add(self.read_pair_duplicates.wrapping_mul(2)) as f64
                    / self
                        .unpaired_reads_examined
                        .wrapping_add(self.read_pairs_examined.wrapping_mul(2))
                        as f64
            } else {
                0.
            },
        );
        Ok(())
    }
    pub fn calculateDerivedMetrics(&mut self) -> NativeResult<()> {
        self.calculateDerivedFields()
    }
    pub fn estimateLibrarySize(read_pairs: i64, unique: i64) -> NativeResult<Option<i64>> {
        if read_pairs <= 0 || read_pairs.wrapping_sub(unique) <= 0 {
            return Ok(None);
        }
        let (c, n) = (unique as f64, read_pairs as f64);
        let (mut low, mut high) = (1., 100.);
        if unique >= read_pairs || Self::f(low * c, c, n) < 0. {
            return Err(exceptions::error(
                "java.lang.IllegalStateException",
                format!("Invalid values for pairs and unique pairs: {read_pairs}, {unique}"),
            )
            .into());
        }
        while Self::f(high * c, c, n) > 0. {
            high *= 10.;
        }
        // When unique is zero the function returns NaN. Picard leaves both bounds unchanged.
        for _ in 0..40 {
            let mid = (low + high) / 2.;
            let v = Self::f(mid * c, c, n);
            if v == 0. {
                break;
            } else if v > 0. {
                low = mid
            } else if v < 0. {
                high = mid
            }
        }
        Ok(Some((c * (low + high) / 2.) as i64))
    }
    fn f(x: f64, c: f64, n: f64) -> f64 {
        c / x - 1. + math::exp(-n / x)
    }
    pub fn estimateRoi(size: i64, x: f64, pairs: i64, unique: i64) -> f64 {
        size as f64 * (1. - math::exp(-(x * pairs as f64) / size as f64)) / unique as f64
    }
    pub fn calculateRoiHistogram(&mut self) -> Option<Histogram<f64>> {
        if self.estimated_library_size.is_none() {
            self.calculateDerivedFields().ok()?;
        }
        let size = self.estimated_library_size?;
        let unique = self
            .read_pairs_examined
            .wrapping_sub(self.read_pair_duplicates);
        let mut hist = Histogram::new();
        for n in 1..=100 {
            let x = f64::from(n);
            hist.incrementBy(
                x,
                Self::estimateRoi(size, x, self.read_pairs_examined, unique),
            );
        }
        hist.setValueLabel("CoverageMult");
        Some(hist)
    }
    pub fn main(args: &[String], out: &mut dyn Write) -> NativeResult<()> {
        let parse = |i: usize| -> NativeResult<i64> {
            let s = args
                .get(i)
                .ok_or_else(|| format!("Index {i} out of bounds for length {}", args.len()))?;
            Ok(i64::from(s.parse::<i32>().map_err(|_| {
                exceptions::error(
                    "java.lang.NumberFormatException",
                    format!("For input string: {s:?}"),
                )
            })?))
        };
        let mut m = Self {
            read_pairs_examined: parse(0)?,
            read_pair_duplicates: parse(1)?,
            ..Default::default()
        };
        m.calculateDerivedFields()?;
        writeln!(
            out,
            "Percent Duplication: {}",
            native_double_text(m.percent_duplication.unwrap_or_default())
        )?;
        writeln!(
            out,
            "Est. Library Size  : {}\n\nX Seq\tX Unique",
            m.estimated_library_size
                .map_or_else(|| "null".into(), |n| n.to_string())
        )?;
        let hist = m.calculateRoiHistogram().ok_or_else(|| {
            exceptions::error(
                "java.lang.NullPointerException",
                "calculateRoiHistogram() is null",
            )
        })?;
        for bin in hist.values() {
            writeln!(
                out,
                "{}\t{}",
                native_double_text(bin.getIdValue()?),
                native_double_text(bin.getValue())
            )?;
        }
        Ok(())
    }
    pub fn addDuplicateReadToMetrics(&mut self, rec: &SAMRecord) -> NativeResult<()> {
        if !rec.isSecondaryOrSupplementary() && !rec.getReadUnmappedFlag() {
            let count = if !rec.getReadPairedFlag() || rec.getMateUnmappedFlag()? {
                &mut self.unpaired_read_duplicates
            } else {
                &mut self.read_pair_duplicates
            };
            *count = count.wrapping_add(1);
        }
        Ok(())
    }
    pub fn addReadToLibraryMetrics(&mut self, rec: &SAMRecord) -> NativeResult<()> {
        let count = if rec.getReadUnmappedFlag() {
            &mut self.unmapped_reads
        } else if rec.isSecondaryOrSupplementary() {
            &mut self.secondary_or_supplementary_rds
        } else if !rec.getReadPairedFlag() || rec.getMateUnmappedFlag()? {
            &mut self.unpaired_reads_examined
        } else {
            &mut self.read_pairs_examined
        };
        *count = count.wrapping_add(1);
        Ok(())
    }
}
