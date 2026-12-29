/*
 * The MIT License
 *
 * Copyright (c) 2015 The Broad Institute
 *
 * Permission is hereby granted, free of charge, to any person obtaining a copy
 * of this software and associated documentation files (the "Software"), to deal
 * in the Software without restriction, including without limitation the rights
 * to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
 * copies of the Software, and to permit persons to whom the Software is
 * furnished to do so, subject to the following conditions:
 *
 * The above copyright notice and this permission notice shall be included in
 * all copies or substantial portions of the Software.
 *
 * THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
 * IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
 * FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
 * AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
 * LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
 * OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN
 * THE SOFTWARE.
 */

#![allow(non_snake_case)]
use super::base_distribution_by_cycle_metrics::BaseDistributionByCycleMetricsRow;
use super::single_pass_sam_program::{CycleOutput, SinglePassCollector, write_metrics_file};
use crate::helpers::lifecycle;
use crate::picard::cmdline::command_line_program::NativeResult;
use crate::picard::metrics::multilevel_metrics::MetricBean;
use ruhtsjdk::htsjdk::samtools::metrics::MetricsFile;
use ruhtsjdk::htsjdk::samtools::{SAMFileHeader, SAMRecord, reference::ReferenceSequence};

pub struct CollectBaseDistributionByCycle<'a> {
    pub options: CycleOutput<'a>,
    hist: HistogramGenerator,
    plotSubtitle: String,
}
impl<'a> CollectBaseDistributionByCycle<'a> {
    pub fn new(options: CycleOutput<'a>) -> Self {
        Self {
            options,
            hist: HistogramGenerator::default(),
            plotSubtitle: String::new(),
        }
    }
    pub fn customCommandLineValidation(&self) -> NativeResult<Option<Vec<String>>> {
        self.options.validate()
    }
}
use super::single_pass_sam_program::{BatchProgram, Counts, Plan, Totals};
impl BatchProgram for CollectBaseDistributionByCycle<'_> {
    // Equivalence: EQP-METRIC-BATCHES
    fn plan(&mut self, _reference: Option<&std::sync::Arc<ReferenceSequence>>) -> Option<Plan> {
        let aligned = self.options.aligned_only;
        let pf = self.options.pf_only;
        Some(Plan::new(
            move || {
                Ok(CollectBaseDistributionByCycle::new(
                    CycleOutput::counts_only(aligned, pf),
                ))
            },
            |local, r| local.acceptRead(r, None),
            |local| Totals::Bases(local.hist),
        ))
    }
    // Equivalence: EQP-METRIC-BATCHES
    fn merge(&mut self, counts: Counts) -> NativeResult<()> {
        let Totals::Bases(from) = counts.0 else {
            unreachable!("plan and owner agree")
        };
        self.hist.ensureArraysBigEnough(from.maxLengthSoFar);
        self.hist.seenSecondEnd |= from.seenSecondEnd;
        for (to, part) in [
            (
                &mut self.hist.firstReadTotalsByCycle,
                from.firstReadTotalsByCycle,
            ),
            (
                &mut self.hist.secondReadTotalsByCycle,
                from.secondReadTotalsByCycle,
            ),
        ] {
            for (bins, counts) in to.iter_mut().zip(part) {
                for (v, n) in bins.iter_mut().zip(counts) {
                    *v = v.wrapping_add(n);
                }
            }
        }
        Ok(())
    }
}
impl SinglePassCollector for CollectBaseDistributionByCycle<'_> {
    fn batch_program(&mut self) -> Option<&mut dyn BatchProgram> {
        Some(self)
    }
    fn setup(&mut self, header: &SAMFileHeader, _samFile: &str) -> NativeResult<()> {
        self.plotSubtitle = self.options.subtitle(header)?;
        self.hist = HistogramGenerator::default();
        Ok(())
    }
    fn acceptRead(
        &mut self,
        rec: &SAMRecord,
        _reference: Option<&ReferenceSequence>,
    ) -> NativeResult<()> {
        if self.options.skip(rec) {
            return Ok(());
        }
        self.hist.addRecord(rec)
    }
    fn finish(&mut self) -> NativeResult<()> {
        self.hist.addToMetricsFile(&mut self.options.headers);
        let output = write_metrics_file(&self.options.headers, self.options.output)?;
        if self.hist.isEmpty() {
            lifecycle::log("CollectBaseDistributionByCycle")
                .warn(["No valid bases found in input file. No plot will be produced."]);
        } else {
            // Picard reports a different name for this script in its exception text.
            self.options.plot(
                output,
                &self.plotSubtitle,
                "baseDistributionByCycle.R",
                "nucleotideDistributionByCycle.R",
            )?;
        }
        Ok(())
    }
}

/// Java keeps `long[5][length]` and a separate count per cycle. Here the five bins of one cycle lie
/// together. Every base increments one bin and the count of its cycle, so the count is the sum of
/// the five bins and is not stored.
#[derive(Default)]
pub struct HistogramGenerator {
    maxLengthSoFar: usize,
    firstReadTotalsByCycle: Vec<[i64; 5]>,
    secondReadTotalsByCycle: Vec<[i64; 5]>,
    seenSecondEnd: bool,
}
impl HistogramGenerator {
    const fn baseToInt(base: u8) -> usize {
        match base {
            b'A' | b'a' => 0,
            b'C' | b'c' => 1,
            b'G' | b'g' => 2,
            b'T' | b't' => 3,
            _ => 4,
        }
    }
    pub fn addRecord(&mut self, rec: &SAMRecord) -> NativeResult<()> {
        let Some(bases) = rec.tryGetReadBases()? else {
            return Ok(());
        };
        let length = bases.len();
        let rc = rec.getReadNegativeStrandFlag();
        self.ensureArraysBigEnough(length + 1);
        let totals = if rec.getReadPairedFlag() && rec.getSecondOfPairFlag()? {
            self.seenSecondEnd = true;
            &mut self.secondReadTotalsByCycle
        } else {
            &mut self.firstReadTotalsByCycle
        };
        const BASE_INDEX: [u8; 256] = {
            let mut lookup = [0; 256];
            let mut i = 0;
            while i < lookup.len() {
                lookup[i] = HistogramGenerator::baseToInt(i as u8) as u8;
                i += 1;
            }
            lookup
        };
        let increment = |(bins, &base): (&mut [i64; 5], &u8)| {
            let count = &mut bins[usize::from(BASE_INDEX[usize::from(base)])];
            *count = count.wrapping_add(1);
        };
        let cycles = totals[1..=length].iter_mut();
        if rc {
            cycles.zip(bases.iter().rev()).for_each(increment);
        } else {
            cycles.zip(bases).for_each(increment);
        }
        Ok(())
    }
    fn ensureArraysBigEnough(&mut self, length: usize) {
        if length > self.maxLengthSoFar {
            self.firstReadTotalsByCycle.resize(length, [0; 5]);
            self.secondReadTotalsByCycle.resize(length, [0; 5]);
            self.maxLengthSoFar = length;
        }
    }
    pub fn isEmpty(&self) -> bool {
        self.maxLengthSoFar == 0
    }
    pub fn addToMetricsFile(&self, metrics: &mut MetricsFile<i32>) {
        let mut firstReadLength = 0;
        for (end, totals) in [
            (1, &self.firstReadTotalsByCycle),
            (2, &self.secondReadTotalsByCycle),
        ] {
            if end == 2 && !self.seenSecondEnd {
                break;
            }
            for (i, bins) in totals.iter().enumerate() {
                // Every base contributes to exactly one bin. Sum once per
                // output cycle with Java long overflow semantics.
                let count = bins.iter().copied().fold(0i64, i64::wrapping_add);
                if count == 0 {
                    continue;
                }
                let pct = |n: usize| 100.0 * bins[n] as f64 / count as f64;
                let metric = BaseDistributionByCycleMetricsRow {
                    READ_END: end,
                    CYCLE: if end == 1 {
                        i as i32
                    } else {
                        (i as i32).wrapping_add(firstReadLength)
                    },
                    PCT_A: pct(0),
                    PCT_C: pct(1),
                    PCT_G: pct(2),
                    PCT_T: pct(3),
                    PCT_N: pct(4),
                };
                metrics.addMetric(metric.to_metric_base());
                if end == 1 {
                    firstReadLength = i as i32;
                }
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::helpers::exceptions;
    use crate::picard::analysis::{
        histogram_generator as qualities, quality_score_distribution::QualityScoreDistribution,
        single_pass_sam_program::CycleOutput,
    };
    use ruhtsjdk::htsjdk::samtools::{BAMRecordCodec, ValidationStringency};
    use std::sync::Arc;

    #[test]
    fn bases_and_qualities_beyond_the_end_of_a_record_fail() -> NativeResult<()> {
        let header = Arc::new(SAMFileHeader::new());
        let mut rec = SAMRecord::new(Some(header.clone()));
        rec.setReadName("r");
        rec.setReadString("ACGT");
        rec.setBaseQualities(vec![30; 4]);
        let mut good = Vec::new();
        BAMRecordCodec::new(header.clone()).encodeTo(&mut rec, &mut good)?;
        let negative = || Some("java.lang.NegativeArraySizeException: -5".to_owned());
        let array =
            |text: String| Some(format!("java.lang.ArrayIndexOutOfBoundsException: {text}"));
        let base = |n: i32| array(format!("Index {n} out of bounds for length 8"));
        let quality = |n: i32| {
            array(format!(
                "arraycopy: last source index {n} out of bounds for byte[8]"
            ))
        };
        // Behind the fixed 32 bytes there are "r\0", two of bases and four of qualities. The number
        // of operators is at 12, that of bases at 16.
        for (field, value, bases, quals) in [
            (16, vec![4, 0, 0, 0], None, None),
            (16, 5000i32.to_le_bytes().into(), base(8), quality(7502)),
            (16, (-5i32).to_le_bytes().into(), negative(), negative()),
            (12, vec![40, 0], base(162), quality(168)),
        ] {
            let mut bytes = good.clone();
            bytes[4 + field..][..value.len()].copy_from_slice(&value);
            let mut read = BAMRecordCodec::decode_spill(&mut &bytes[..], &header)?.unwrap();
            read.setValidationStringency(ValidationStringency::SILENT);
            let text = |e: NativeResult<()>| e.err().map(|e| exceptions::of(&*e).to_string());
            assert_eq!(text(HistogramGenerator::default().addRecord(&read)), bases);
            let options = CycleOutput {
                input: None,
                output: None,
                chart: None,
                aligned_only: false,
                pf_only: false,
                headers: Default::default(),
            };
            let result = QualityScoreDistribution::new(options, false).acceptRead(&read, None);
            assert_eq!(text(result), bases);
            let result = qualities::HistogramGenerator::new(false).addRecord(&read);
            assert_eq!(result.err().map(|e| e.to_string()), quals);
        }
        Ok(())
    }

    #[test]
    fn cycles_match_single_counts_for_each_pair_of_bases_and_tail() -> NativeResult<()> {
        let mut actual = HistogramGenerator::default();
        let mut expected = [vec![[0_i64; 5]; 153], vec![[0_i64; 5]; 153]];
        let alphabet = b"=ACMGRSVTWYHKDBN";
        let header = Arc::new(SAMFileHeader::new());
        for length in [0_usize, 1, 2, 3, 4, 5, 15, 16, 17, 150, 151, 152] {
            for flags in [1 + 64, 1 + 64 + 16, 1 + 128, 1 + 128 + 16] {
                for start in 0..=255u8 {
                    let pairs = (0..length.div_ceil(2) as u8)
                        .map(|i| start.wrapping_add(i.wrapping_mul(37)));
                    let bases: Vec<u8> = pairs
                        .flat_map(|c| [c >> 4, c & 15].map(|code| alphabet[usize::from(code)]))
                        .take(length)
                        .collect();
                    for (i, base) in bases.iter().enumerate() {
                        let cycle = if flags & 16 == 0 { i + 1 } else { length - i };
                        let bin = b"ACGT".iter().position(|b| b == base).unwrap_or(4);
                        expected[usize::from(flags & 128 != 0)][cycle][bin] += 1;
                    }
                    let mut record = SAMRecord::new(Some(header.clone()));
                    record.setFlags(flags);
                    record.setReadBases(bases);
                    actual.addRecord(&record)?;
                }
            }
            assert_eq!(actual.maxLengthSoFar, length + 1);
            assert!(actual.seenSecondEnd);
            assert_eq!(actual.firstReadTotalsByCycle, expected[0][..=length]);
            assert_eq!(actual.secondReadTotalsByCycle, expected[1][..=length]);
        }
        Ok(())
    }

    #[test]
    fn cycles_keep_java_wrapping() -> NativeResult<()> {
        let mut bins = HistogramGenerator::default();
        bins.ensureArraysBigEnough(2);
        bins.firstReadTotalsByCycle[1][0] = i64::MAX;
        let mut record = SAMRecord::new(None);
        record.setReadNegativeStrandFlag(true);
        record.setReadBases(b"A".to_vec());
        bins.addRecord(&record)?;
        assert_eq!(bins.firstReadTotalsByCycle[1], [i64::MIN, 0, 0, 0, 0]);
        Ok(())
    }
}
