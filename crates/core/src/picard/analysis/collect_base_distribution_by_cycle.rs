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
use super::single_pass_sam_program::{CycleOutput, MetricsRead, SinglePassCollector};
use super::single_pass_sam_program::{PackedCollector, PackedQuality, QualityProjection};
use crate::picard::cmdline::command_line_program::NativeResult;
use crate::picard::metrics::multilevel_metrics::MetricBean;
use ruhtsjdk::htsjdk::samtools::metrics::MetricsFile;
use ruhtsjdk::htsjdk::samtools::{SAMFileHeader, SAMRecord, reference::ReferenceSequence};

// Accumulate two cycles per word. Each byte lane can hold at most
// 255 observations. Flush before a carry can reach the next lane.
#[derive(Default)]
struct PackedCycles {
    length: usize,
    rows: u8,
    counts: Vec<u64>,
}
impl PackedCycles {
    fn push(&mut self, packed: &[u8], length: usize) -> bool {
        if !(32..=4096).contains(&length) || (self.rows != 0 && self.length != length) {
            return false;
        }
        if self.length != length {
            self.length = length;
            self.counts.resize(length.div_ceil(2), 0);
        }
        const fn lane(code: usize) -> u64 {
            match code {
                1 => 1,
                2 => 1 << 8,
                4 => 1 << 16,
                8 => 1 << 24,
                _ => 0,
            }
        }
        const PAIRS: [u64; 256] = {
            let mut table = [0; 256];
            let mut i = 0;
            while i < table.len() {
                table[i] = lane(i >> 4) | (lane(i & 15) << 32);
                i += 1;
            }
            table
        };
        for (sum, &byte) in self.counts.iter_mut().zip(packed) {
            *sum += PAIRS[usize::from(byte)];
        }
        self.rows += 1;
        true
    }

    fn flush(&mut self, hist: &mut HistogramGenerator, reverse: bool, second: bool) {
        if self.rows == 0 {
            return;
        }
        hist.ensureArraysBigEnough(self.length + 1);
        let totals = if second {
            hist.seenSecondEnd = true;
            &mut hist.secondReadTotalsByCycle
        } else {
            &mut hist.firstReadTotalsByCycle
        };
        for (i, word) in self.counts.iter_mut().enumerate() {
            let bytes = std::mem::take(word).to_le_bytes();
            for (j, counts) in bytes.as_chunks::<4>().0.iter().enumerate() {
                let pos = 2 * i + j;
                if pos == self.length {
                    break;
                }
                let cycle = if reverse { self.length - pos } else { pos + 1 };
                let bins = &mut totals[cycle];
                let mut other = i64::from(self.rows);
                for (bin, &n) in bins[..4].iter_mut().zip(counts) {
                    *bin = bin.wrapping_add(i64::from(n));
                    other -= i64::from(n);
                }
                bins[4] = bins[4].wrapping_add(other);
            }
        }
        self.rows = 0;
    }
}

pub struct CollectBaseDistributionByCycle<'a> {
    pub options: CycleOutput<'a>,
    hist: HistogramGenerator,
    batches: [PackedCycles; 4],
    plotSubtitle: String,
}
impl<'a> CollectBaseDistributionByCycle<'a> {
    pub fn new(options: CycleOutput<'a>) -> Self {
        Self {
            options,
            hist: HistogramGenerator::default(),
            batches: Default::default(),
            plotSubtitle: String::new(),
        }
    }
    pub fn customCommandLineValidation(&self) -> NativeResult<Option<Vec<String>>> {
        self.options.validate()
    }
}
impl PackedCollector for CollectBaseDistributionByCycle<'_> {
    fn accept_packed(&mut self, read: &PackedQuality<'_>) -> NativeResult<()> {
        let index = usize::from(read.reverse) + 2 * usize::from(read.second);
        let batch = &mut self.batches[index];
        if !batch.push(read.packed, read.qualities.len()) {
            self.hist
                .add_packed(read.packed, read.qualities.len(), read.reverse, read.second);
        } else if batch.rows == u8::MAX {
            batch.flush(&mut self.hist, read.reverse, read.second);
        }
        Ok(())
    }
}
impl SinglePassCollector for CollectBaseDistributionByCycle<'_> {
    fn quality_projection(&mut self) -> Option<QualityProjection<'_>> {
        Some(QualityProjection { collector: self })
    }
    fn setup(&mut self, header: &SAMFileHeader, _samFile: &str) -> NativeResult<()> {
        // Picard only replaces the subtitle for a single read group.
        // Recheck chart writability on every setup, including reused collectors.
        let subtitle = self.options.subtitle(header)?;
        if header.getReadGroups().len() == 1 {
            self.plotSubtitle = subtitle;
        }
        self.hist = HistogramGenerator::default();
        self.batches = Default::default();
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
    fn accept_cached(
        &mut self,
        read: &MetricsRead<'_>,
        _reference: Option<&ReferenceSequence>,
    ) -> NativeResult<()> {
        if self.options.skip(read.record) {
            return Ok(());
        }
        if let Some(bases) = read.tags_with_bases().and_then(|t| t.bases) {
            return self.hist.add_bases(read.record, bases);
        }
        self.hist.addRecord(read.record)
    }
    fn finish(&mut self) -> NativeResult<()> {
        for (i, batch) in self.batches.iter_mut().enumerate() {
            batch.flush(&mut self.hist, i & 1 != 0, i & 2 != 0);
        }
        super::single_pass_sam_program::reset_metrics_file(&mut self.options.headers);
        self.hist.addToMetricsFile(&mut self.options.headers);
        self.options.headers.writeFile(self.options.output)?;
        if self.hist.isEmpty() {
            ruhtsjdk::htsjdk::samtools::util::Log::getInstance(
                "picard.analysis.CollectBaseDistributionByCycle",
            )
            .warn(["No valid bases found in input file. No plot will be produced."]);
        } else {
            // Picard reports a different name for this script in its exception text.
            self.options.plot(
                &self.plotSubtitle,
                "baseDistributionByCycle.R",
                "nucleotideDistributionByCycle.R",
            )?;
        }
        Ok(())
    }
}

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
        let Some(bases) = rec.getReadBases() else {
            return Ok(());
        };
        self.add_bases(rec, bases)
    }
    fn add_bases(&mut self, rec: &SAMRecord, bases: &[u8]) -> NativeResult<()> {
        let length = bases.len();
        let rc = rec.getReadNegativeStrandFlag();
        self.ensureArraysBigEnough(length + 1);
        let second = rec.getReadPairedFlag() && rec.getSecondOfPairFlag()?;
        self.accumulate(bases, rc, second);
        Ok(())
    }
    fn accumulate(&mut self, bases: &[u8], rc: bool, second: bool) {
        let length = bases.len();
        let totals = if second {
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
    }
    // Each packed BAM byte holds two bases, in high-then-low order. The
    // unused low nibble of an odd-length sequence is never a new cycle.
    fn add_packed(&mut self, packed: &[u8], length: usize, reverse: bool, second: bool) {
        const PAIRS: [[u8; 2]; 256] = {
            let bases = b"=ACMGRSVTWYHKDBN";
            let mut pairs = [[0; 2]; 256];
            let mut i = 0;
            while i < pairs.len() {
                pairs[i] = [
                    HistogramGenerator::baseToInt(bases[i >> 4]) as u8,
                    HistogramGenerator::baseToInt(bases[i & 15]) as u8,
                ];
                i += 1;
            }
            pairs
        };
        self.ensureArraysBigEnough(length + 1);
        let totals = if second {
            self.seenSecondEnd = true;
            &mut self.secondReadTotalsByCycle
        } else {
            &mut self.firstReadTotalsByCycle
        };
        let cycles = &mut totals[1..=length];
        let count = |bins: &mut [i64; 5], code: u8| {
            let bin = &mut bins[usize::from(code)];
            *bin = bin.wrapping_add(1);
        };
        if reverse {
            for (pair, &byte) in cycles.rchunks_exact_mut(2).zip(packed) {
                let [first, last] = PAIRS[usize::from(byte)];
                count(&mut pair[1], first);
                count(&mut pair[0], last);
            }
        } else {
            for (pair, &byte) in cycles.as_chunks_mut::<2>().0.iter_mut().zip(packed) {
                let [first, last] = PAIRS[usize::from(byte)];
                count(&mut pair[0], first);
                count(&mut pair[1], last);
            }
        }
        if length & 1 == 1 {
            let byte = packed[length / 2];
            let index = if reverse { 0 } else { length - 1 };
            count(&mut cycles[index], PAIRS[usize::from(byte)][0]);
        }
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
    use super::HistogramGenerator;

    #[test]
    fn packed_cycles_match_decoded_counts_for_each_byte_and_tail() {
        let mut expected = HistogramGenerator::default();
        let mut actual = HistogramGenerator::default();
        let alphabet = b"=ACMGRSVTWYHKDBN";
        for length in [0_usize, 1, 2, 3, 4, 5, 15, 16, 17, 150, 151, 152] {
            for second in [true, false] {
                for reverse in [true, false] {
                    for start in 0..=255u8 {
                        let packed: Vec<u8> = (0..length.div_ceil(2))
                            .map(|i| start.wrapping_add((i as u8).wrapping_mul(37)))
                            .collect();
                        let decoded: Vec<u8> = packed
                            .iter()
                            .flat_map(|&c| {
                                [alphabet[usize::from(c >> 4)], alphabet[usize::from(c & 15)]]
                            })
                            .take(length)
                            .collect();
                        expected.ensureArraysBigEnough(length + 1);
                        expected.accumulate(&decoded, reverse, second);
                        actual.add_packed(&packed, length, reverse, second);
                        assert_eq!(actual.maxLengthSoFar, expected.maxLengthSoFar);
                        assert_eq!(actual.seenSecondEnd, expected.seenSecondEnd);
                        assert_eq!(
                            actual.firstReadTotalsByCycle,
                            expected.firstReadTotalsByCycle
                        );
                        assert_eq!(
                            actual.secondReadTotalsByCycle,
                            expected.secondReadTotalsByCycle
                        );
                    }
                }
            }
        }
    }

    #[test]
    fn packed_cycles_keep_java_wrapping_and_ignore_padding() {
        let mut bins = HistogramGenerator::default();
        bins.ensureArraysBigEnough(2);
        bins.firstReadTotalsByCycle[1][0] = i64::MAX;
        bins.add_packed(&[0x1f], 1, true, false);
        assert_eq!(bins.firstReadTotalsByCycle[1], [i64::MIN, 0, 0, 0, 0]);
    }
}
