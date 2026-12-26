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
impl SinglePassCollector for CollectBaseDistributionByCycle<'_> {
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
        self.hist.addToMetricsFile(&mut self.options.headers);
        self.options.headers.writeFile(self.options.output)?;
        if !self.hist.isEmpty() {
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
