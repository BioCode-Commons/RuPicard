/*
 * The MIT License
 *
 * Copyright (c) 2009 The Broad Institute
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
use super::histogram_generator::HistogramGenerator;
use super::single_pass_sam_program::{CycleOutput, SinglePassCollector};
use super::single_pass_sam_program::{PackedCollector, PackedQuality, QualityProjection};
use crate::picard::analysis::single_pass_sam_program::MetricsRead;
use crate::picard::cmdline::command_line_program::NativeResult;
use ruhtsjdk::htsjdk::samtools::{SAMFileHeader, SAMRecord, reference::ReferenceSequence};

// Only the private mean histogram can delay these writes. Its inputs
// are integer scores and it exposes the histogram only at finish.
#[derive(Default)]
struct MeanBatch {
    reads: u64,
    blocks: [CycleBlock; 2],
}

#[derive(Default)]
struct CycleBlock {
    sums: Vec<u16>,
    rows: u16,
}

impl MeanBatch {
    // Starting from zero, even a signed quality with magnitude 128
    // cannot move a cycle total outside the exact integer range of f64
    // before this bound. Count ordinary records as well. Once the bound
    // is reached, all subsequent updates use the original addition order.
    const LIMIT: u64 = 1 << 46;

    fn flush(&mut self, q: &mut HistogramGenerator) {
        let arrays = &mut **q;
        self.blocks[0].flush(
            &mut arrays.firstReadTotalsByCycle,
            &mut arrays.firstReadCountsByCycle,
        );
        self.blocks[1].flush(
            &mut arrays.secondReadTotalsByCycle,
            &mut arrays.secondReadCountsByCycle,
        );
    }

    fn push(
        &mut self,
        q: &mut HistogramGenerator,
        quals: &[u8],
        reverse: bool,
        second: bool,
    ) -> NativeResult<()> {
        self.reads = self.reads.saturating_add(1);
        if self.reads >= Self::LIMIT
            || quals.len() >= q.maxLengthSoFar as usize
            || quals.iter().copied().max().unwrap_or(0) > 100
        {
            // Keep initialization, resizing and invalid scores on the
            // ordinary checked path, including any partial writes.
            self.flush(q);
            q.projected_mean(quals, reverse, second)?;
            return Ok(());
        }
        let block = &mut self.blocks[usize::from(second)];
        if block.rows == u16::MAX / 100 || block.sums.len() != quals.len() {
            let arrays = &mut **q;
            if second {
                block.flush(
                    &mut arrays.secondReadTotalsByCycle,
                    &mut arrays.secondReadCountsByCycle,
                );
            } else {
                block.flush(
                    &mut arrays.firstReadTotalsByCycle,
                    &mut arrays.firstReadCountsByCycle,
                );
            }
            block.sums.resize(quals.len(), 0);
        }
        q.recordsCount = q.recordsCount.wrapping_add(1);
        block.rows += 1;
        if reverse {
            for (sum, &v) in block.sums.iter_mut().zip(quals.iter().rev()) {
                *sum += u16::from(v);
            }
        } else {
            for (sum, &v) in block.sums.iter_mut().zip(quals) {
                *sum += u16::from(v);
            }
        }
        Ok(())
    }
}

impl CycleBlock {
    fn flush(&mut self, totals: &mut [f64], counts: &mut [i64]) {
        if self.rows == 0 {
            return;
        }
        let len = self.sums.len();
        for (total, &sum) in totals[1..=len].iter_mut().zip(&self.sums) {
            *total += f64::from(sum);
        }
        for count in &mut counts[1..=len] {
            *count = count.wrapping_add(i64::from(self.rows));
        }
        self.sums.fill(0);
        self.rows = 0;
    }
}

pub struct MeanQualityByCycle<'a> {
    pub options: CycleOutput<'a>,
    q: HistogramGenerator,
    oq: HistogramGenerator,
    plotSubtitle: String,
    batch: Box<MeanBatch>,
}
impl<'a> MeanQualityByCycle<'a> {
    pub fn new(options: CycleOutput<'a>) -> Self {
        Self {
            options,
            q: HistogramGenerator::new(false),
            oq: HistogramGenerator::new(true),
            plotSubtitle: String::new(),
            batch: Box::default(),
        }
    }
    pub fn customCommandLineValidation(&self) -> NativeResult<Option<Vec<String>>> {
        self.options.validate()
    }
}
impl PackedCollector for MeanQualityByCycle<'_> {
    fn accept_packed(&mut self, read: &PackedQuality<'_>) -> NativeResult<()> {
        self.batch
            .push(&mut self.q, read.qualities, read.reverse, read.second)
    }
}
impl SinglePassCollector for MeanQualityByCycle<'_> {
    fn accepts_ordered_bam(&self) -> bool {
        true
    }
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
        Ok(())
    }
    fn acceptRead(
        &mut self,
        rec: &SAMRecord,
        _reference: Option<&ReferenceSequence>,
    ) -> NativeResult<()> {
        self.accept_cached(&MetricsRead::new(rec), _reference)
    }
    fn accept_cached(
        &mut self,
        read: &MetricsRead<'_>,
        _reference: Option<&ReferenceSequence>,
    ) -> NativeResult<()> {
        let rec = read.record;
        if self.options.skip(rec) {
            return Ok(());
        }
        let tags = read.tags();
        let borrowed = tags.and_then(|t| t.qualities);
        // Only reader-owned records may share the packed path. Resize,
        // empty reads and public records keep the checked call order.
        let batch = if read.is_fresh() {
            borrowed
                .or_else(|| rec.getBaseQualities())
                .filter(|q| !q.is_empty() && q.len() < self.q.maxLengthSoFar as usize)
        } else {
            None
        };
        if let Some(quals) = batch
            && let Ok(second) = if rec.getReadPairedFlag() {
                rec.getSecondOfPairFlag()
            } else {
                Ok(false)
            }
        {
            self.batch
                .push(&mut self.q, quals, rec.getReadNegativeStrandFlag(), second)?;
        } else {
            self.batch.reads = self.batch.reads.saturating_add(1);
            self.batch.flush(&mut self.q);
            self.q.record_qualities::<true>(rec, borrowed)?;
        }
        if tags.is_none()
            && let Err(error) = self.oq.record_qualities::<true>(rec, None)
        {
            self.batch.flush(&mut self.q);
            return Err(error.into());
        }
        Ok(())
    }
    fn finish(&mut self) -> NativeResult<()> {
        self.batch.flush(&mut self.q);
        super::single_pass_sam_program::reset_metrics_file(&mut self.options.headers);
        let metrics = &mut self.options.headers;
        metrics.addHistogram(self.q.getMeanQualityHistogram()?);
        if !self.oq.isEmpty() {
            metrics.addHistogram(self.oq.getMeanQualityHistogram()?);
        }
        metrics.writeFile(self.options.output)?;
        if self.options.chart.is_some() && self.q.isEmpty() && self.oq.isEmpty() {
            ruhtsjdk::htsjdk::samtools::util::Log::getInstance(
                "picard.analysis.MeanQualityByCycle",
            )
            .warn(["No valid bases found in input file. No plot will be produced."]);
        } else if !self.q.isEmpty() || !self.oq.isEmpty() {
            self.options.plot(
                &self.plotSubtitle,
                "meanQualityByCycle.R",
                "meanQualityByCycle.R",
            )?;
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn compare(left: &HistogramGenerator, right: &HistogramGenerator) {
        assert_eq!(left.recordsCount, right.recordsCount);
        assert_eq!(left.maxLengthSoFar, right.maxLengthSoFar);
        assert_eq!(left.firstReadTotalsByCycle, right.firstReadTotalsByCycle);
        assert_eq!(left.secondReadTotalsByCycle, right.secondReadTotalsByCycle);
        assert_eq!(left.firstReadCountsByCycle, right.firstReadCountsByCycle);
        assert_eq!(left.secondReadCountsByCycle, right.secondReadCountsByCycle);
        assert_eq!(
            left.firstReadTotalProbsByCycle,
            right.firstReadTotalProbsByCycle
        );
        assert_eq!(
            left.secondReadTotalProbsByCycle,
            right.secondReadTotalProbsByCycle
        );
    }

    #[test]
    fn delayed_cycles_preserve_both_ends_errors_and_wrapping() {
        let mut q = HistogramGenerator::new(false);
        q.ensureArraysBigEnough(5).unwrap();
        q.recordsCount = i32::MAX - 3;
        q.firstReadCountsByCycle[1] = i64::MAX - 1;
        q.secondReadCountsByCycle[4] = i64::MAX;
        let mut direct = q.clone();
        let mut batch = MeanBatch::default();
        for i in 0..4500 {
            let len = match i {
                0..3000 => 4,
                3000..4000 => i % 12,
                _ => 7,
            };
            let quals = [100, 100, 100, 100, 7, 1, 2, 0, 91, 54, 37, 44];
            let qualities = &quals[..len];
            direct
                .projected_mean(qualities, i % 4 < 2, i % 2 == 1)
                .unwrap();
            batch
                .push(&mut q, qualities, i % 4 < 2, i % 2 == 1)
                .unwrap();
        }
        for score in [101, 127, 128, 255] {
            let quals = [5, 10, score, 0];
            for reverse in [false, true] {
                let a = direct.projected_mean(&quals, reverse, true).unwrap_err();
                let b = batch.push(&mut q, &quals, reverse, true).unwrap_err();
                assert_eq!(a.to_string(), b.to_string());
                compare(&direct, &q);
            }
        }
        batch.flush(&mut q);
        compare(&direct, &q);
    }

    #[test]
    fn exact_integer_limit_restores_individual_additions() {
        let mut q = HistogramGenerator::new(false);
        q.ensureArraysBigEnough(2).unwrap();
        q.firstReadTotalsByCycle[1] = (1_u64 << 53) as f64 - 2.0;
        let mut direct = q.clone();
        let mut batch = MeanBatch {
            reads: MeanBatch::LIMIT - 3,
            ..MeanBatch::default()
        };
        for _ in 0..10 {
            direct.projected_mean(&[1], false, false).unwrap();
            batch.push(&mut q, &[1], false, false).unwrap();
        }
        batch.flush(&mut q);
        compare(&direct, &q);
    }
}
