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
use super::single_pass_sam_program::{CycleOutput, SinglePassCollector, write_metrics_file};
use crate::helpers::lifecycle;
use crate::picard::cmdline::command_line_program::NativeResult;
use ruhtsjdk::htsjdk::samtools::{SAMFileHeader, SAMRecord, reference::ReferenceSequence};

pub struct MeanQualityByCycle<'a> {
    pub options: CycleOutput<'a>,
    q: HistogramGenerator,
    oq: HistogramGenerator,
    plotSubtitle: String,
}
impl<'a> MeanQualityByCycle<'a> {
    pub fn new(options: CycleOutput<'a>) -> Self {
        Self {
            options,
            q: HistogramGenerator::new(false),
            oq: HistogramGenerator::new(true),
            plotSubtitle: String::new(),
        }
    }
    pub fn customCommandLineValidation(&self) -> NativeResult<Option<Vec<String>>> {
        self.options.validate()
    }
}
use super::single_pass_sam_program::{BatchProgram, Counts, Plan, Totals};
impl BatchProgram for MeanQualityByCycle<'_> {
    // Equivalence: EQP-METRIC-BATCHES
    fn plan(&mut self, _reference: Option<&std::sync::Arc<ReferenceSequence>>) -> Option<Plan> {
        let aligned = self.options.aligned_only;
        let pf = self.options.pf_only;
        Some(Plan::new(
            move || {
                Ok(MeanQualityByCycle::new(CycleOutput::counts_only(
                    aligned, pf,
                )))
            },
            |local, r| local.acceptRead(r, None),
            |local| Totals::Mean(local.q, local.oq),
        ))
    }
    // Equivalence: EQP-METRIC-BATCHES
    fn merge(&mut self, counts: Counts) -> NativeResult<()> {
        let Totals::Mean(q, oq) = counts.0 else {
            unreachable!("plan and owner agree")
        };
        for (target, mut source) in [(&mut self.q, q), (&mut self.oq, oq)] {
            source.ensureArraysBigEnough(target.maxLengthSoFar)?;
            target.addOtherHistogramGenerator(Some(&source))?;
        }
        Ok(())
    }
}
impl SinglePassCollector for MeanQualityByCycle<'_> {
    fn batch_program(&mut self) -> Option<&mut dyn BatchProgram> {
        Some(self)
    }
    fn setup(&mut self, header: &SAMFileHeader, _samFile: &str) -> NativeResult<()> {
        self.plotSubtitle = self.options.subtitle(header)?;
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
        self.q.record_qualities::<true>(rec)?;
        self.oq.record_qualities::<true>(rec)?;
        Ok(())
    }
    fn finish(&mut self) -> NativeResult<()> {
        let metrics = &mut self.options.headers;
        metrics.addHistogram(self.q.getMeanQualityHistogram()?);
        if !self.oq.isEmpty() {
            metrics.addHistogram(self.oq.getMeanQualityHistogram()?);
        }
        let output = write_metrics_file(metrics, self.options.output)?;
        if self.q.isEmpty() && self.oq.isEmpty() {
            if self.options.chart.is_some() {
                lifecycle::log("MeanQualityByCycle")
                    .warn(["No valid bases found in input file. No plot will be produced."]);
            }
        } else {
            self.options.plot(
                output,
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

    fn compare(fast: &HistogramGenerator, direct: &HistogramGenerator) {
        assert_eq!(fast.recordsCount, direct.recordsCount);
        assert_eq!(fast.maxLengthSoFar, direct.maxLengthSoFar);
        assert_eq!(fast.firstReadTotalsByCycle, direct.firstReadTotalsByCycle);
        assert_eq!(fast.secondReadTotalsByCycle, direct.secondReadTotalsByCycle);
        assert_eq!(fast.firstReadCountsByCycle, direct.firstReadCountsByCycle);
        assert_eq!(fast.secondReadCountsByCycle, direct.secondReadCountsByCycle);
    }

    /// The short path of MeanQualityByCycle and the loop of `addRecord` differ only in the sums of
    /// error probabilities, which this command does not read.
    #[test]
    fn cycles_preserve_both_ends_errors_and_wrapping() {
        let mut fast = HistogramGenerator::new(false);
        fast.ensureArraysBigEnough(5).unwrap();
        fast.recordsCount = i32::MAX - 3;
        fast.firstReadCountsByCycle[1] = i64::MAX - 1;
        fast.secondReadCountsByCycle[4] = i64::MAX;
        fast.firstReadTotalsByCycle[1] = (1_u64 << 53) as f64 - 2.0;
        let mut direct = fast.clone();
        let read = |quals: &[u8], reverse: bool, second: bool| {
            let mut record = SAMRecord::new(None);
            record.setFlags(1 + 16 * i32::from(reverse) + if second { 128 } else { 64 });
            record.setReadBases(vec![b'A'; quals.len()]);
            record.setBaseQualities(quals.to_vec());
            record
        };
        for i in 0..4500 {
            let len = match i {
                0..3000 => 4,
                3000..4000 => i % 12,
                _ => 7,
            };
            let quals = &[100, 100, 100, 100, 7, 1, 2, 0, 91, 54, 37, 44][..len];
            let record = read(quals, i % 4 < 2, i % 2 == 1);
            fast.record_qualities::<true>(&record).unwrap();
            direct.addRecord(&record).unwrap();
        }
        compare(&fast, &direct);
        for score in [101, 127, 128, 255] {
            for (reverse, second) in [(false, false), (false, true), (true, false), (true, true)] {
                let record = read(&[5, 10, score, 0], reverse, second);
                let a = fast.record_qualities::<true>(&record).unwrap_err();
                let b = direct.addRecord(&record).unwrap_err();
                assert_eq!(a.to_string(), b.to_string());
                compare(&fast, &direct);
            }
        }
    }
}
