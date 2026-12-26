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
use crate::picard::analysis::single_pass_sam_program::MetricsRead;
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
impl SinglePassCollector for MeanQualityByCycle<'_> {
    fn setup(&mut self, header: &SAMFileHeader, _samFile: &str) -> NativeResult<()> {
        self.plotSubtitle = self.options.subtitle(header)?;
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
        self.q
            .record_qualities::<true>(rec, tags.and_then(|t| t.qualities))?;
        if tags.is_none() {
            self.oq.record_qualities::<true>(rec, None)?;
        }
        Ok(())
    }
    fn finish(&mut self) -> NativeResult<()> {
        let metrics = &mut self.options.headers;
        metrics.addHistogram(self.q.getMeanQualityHistogram()?);
        if !self.oq.isEmpty() {
            metrics.addHistogram(self.oq.getMeanQualityHistogram()?);
        }
        metrics.writeFile(self.options.output)?;
        if !self.q.isEmpty() || !self.oq.isEmpty() {
            self.options.plot(
                &self.plotSubtitle,
                "meanQualityByCycle.R",
                "meanQualityByCycle.R",
            )?;
        }
        Ok(())
    }
}
