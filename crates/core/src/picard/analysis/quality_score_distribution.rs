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
use super::single_pass_sam_program::{CycleOutput, SinglePassCollector};
use crate::picard::analysis::single_pass_sam_program::MetricsRead;
use crate::picard::cmdline::command_line_program::NativeResult;
use ruhtsjdk::htsjdk::samtools::{SAMFileHeader, SAMRecord, reference::ReferenceSequence};
use ruhtsjdk::htsjdk::samtools::{
    metrics::{MetricHistogramKey, MetricsFile},
    util::{FormatUtil, Histogram, HistogramKey, IOUtil, SequenceUtil},
};
use rupicard_jdk::java::lang::throwable::JavaException;

// Picard uses java.lang.Byte keys. RuHTSJDK exposes this extension point for
// numeric histogram keys outside its built-in MetricsFile mappings.
#[derive(Clone, Copy)]
struct QualityKey(i8);
impl HistogramKey for QualityKey {
    fn histogramCompare(&self, other: &Self) -> i32 {
        self.0.histogramCompare(&other.0)
    }
    fn histogramHashCode(&self) -> i32 {
        self.0.histogramHashCode()
    }
    fn histogramText(&self) -> String {
        self.0.histogramText()
    }
    fn histogramNumber(&self) -> Option<f64> {
        self.0.histogramNumber()
    }
}
impl MetricHistogramKey for QualityKey {
    fn className() -> &'static str {
        "java.lang.Byte"
    }
    fn parseKey(_formatter: &FormatUtil, value: &str) -> Result<Self, String> {
        value
            .parse::<i8>()
            .map(Self)
            .map_err(|_| format!("For input string: \"{value}\""))
    }
}
pub struct QualityScoreDistribution<'a> {
    pub options: CycleOutput<'a>,
    pub INCLUDE_NO_CALLS: bool,
    qCounts: [i64; 128],
    oqCounts: [i64; 128],
    plotSubtitle: String,
}
impl<'a> QualityScoreDistribution<'a> {
    pub fn new(options: CycleOutput<'a>, include_no_calls: bool) -> Self {
        Self {
            options,
            INCLUDE_NO_CALLS: include_no_calls,
            qCounts: [0; 128],
            oqCounts: [0; 128],
            plotSubtitle: String::new(),
        }
    }
    pub fn customCommandLineValidation(&self) -> NativeResult<Option<Vec<String>>> {
        self.options.validate()
    }
}
fn bounds(index: i32, length: usize) -> JavaException {
    JavaException {
        class: "java.lang.ArrayIndexOutOfBoundsException",
        message: Some(format!("Index {index} out of bounds for length {length}").into()),
    }
}
fn count(counts: &mut [i64; 128], quality: u8) -> Result<(), JavaException> {
    let index = quality as i8;
    let value = counts
        .get_mut(index as usize)
        .ok_or_else(|| bounds(i32::from(index), 128))?;
    *value = value.wrapping_add(1);
    Ok(())
}
impl SinglePassCollector for QualityScoreDistribution<'_> {
    fn setup(&mut self, header: &SAMFileHeader, _samFile: &str) -> NativeResult<()> {
        IOUtil::assertFileIsWritable(self.options.output)?;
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
        let tags = read.tags_with_bases();
        let bases = tags
            .and_then(|t| t.bases)
            .or_else(|| rec.getReadBases())
            .unwrap_or_default();
        let quals = tags
            .and_then(|t| t.qualities)
            .or_else(|| rec.getBaseQualities())
            .unwrap_or_default();
        let oq = if tags.is_none() {
            rec.getOriginalBaseQualities()?
        } else {
            None
        };
        // Select the common BAM path once per record. Keep the checked
        // loop for short base arrays so the first failing index is unchanged.
        if oq.is_none() && !self.INCLUDE_NO_CALLS && bases.len() >= quals.len() {
            // Reject any signed negative quality or no-call before touching
            // counters. On a clean read the index is always in 0..128.
            let checked = quals.iter().zip(bases).fold(false, |slow, (&q, &base)| {
                slow | (q >= 128) | SequenceUtil::isNoCall(base)
            });
            if !checked {
                for &q in quals {
                    let bin = &mut self.qCounts[usize::from(q & 127)];
                    *bin = bin.wrapping_add(1);
                }
                return Ok(());
            }
            for (&q, &base) in quals.iter().zip(bases) {
                if !SequenceUtil::isNoCall(base) {
                    count(&mut self.qCounts, q)?;
                }
            }
            return Ok(());
        }
        for (i, &q) in quals.iter().enumerate() {
            if self.INCLUDE_NO_CALLS
                || !SequenceUtil::isNoCall(
                    *bases.get(i).ok_or_else(|| bounds(i as i32, bases.len()))?,
                )
            {
                count(&mut self.qCounts, q)?;
                if let Some(original) = &oq {
                    count(
                        &mut self.oqCounts,
                        *original
                            .get(i)
                            .ok_or_else(|| bounds(i as i32, original.len()))?,
                    )?;
                }
            }
        }
        Ok(())
    }
    fn finish(&mut self) -> NativeResult<()> {
        let mut q = Histogram::withLabels("QUALITY", "COUNT_OF_Q");
        let mut oq = Histogram::withLabels("QUALITY", "COUNT_OF_OQ");
        for i in 0..128 {
            let key = QualityKey(i as i8);
            if self.qCounts[i] > 0 {
                q.incrementBy(key, self.qCounts[i] as f64);
            }
            if self.oqCounts[i] > 0 {
                oq.incrementBy(key, self.oqCounts[i] as f64);
            }
        }
        let mut metrics = MetricsFile::<QualityKey>::new();
        for header in self.options.headers.getHeaders() {
            metrics.addHeader(header.clone());
        }
        let plot = !q.isEmpty() || !oq.isEmpty();
        metrics.addHistogram(q);
        if !oq.isEmpty() {
            metrics.addHistogram(oq);
        }
        metrics.writeFile(self.options.output)?;
        if plot {
            self.options.plot(
                &self.plotSubtitle,
                "qualityScoreDistribution.R",
                "qualityScoreDistribution.R",
            )?;
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn no_call_masks_invalid_quality_and_failure_preserves_earlier_counts() {
        let options = CycleOutput {
            input: "input",
            output: "output",
            chart: None,
            aligned_only: false,
            pf_only: false,
            headers: MetricsFile::new(),
        };
        let mut collector = QualityScoreDistribution::new(options, false);
        let mut record = SAMRecord::new(None);
        record.setReadBases(b"ACGT".to_vec());
        record.setBaseQualities(vec![0, 20, 30, 127]);
        collector.acceptRead(&record, None).unwrap();
        record.setReadBases(b"ANn.CGT".to_vec());
        record.setBaseQualities(vec![20, 128, 255, 254, 30, 128, 127]);
        let error = collector.acceptRead(&record, None).unwrap_err();
        assert!(
            error
                .to_string()
                .contains("Index -128 out of bounds for length 128")
        );
        assert_eq!(collector.qCounts[20], 2);
        assert_eq!(collector.qCounts[30], 2);
        assert_eq!(collector.qCounts[127], 1);
        assert_eq!(collector.qCounts.iter().sum::<i64>(), 6);
    }
}
